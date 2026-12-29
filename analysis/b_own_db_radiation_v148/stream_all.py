"""Replay all 103 original archives, including ZIP64 large original, via streamed ZIP.
No reissued data request, no source substitution; no raw data exported.
"""
import argparse,hashlib,io,itertools,json,pathlib,re,sqlite3,sys,time
import numpy as np,pandas as pd,requests

COLS=['gbifID','species','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters']
class ChunksIO(io.RawIOBase):
    def __init__(self,chunks):self.chunks=iter(chunks);self.rest=memoryview(b'')
    def readable(self):return True
    def readinto(self,target):
        if not len(target):return 0
        while not len(self.rest):
            try:self.rest=memoryview(next(self.chunks))
            except StopIteration:return 0
        n=min(len(target),len(self.rest));target[:n]=self.rest[:n];self.rest=self.rest[n:];return n

class ExactStream:
    """Validate original compressed bytes, resume only exact byte offsets."""
    def __init__(self,url,size,sha):
        from urllib.parse import urlsplit
        p=urlsplit(url)
        if p.scheme!='https' or not (p.hostname=='gbif.org' or (p.hostname or '').endswith('.gbif.org')):raise ValueError('unexpected GBIF source URL')
        self.url=url;self.size=int(size);self.sha=sha;self.offset=0;self.h=hashlib.sha256();self.etag=None;self.lastmod=None
    def __iter__(self):
        retries=0
        while self.offset<self.size:
            headers={'User-Agent':'island-B exact published DOI replay','Accept-Encoding':'identity'}
            if self.offset:
                headers['Range']=f'bytes={self.offset}-'
                if self.etag and not self.etag.startswith('W/'):headers['If-Range']=self.etag
                elif self.lastmod:headers['If-Range']=self.lastmod
            try:
                with requests.get(self.url,stream=True,timeout=(30,180),headers=headers,allow_redirects=True) as r:
                    r.raise_for_status()
                    if r.headers.get('Content-Encoding','identity').lower() not in ('identity',''):raise ValueError('transport encoding is not original ZIP bytes')
                    if self.offset:
                        match=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers.get('Content-Range',''))
                        if r.status_code!=206 or not match or int(match[1])!=self.offset or int(match[3])!=self.size:raise ValueError('archive server did not support verified byte resume')
                        if self.etag and r.headers.get('ETag') and r.headers['ETag']!=self.etag:raise ValueError('source ETag changed during resume')
                    else:
                        if r.status_code!=200:raise ValueError('unexpected initial archive HTTP status')
                        self.etag=r.headers.get('ETag');self.lastmod=r.headers.get('Last-Modified')
                        if r.headers.get('Content-Length') and int(r.headers['Content-Length'])!=self.size:raise ValueError('original archive byte length changed')
                    for chunk in r.raw.stream(2**20,decode_content=False):
                        if not chunk:continue
                        self.offset+=len(chunk)
                        if self.offset>self.size:raise ValueError('archive exceeded original frozen bytes')
                        self.h.update(chunk);yield chunk
                    if self.offset<self.size:raise requests.ConnectionError('archive transport ended early')
            except (requests.RequestException,OSError) as exc:
                retries+=1
                if retries>5:raise
                print('ARCHIVE_RESUME',self.offset,'/',self.size,type(exc).__name__,flush=True);time.sleep(min(20,2**retries))
        if self.offset!=self.size or self.h.hexdigest()!=self.sha:raise ValueError('original archive compressed-byte hash/length mismatch')
    def verify(self):
        if self.offset!=self.size or self.h.hexdigest()!=self.sha:raise ValueError('whole archive not verified')

def read_members(chunks,consume):
    from stream_unzip import stream_unzip
    src=iter(chunks);n=0
    for fn,sz,data in stream_unzip(src,chunk_size=2**18):
        # Never extract member names or paths to disk.
        if not fn.lower().endswith((b'.csv',b'.txt',b'.tsv')):
            for _ in data:pass
            continue
        with io.BufferedReader(ChunksIO(data),buffer_size=2**18) as f:
            line=f.readline(2**20)
            header=line.decode('utf-8-sig',errors='replace').rstrip('\r\n').split('\t')
            if not set(COLS)<=set(header):
                while f.read(2**20):pass
                continue
            n+=1
            if n!=1:raise ValueError('multiple candidate GBIF occurrence members')
            full=io.BufferedReader(ChunksIO(itertools.chain([line],iter(lambda:f.read(2**20),b''))),buffer_size=2**18)
            with full:
                consume(full)
            # Explicitly drain remaining member to finish CRC validation.
            while f.read(2**20):pass
    # Include central directory, end records, and any bytes not consumed by the
    # streaming decompressor. Verification spans the entire original ZIP.
    for _ in src:pass
    if n!=1:raise ValueError('no unique GBIF occurrence member')

def db_init(path,gids,species):
    p=pathlib.Path(path)
    if p.exists():raise ValueError('refusing to append to preexisting coordinate database')
    c=sqlite3.connect(p)
    c.execute('PRAGMA journal_mode=DELETE')
    c.execute('PRAGMA synchronous=NORMAL')
    c.execute('PRAGMA temp_store=FILE')
    c.execute('PRAGMA cache_size=-150000')
    c.execute('CREATE TABLE island_codes (i INTEGER PRIMARY KEY, island_id TEXT UNIQUE NOT NULL)')
    c.execute('CREATE TABLE species_codes (s INTEGER PRIMARY KEY, species TEXT UNIQUE NOT NULL)')
    c.executemany('INSERT INTO island_codes VALUES(?,?)',enumerate(gids))
    c.executemany('INSERT INTO species_codes VALUES(?,?)',enumerate(species))
    c.execute('CREATE TABLE records (gbif_id INTEGER PRIMARY KEY,i INTEGER NOT NULL,s INTEGER NOT NULL,row INTEGER NOT NULL,col INTEGER NOT NULL,u REAL NOT NULL,block INTEGER NOT NULL)')
    c.commit();return c

def recover(a):
    import geopandas as gpd,shapely,rasterio
    import rasterio.transform
    root=pathlib.Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(root/'b_own_db_radiation_v146'))
    sys.path.insert(0,str(root/'b_own_db_radiation_v147'))
    import geography as geo
    from archives import assign
    m=pd.read_csv(a.manifest);idx=pd.read_csv(a.inventory)
    if len(m)!=103 or not m.download_key.is_unique or len(idx)!=103 or not idx.download_key.is_unique:raise ValueError('wrong original source universe')
    x=m.merge(idx[['download_key','metadata_verified','download_link']],on='download_key',validate='one_to_one')
    assert x.n_source_rows.sum()==120388699 and x.archive_bytes.sum()==15259474147
    g=gpd.read_file(a.gpkg,layer='islands').sort_values('island_id')
    assert len(g)==8256 and g.island_id.is_unique and g.crs.to_epsg()==4326 and geo.sha(a.gpkg)==geo.GPKG_SHA
    ids=g.island_id.to_numpy();tree=shapely.STRtree(g.geometry.to_numpy())
    elig_df=pd.read_csv(a.eligibility,low_memory=False)
    elig=set(elig_df.loc[elig_df.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    roster=pd.read_csv(a.roster,usecols=['island_id','species'],dtype=str)
    roster=roster[roster.species.isin(elig)&roster.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)&roster.island_id.isin(ids)].drop_duplicates()
    species=sorted(roster.species.unique());species_idx=dict(zip(species,range(len(species))))
    island_idx=dict(zip(ids,range(len(ids))))
    pairs=set(zip(roster.island_id.map(island_idx),roster.species.map(species_idx)))
    blocks={z:i for i,z in enumerate(sorted(x.block_id))}
    c=db_init(a.db,ids,species);stage=pathlib.Path(a.stage)
    dem=rasterio.open(stage/'elevation.tif')
    audits=[]
    # Three smallest nonempty archives validate actual source transport, then the
    # previously deferred giant, then all others. Order cannot change tie winner.
    x=x.sort_values(['archive_bytes','block_id'])
    pilot=x[x.n_source_rows.gt(0)].head(3)
    giant=x[x.n_source_rows.eq(86068010)]
    assert len(giant)==1
    ordered=pd.concat([pilot,giant,x[~x.block_id.isin(pd.concat([pilot,giant]).block_id)]])
    for r in ordered.itertuples(index=False):
        rec=dict(key=r.download_key,block_id=r.block_id,doi=r.doi,source_rows=int(r.n_source_rows),source_bytes=int(r.archive_bytes))
        if not bool(r.metadata_verified):
            rec['status']='metadata unverified'
        else:
            for attempt in range(2):
                state=dict(parsed_rows=0,coordinate_and_uncertainty_eligible=0,own_roster_polygon_match=0,grid_matches=0,invalid_gbif_ids=0)
                try:
                    def consume(f):
                        for d in pd.read_csv(f,sep='\t',dtype=str,usecols=lambda n:n in COLS,chunksize=250_000,quoting=3,on_bad_lines='skip'):
                            if not set(COLS)<=set(d):raise ValueError('missing exact source fields')
                            state['parsed_rows']+=len(d)
                            lat=pd.to_numeric(d.decimalLatitude,errors='coerce');lon=pd.to_numeric(d.decimalLongitude,errors='coerce');u=pd.to_numeric(d.coordinateUncertaintyInMeters,errors='coerce')
                            sp=d.species.map(species_idx)
                            ok=sp.notna()&lat.between(-90,90)&lon.between(-180,180)&u.gt(0)&u.le(1000)
                            if not ok.any():continue
                            gid=d.loc[ok,'gbifID']
                            valid=gid.fillna('').str.fullmatch(r'[1-9][0-9]{0,17}')
                            state['invalid_gbif_ids']+=int((~valid).sum())
                            ix=gid.index[valid]
                            if not len(ix):continue
                            state['coordinate_and_uncertainty_eligible']+=len(ix)
                            k=pd.DataFrame({'gbif_id':d.loc[ix,'gbifID'].astype('int64'),'s':sp.loc[ix].astype('int64'),'lat':lat.loc[ix],'lon':lon.loc[ix],'u':u.loc[ix]})
                            hit=assign(k.lon.to_numpy(),k.lat.to_numpy(),tree,ids)
                            k=k.loc[hit>=0].copy();k['i']=hit[hit>=0]
                            if k.empty:continue
                            keep=np.fromiter(((int(i),int(s)) in pairs for i,s in zip(k.i,k.s)),dtype=bool,count=len(k));k=k.loc[keep].copy()
                            if k.empty:continue
                            state['own_roster_polygon_match']+=len(k)
                            rr,cc=rasterio.transform.rowcol(dem.transform,k.lon,k.lat)
                            k['row']=rr;k['col']=cc
                            k=k[k.row.between(0,dem.height-1)&k.col.between(0,dem.width-1)]
                            c.executemany('INSERT INTO records VALUES(?,?,?,?,?,?,?) ON CONFLICT(gbif_id) DO UPDATE SET i=excluded.i,s=excluded.s,row=excluded.row,col=excluded.col,u=excluded.u,block=excluded.block WHERE excluded.u<records.u OR (excluded.u=records.u AND excluded.block<records.block)',((int(v.gbif_id),int(v.i),int(v.s),int(v.row),int(v.col),float(v.u),blocks[r.block_id]) for v in k.itertuples(index=False)))
                            state['grid_matches']+=len(k)
                            if state['parsed_rows']%2_000_000==0:print('SOURCE_PROGRESS',r.block_id,state['parsed_rows'],flush=True)
                    c.execute('BEGIN IMMEDIATE')
                    exact=ExactStream(r.download_link,r.archive_bytes,r.archive_sha256);read_members(exact,consume);exact.verify()
                    if state['parsed_rows']!=r.n_source_rows:raise ValueError(f'original row replay mismatch: {state["parsed_rows"]} != {r.n_source_rows}')
                    c.commit();rec.update(status='recovered_exact_archive',**state);break
                except Exception as exc:
                    c.rollback();rec.update(status='not recovered: stream/archive/parser verification failed',error=str(exc)[:300],**state)
                    print('SOURCE_ROLLBACK',r.block_id,attempt+1,rec['error'],flush=True)
                    # Reattempt only transport-like failure. Deterministic exact
                    # hash/parser/metadata failure is not reinterpreted.
                    if not isinstance(exc,(requests.RequestException,OSError)):break
        audits.append(rec)
        pathlib.Path(a.audit).write_text(json.dumps(audits,indent=2,allow_nan=False))
        print('SOURCE',r.block_id,rec['status'],rec.get('parsed_rows'),rec.get('grid_matches'),flush=True)
    # Only after all archived source transactions committed. Compact cell-level
    # deduplication stays inside runner; no exact locations in output artifacts.
    c.execute('CREATE INDEX IF NOT EXISTS record_cell ON records(i,s,row,col)')
    c.execute('CREATE TABLE cells AS SELECT i,s,row,col,MIN(u) AS u FROM records GROUP BY i,s,row,col')
    c.commit()
    stats=dict(source_universe=len(audits),exact_archives=sum(z['status']=='recovered_exact_archive' for z in audits),verified_original_rows=sum(z['source_rows'] for z in audits if z['status']=='recovered_exact_archive'),unique_GBIF_records=c.execute('SELECT COUNT(*) FROM records').fetchone()[0],unique_species_island_cells=c.execute('SELECT COUNT(*) FROM cells').fetchone()[0])
    pathlib.Path(a.receipt).write_text(json.dumps(stats,indent=2))
    print('FULL_RECOVERY',stats,flush=True);c.close();dem.close()

def selftest():
    import zipfile
    b=io.BytesIO()
    row='gbifID\tspecies\tdecimalLatitude\tdecimalLongitude\tcoordinateUncertaintyInMeters\n1\tX a\t1\t2\t100\n'
    with zipfile.ZipFile(b,'w',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr('metadata.xml','synthetic metadata')
        z.writestr('citations.txt','not occurrence data')
        with z.open('occurrence.txt','w',force_zip64=True) as f:f.write(row.encode())
    data=b.getvalue();seen=[]
    def consume(f):
        for d in pd.read_csv(f,sep='\t',dtype=str,chunksize=1):
            seen.extend(d.gbifID)
    read_members((data[i:i+17] for i in range(0,len(data),17)),consume)
    assert seen==['1']
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        c=db_init(pathlib.Path(d)/'test.sqlite',['i'],['X a'])
        c.execute('INSERT INTO records VALUES(1,0,0,1,2,100,0)');c.commit()
        c.execute('BEGIN');c.execute('INSERT INTO records VALUES(2,0,0,1,2,100,0)');c.rollback()
        assert c.execute('SELECT COUNT(*) FROM records').fetchone()[0]==1
        c.close()
    print('PASS streamed ZIP64 parsing and archive rollback')

if __name__=='__main__':
    if '--selftest' in sys.argv:selftest();sys.exit(0)
    p=argparse.ArgumentParser()
    for k in ['manifest','inventory','gpkg','roster','eligibility','stage','db','audit','receipt']:p.add_argument('--'+k,required=True)
    recover(p.parse_args())
