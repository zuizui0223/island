"""Original GBIF DOI availability and bounded, hash-verified coordinate recovery.
No biological point or species-cell table is exported.
"""
import argparse, concurrent.futures, hashlib, json, pathlib, sqlite3, sys, time, zipfile
import numpy as np,pandas as pd,requests

ROOT='https://api.gbif.org/v1/occurrence/download'
MAX_BYTES=2*1024**3
MAX_ROWS=15_000_000

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(2**20),b''):h.update(block)
    return h.hexdigest()

def meta(row):
    key=row.download_key
    result={'download_key':key,'doi':row.doi,'original_bytes':int(row.archive_bytes),'original_rows':int(row.n_source_rows),'planned':bool(row.archive_bytes<=MAX_BYTES and row.n_source_rows<=MAX_ROWS)}
    for attempt in range(3):
        try:
            r=requests.get(f'{ROOT}/{key}',timeout=(15,60),headers={'User-Agent':'island-B research provenance audit (original published download DOI)'})
            r.raise_for_status();d=r.json()
            result.update(http_status=r.status_code,remote_status=str(d.get('status','')),remote_key=str(d.get('key','')),remote_doi=str(d.get('doi','')),remote_bytes=d.get('size'),remote_total_records=d.get('totalRecords'),download_link=d.get('downloadLink'))
            actual_doi=result['remote_doi'].lower().replace('https://doi.org/','')
            result['metadata_verified']=bool(result['remote_key']==key and actual_doi==row.doi.lower() and result['remote_status'].upper()=='SUCCEEDED' and result['download_link'])
            return result
        except Exception as exc:
            result.update(metadata_verified=False,error=str(exc)[:250])
            time.sleep(attempt+1)
    return result

def inventory(path,out):
    d=pd.read_csv(path)
    assert len(d)==103 and d.download_key.is_unique and d.doi.is_unique
    assert d.archive_sha256.str.fullmatch('[0-9a-f]{64}').all()
    assert d.collection_status.eq('collected').all()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        rec=list(ex.map(meta,d.itertuples(index=False)))
    p=pd.DataFrame(rec);p.to_csv(out,index=False)
    print('ORIGINAL_ARCHIVE_INVENTORY',dict(all_sources=len(p),planned=int(p.planned.sum()),planned_rows=int(p.loc[p.planned,'original_rows'].sum()),planned_bytes=int(p.loc[p.planned,'original_bytes'].sum()),verified_metadata=int(p.metadata_verified.sum()),planned_metadata_verified=int((p.planned&p.metadata_verified).sum())),flush=True)

def stream_download(url,p,expected_sha,expected_bytes):
    # Use the server's published downloadLink, not a newly requested occurrence query.
    from urllib.parse import urlsplit
    u=urlsplit(url)
    if u.scheme!='https' or not (u.hostname=='gbif.org' or (u.hostname or '').endswith('.gbif.org')):
        raise ValueError('unexpected GBIF download host')
    for attempt in range(2):
        try:
            with requests.get(url,stream=True,timeout=(25,180),headers={'User-Agent':'island-B exact original DOI replay'},allow_redirects=True) as resp:
                resp.raise_for_status()
                n=0;h=hashlib.sha256()
                with p.open('wb') as f:
                    for x in resp.iter_content(2**20):
                        n+=len(x)
                        if n>expected_bytes:raise ValueError('source exceeds frozen archive byte length')
                        h.update(x);f.write(x)
            if n!=expected_bytes or h.hexdigest()!=expected_sha:raise ValueError('original archive digest/length mismatch')
            return
        except Exception:
            p.unlink(missing_ok=True)
            if attempt==1:raise
            time.sleep(3)

def create_db(path):
    c=sqlite3.connect(path)
    c.execute('PRAGMA journal_mode=WAL')
    c.execute('PRAGMA synchronous=NORMAL')
    c.execute('CREATE TABLE IF NOT EXISTS points (gbif_id TEXT PRIMARY KEY, island TEXT NOT NULL, species TEXT NOT NULL, row INT, col INT, u REAL, block TEXT)')
    return c

def assign(lon,lat,tree,ids):
    import shapely
    p=shapely.points(lon,lat)
    hit=tree.query(p,predicate='intersects')
    z=np.full(len(lon),-1,dtype=int)
    if hit.shape[1]:
        # polygons sorted lexicographically by original island ID.
        order=np.lexsort((hit[1],hit[0]))
        h=hit[:,order];first=np.r_[True,h[0,1:]!=h[0,:-1]]
        z[h[0,first]]=h[1,first]
    return z

def recover(a):
    import geopandas as gpd, shapely, rasterio
    import rasterio.transform
    syspath=pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v146'
    sys.path.insert(0,str(syspath))
    import geography as geo
    m=pd.read_csv(a.manifest)
    idx=pd.read_csv(a.inventory)
    x=m.merge(idx[['download_key','planned','metadata_verified','download_link']],on='download_key',validate='one_to_one')
    # Freeze all planned 102 sources even if metadata/transport fails. No substitution.
    g=gpd.read_file(a.gpkg,layer='islands').sort_values('island_id')
    assert len(g)==8256 and g.island_id.is_unique and g.crs.to_epsg()==4326 and geo.sha(a.gpkg)==geo.GPKG_SHA
    ids=g.island_id.to_numpy();tree=shapely.STRtree(g.geometry.to_numpy())
    el=pd.read_csv(a.eligibility,low_memory=False)
    elig=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    roster=pd.read_csv(a.roster,usecols=['island_id','species'],dtype=str)
    roster=roster[roster.species.isin(elig)&roster.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].drop_duplicates()
    pairs=pd.MultiIndex.from_frame(roster[['island_id','species']])
    c=create_db(a.db)
    stage=pathlib.Path(a.stage);stage.mkdir(parents=True,exist_ok=True)
    dem=rasterio.open(stage/'elevation.tif')
    audits=[]
    # Geographic order insensitive; hash and archive byte gates are source fixed.
    for row in x.sort_values(['archive_bytes','block_id']).itertuples(index=False):
        rec={'key':row.download_key,'block_id':row.block_id,'doi':row.doi,'source_rows':int(row.n_source_rows),'source_bytes':int(row.archive_bytes)}
        if not row.planned:rec['status']='deferred original archive >2 GiB or 15m rows'
        elif not row.metadata_verified:rec['status']='not recovered: metadata unverified'
        else:
            p=stage/'source_archive.zip'
            try:
                stream_download(row.download_link,p,row.archive_sha256,row.archive_bytes)
                nrow=ncoord=nmatch=0
                cnt=0
                with zipfile.ZipFile(p) as z:
                    names=[n for n in z.namelist() if n.lower().endswith(('.csv','.tsv','.txt'))]
                    if not names:raise ValueError('no GBIF occurrence table')
                    tab=max(names,key=lambda n:z.getinfo(n).file_size)
                    cols=['gbifID','species','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters']
                    with z.open(tab) as fh:
                        for d in pd.read_csv(fh,sep='\t',dtype=str,usecols=lambda n:n in cols,chunksize=200_000,quoting=3,on_bad_lines='skip'):
                            if not set(cols)<=set(d):raise ValueError('required exact coordinate fields absent')
                            nrow+=len(d)
                            lat=pd.to_numeric(d.decimalLatitude,errors='coerce');lon=pd.to_numeric(d.decimalLongitude,errors='coerce');u=pd.to_numeric(d.coordinateUncertaintyInMeters,errors='coerce')
                            ok=d.gbifID.notna()&d.species.isin(elig)&lat.between(-90,90)&lon.between(-180,180)&u.gt(0)&u.le(1000)
                            if not ok.any():continue
                            k=d.loc[ok,['gbifID','species']].copy();k['lat']=lat[ok];k['lon']=lon[ok];k['u']=u[ok];ncoord+=len(k)
                            hit=assign(k.lon.to_numpy(),k.lat.to_numpy(),tree,ids)
                            k=k[hit>=0].copy();k['island_id']=ids[hit[hit>=0]]
                            if k.empty:continue
                            k=k[pd.MultiIndex.from_frame(k[['island_id','species']]).isin(pairs)].copy()
                            if k.empty:continue
                            nmatch+=len(k)
                            rr,cc=rasterio.transform.rowcol(dem.transform,k.lon,k.lat)
                            k['row']=rr;k['col']=cc
                            k=k[k.row.between(0,dem.height-1)&k.col.between(0,dem.width-1)]
                            # Only actual source-record coordinates on original polygons, with
                            # exact own roster species/island match. No geocoded replacement.
                            c.executemany('INSERT INTO points VALUES(?,?,?,?,?,?,?) ON CONFLICT(gbif_id) DO UPDATE SET island=excluded.island,species=excluded.species,row=excluded.row,col=excluded.col,u=excluded.u,block=excluded.block WHERE excluded.u<points.u OR (excluded.u=points.u AND excluded.block<points.block)',((str(v.gbifID),v.island_id,v.species,int(v.row),int(v.col),float(v.u),row.block_id) for v in k.itertuples(index=False)))
                            cnt+=len(k)
                    # Collector originally skipped malformed rows with same parser.
                    if nrow!=row.n_source_rows:raise ValueError(f'frozen source-row replay differs: {nrow} vs {row.n_source_rows}')
                c.commit();rec.update(status='recovered_exact_archive',parsed_rows=nrow,coordinate_and_uncertainty_eligible=ncoord,own_roster_polygon_match=nmatch,grid_matches=cnt)
            except Exception as exc:
                c.rollback();rec.update(status='not recovered: exact archive or parsing failed',error=str(exc)[:300])
            finally:p.unlink(missing_ok=True)
        audits.append(rec)
        pathlib.Path(a.audit).write_text(json.dumps(audits,indent=2))
        print('SOURCE',row.block_id,rec['status'],{k:rec[k] for k in ('parsed_rows','grid_matches') if k in rec},flush=True)
    c.execute('CREATE INDEX IF NOT EXISTS points_cell ON points(island,species,row,col)')
    c.commit()
    print('RECOVERY_COMPLETE',dict(exact_archives=sum(t['status']=='recovered_exact_archive' for t in audits),unique_gbif_points=c.execute('SELECT COUNT(*) FROM points').fetchone()[0]),flush=True)
    c.close();dem.close()

def main():
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['inventory','recover']);p.add_argument('--manifest',required=True);p.add_argument('--inventory',required=True);p.add_argument('--gpkg');p.add_argument('--roster');p.add_argument('--eligibility');p.add_argument('--stage');p.add_argument('--db');p.add_argument('--audit');a=p.parse_args()
    if a.mode=='inventory':inventory(a.manifest,a.inventory)
    else:recover(a)
if __name__=='__main__':main()
