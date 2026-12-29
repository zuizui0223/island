"""v148.2: one prepared polygon check per distinct island cell, one SQL
centroid pass over all species cells; no public or plaintext coordinate export."""
import argparse,contextlib,io,json,pathlib,sqlite3,zipfile,time
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
from seal import encrypt,centroid_table
import compact_niches as base
BIO=base.BIO

def note(*s):
    print(time.strftime('%H:%M:%S'),*s,flush=True)

def unique_cells(c):
    # On-disk sort; do not load repeated species strings/geometry into RAM.
    q=pd.read_sql_query('SELECT i,row,col,MIN(u) AS u FROM cells GROUP BY i,row,col ORDER BY i,row,col',c)
    return q.astype({'i':'int32','row':'int32','col':'int32'})

def mask(q,g,transform):
    import shapely
    # Geometry is prepared once per island and only unique cells are tested.
    keep=np.zeros(len(q),dtype=bool)
    for i,ix in q.groupby('i',sort=False).indices.items():
        geom=g.loc[int(i),'geometry'];shapely.prepare(geom)
        r=q.row.to_numpy()[ix].astype(float)+.5
        c=q.col.to_numpy()[ix].astype(float)+.5
        x=transform.a*c+transform.b*r+transform.c
        y=transform.d*c+transform.e*r+transform.f
        # intersects retains exact boundary inclusions, as in v148.1.
        keep[ix]=shapely.intersects(geom,shapely.points(x,y))
    return q.loc[keep].reset_index(drop=True)

def sample(q,g,stage):
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.vrt import WarpedVRT
    with contextlib.ExitStack() as stack:
        dem=stack.enter_context(rasterio.open(stage/'elevation.tif'))
        q=mask(q,g,dem.transform)
        note('EXACT_POLYGON_UNIQUE_LAND_CELLS',len(q))
        xy=q[['row','col']].drop_duplicates().reset_index(drop=True)
        rr=xy.row.to_numpy();cc=xy.col.to_numpy()
        xy['elevation']=base.cell_values(dem,rr,cc)*dem.scales[0]+dem.offsets[0]
        xy.loc[~xy.elevation.between(-500,9000),'elevation']=np.nan
        note('DEM_SAMPLED',len(xy))
        envs={'elevation':['elevation']}
        climate=[]
        for k in BIO:
            p=stage/f'bio{k}.tif'
            if not p.exists():continue
            ds=stack.enter_context(rasterio.open(p))
            contract,_,err=base.gg.raster_contract(ds)
            if contract is None:
                note('UNAVAILABLE_CLIMATE',k,err);continue
            opts={'src_nodata':contract['nodata'],'nodata':contract['nodata']} if contract['nodata'] is not None else ({'src_nodata':float('nan'),'nodata':float('nan')} if contract['mask']=='explicit_nan' else {'add_alpha':True})
            vrt=stack.enter_context(WarpedVRT(ds,crs=dem.crs,transform=dem.transform,width=dem.width,height=dem.height,resampling=Resampling.nearest,**opts))
            name=f'clim{k}'
            xy[name]=base.cell_values(vrt,rr,cc)*ds.scales[0]+ds.offsets[0]
            climate.append(name);note('CLIMATE_SAMPLED',k,len(xy))
        if len(climate)==len(BIO) and xy[climate].notna().all(axis=1).any():envs['climate']=climate
        q=q.merge(xy,on=['row','col'],validate='many_to_one')
    return q,envs

def pool(q,env,unc):
    v=q[q.u.le(unc)].dropna(subset=env).copy()
    unique=v[['row','col']+env].drop_duplicates(['row','col'])
    sd=unique[env].std(ddof=0);mu=unique[env].mean()
    if len(unique)<3 or not np.isfinite(sd).all() or (sd<=1e-12).any():return None
    v[env]=(v[env]-mu)/sd
    V=v.groupby('i')[env].var(ddof=1).sum(axis=1,min_count=len(env)).rename('V')
    M=v.groupby('i').size().rename('M')
    p=pd.concat([V,M],axis=1);p=p[p.V.gt(1e-12)&p.M.ge(3)]
    return p,mu,sd,len(unique)

def aggregate(c,q,envs):
    # Private temp database: no string species, point, cell, or status table exported.
    cols=list(dict.fromkeys(k for e in envs.values() for k in e))
    c.execute('DROP TABLE IF EXISTS envcells')
    c.execute('CREATE TABLE envcells (i INTEGER,row INTEGER,col INTEGER,'+','.join(k+' REAL' for k in cols)+',PRIMARY KEY(i,row,col)) WITHOUT ROWID')
    def rows():
        for v in q[['i','row','col']+cols].itertuples(index=False,name=None):
            yield (int(v[0]),int(v[1]),int(v[2]),*(float(x) if np.isfinite(x) else None for x in v[3:]))
    c.executemany('INSERT INTO envcells VALUES('+','.join(['?']*(3+len(cols)))+')',rows());c.commit()
    note('ENV_CELL_INDEX_READY',len(q))
    # SQLite scans the integer species-cell table once, grouped by island/species.
    c.execute('CREATE INDEX IF NOT EXISTS cells_is ON cells(i,s)');c.commit()
    note('SPECIES_CELL_INDEX_READY')
    terms=[];panels=[]
    for name,env in envs.items():
        for unc in (500,1000):
            pp=pool(q,env,unc)
            if pp is None:continue
            tag=f'{name}_{unc}'
            ok=f'c.u<={unc} AND '+' AND '.join('e.'+k+' IS NOT NULL' for k in env)
            terms.append(f'COUNT(CASE WHEN {ok} THEN 1 END) AS n_{tag}')
            for k in env:terms.append(f'AVG(CASE WHEN {ok} THEN e.{k} END) AS {tag}_{k}')
            panels.append((tag,name,unc,env,pp))
    if not panels:raise ValueError('no qualified environmental cells')
    sql='SELECT c.i,c.s,'+','.join(terms)+' FROM cells c INDEXED BY cells_is JOIN envcells e ON c.i=e.i AND c.row=e.row AND c.col=e.col GROUP BY c.i,c.s'
    note('ONE_PASS_SQL_CENTROIDS_START',len(panels))
    a=pd.read_sql_query(sql,c)
    note('ONE_PASS_SQL_CENTROIDS_FINISH',len(a))
    i_map=pd.read_sql_query('SELECT i,island_id FROM island_codes',c).set_index('i').island_id
    s_map=pd.read_sql_query('SELECT s,species FROM species_codes',c).set_index('s').species
    tables=[]
    for tag,name,unc,env,(p,mu,sd,nunique) in panels:
        s=a.loc[a[f'n_{tag}'].ge(3),['i','s',f'n_{tag}']+[f'{tag}_{k}' for k in env]].copy()
        s=s.rename(columns={f'n_{tag}':'n_cells',**{f'{tag}_{k}':k for k in env}})
        s[env]=(s[env]-mu)/sd
        s=s.merge(p,left_on='i',right_index=True,validate='many_to_one')
        s['island_id']=s.i.map(i_map);s['species']=s.s.map(s_map)
        assert s[['island_id','species']].notna().all().all() and (s.n_cells<=s.M).all()
        s=s[['island_id','species']+env+['n_cells','V','M']]
        rec=dict(name=name,unc=unc,env=env,member=tag+'.csv',global_unique_cells=nunique,mean=mu.to_dict(),sd=sd.to_dict(),centroids=len(s),islands=int(s.island_id.nunique()))
        note('CENTROID_PANEL',name,unc,len(s),rec['islands'])
        tables.append((s,rec))
    return tables

def write_sealed(tables,public_path,destination,receipt_path):
    pub=serialization.load_pem_public_key(pathlib.Path(public_path).read_bytes())
    receipt={'format':'authenticated derived centroids, no coordinates or GBIF IDs','panels':[r for _,r in tables]}
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for s,r in tables:z.writestr(r['member'],s.to_csv(index=False).encode())
        z.writestr('receipt.json',json.dumps(receipt,allow_nan=False))
    pathlib.Path(destination).write_bytes(encrypt(buf.getvalue(),pub))
    pathlib.Path(receipt_path).write_text(json.dumps(receipt,indent=2,allow_nan=False))
    note('SEALED_DERIVED_CENTROIDS_READY')

def selftest():
    c=sqlite3.connect(':memory:')
    c.executescript('CREATE TABLE cells(i INTEGER,s INTEGER,row INTEGER,col INTEGER,u REAL);CREATE TABLE island_codes(i INTEGER,island_id TEXT);CREATE TABLE species_codes(s INTEGER,species TEXT);')
    c.executemany('INSERT INTO island_codes VALUES(?,?)',[(0,'a'),(1,'b')])
    c.executemany('INSERT INTO species_codes VALUES(?,?)',[(0,'X a'),(1,'X b'),(2,'X c')])
    d=pd.DataFrame([(i,s,r,1,100 if r<5 else 800) for i in range(2) for s in range(3) for r in range(s,7)],columns=['i','s','row','col','u'])
    c.executemany('INSERT INTO cells VALUES(?,?,?,?,?)',d.itertuples(index=False,name=None));c.commit()
    q=unique_cells(c);q['elevation']=q.row.astype(float);q['clim1']=q.row**2.;q['clim12']=q.row*3.
    # Same spatial grid across two polygons: global scaling counts each cell once.
    q.loc[q.row.eq(6),'clim12']=np.nan
    envs={'elevation':['elevation'],'climate':['clim1','clim12']}
    test=aggregate(c,q,envs)
    point=d.merge(q.drop(columns='u'),on=['i','row','col'],validate='many_to_one')
    point['island_id']=point.i.map({0:'a',1:'b'});point['species']=point.s.map({0:'X a',1:'X b',2:'X c'})
    for s,r in test:
        old,_=centroid_table(point,r['env'],r['unc'])
        cols=['island_id','species']+r['env']+['n_cells','V','M']
        pd.testing.assert_frame_equal(s[cols].sort_values(cols[:2]).reset_index(drop=True),old[cols].sort_values(cols[:2]).reset_index(drop=True),check_dtype=False,rtol=1e-10,atol=1e-12)
    note('PASS single-pass centroid/availability exact equivalence to v148')
    try:
        import shapely
        from shapely.geometry import Polygon
        from affine import Affine
    except ImportError:
        note('Spatial test requires pinned Actions spatial dependencies');return
    pp=Polygon([(0,0),(4,0),(4,4),(0,4)],holes=[[(1,1),(3,1),(3,3),(1,3)]])
    q=pd.DataFrame({'i':[0]*4,'row':[0,1,3,4],'col':[0,1,3,4],'u':[100]*4})
    gg=pd.DataFrame({'geometry':[pp]},index=[0])
    out=mask(q,gg,Affine.identity())
    assert out.row.tolist()==[0,3]
    note('PASS prepared exact polygon mask with hole')

def main(a):
    import geopandas as gpd
    c=sqlite3.connect(a.db);c.execute('PRAGMA temp_store=FILE');c.execute('PRAGMA cache_size=-180000')
    # Release obsolete records and their index; unique exact species-cell table is all we need.
    c.execute('DROP TABLE IF EXISTS records');c.commit()
    q=unique_cells(c);note('DISTINCT_ISLAND_CELLS',len(q))
    g=gpd.read_file(a.gpkg,layer='islands').set_index('island_id')
    code=pd.read_sql_query('SELECT i,island_id FROM island_codes',c).set_index('i')
    g=code.join(g[['geometry']],on='island_id',validate='one_to_one')
    assert len(g)==8256 and g.geometry.notna().all()
    q,envs=sample(q,g,pathlib.Path(a.stage))
    tables=aggregate(c,q,envs);c.close()
    write_sealed(tables,a.public_key,a.sealed,a.receipt)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['db','gpkg','stage','public_key','sealed','receipt']:p.add_argument('--'+k)
    a=p.parse_args()
    if a.selftest:selftest()
    else:main(a)
