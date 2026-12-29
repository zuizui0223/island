"""Actual within-island observed environmental differentiation; aggregate only."""
import argparse,contextlib,json,pathlib,sqlite3,sys
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
P=pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v146'
sys.path.insert(0,str(P))
import models as m
import geography as gg
b=m.b
BIO=[1,4,12,15]
def cell_values(ds,rows,cols):
    """Read bounded windows grouped by source grid blocks, not per point."""
    from rasterio.windows import Window
    out=np.full(len(rows),np.nan,float)
    if not len(rows):return out
    bl=256
    keys=(rows//bl)*(int(np.ceil(ds.width/bl)))+cols//bl
    order=np.argsort(keys,kind='stable');counts=np.flatnonzero(np.r_[True,np.diff(keys[order])!=0,True])
    for a,z in zip(counts[:-1],counts[1:]):
        j=order[a:z];loR=int(rows[j].min());hiR=int(rows[j].max());loC=int(cols[j].min());hiC=int(cols[j].max())
        window=Window(loC,loR,hiC-loC+1,hiR-loR+1)
        x=ds.read(1,window=window,masked=True).astype('float64').filled(np.nan)
        out[j]=x[rows[j]-loR,cols[j]-loC]
    return out

def sample(a):
    import geopandas as gpd,shapely,rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.enums import Resampling
    c=sqlite3.connect(a.db)
    # The grid-cell table remains only on this runner. Coordinate uncertainty
    # threshold is applied again in each panel; exact duplicate cells are one unit.
    d=pd.read_sql_query('SELECT ic.island_id,sc.species,cell.row,cell.col,cell.u FROM cells cell JOIN island_codes ic ON cell.i=ic.i JOIN species_codes sc ON cell.s=sc.s',c);c.close()
    if d.empty:return d,False,{'unique_species_cells':0}
    g=gpd.read_file(a.gpkg,layer='islands').set_index('island_id');assert len(g)==8256 and g.index.is_unique
    stage=pathlib.Path(a.stage)
    with contextlib.ExitStack() as stack:
        dem=stack.enter_context(rasterio.open(stage/'elevation.tif'))
        # A valid land pixel must have its centre inside the same exact polygon;
        # reject coastal ambiguity rather than moving points to an adjacent pixel.
        x,y=rasterio.transform.xy(dem.transform,d.row.to_numpy(),d.col.to_numpy(),offset='center')
        pts=shapely.points(x,y);geom=g.loc[d.island_id,'geometry'].to_numpy()
        d=d.loc[shapely.intersects(geom,pts)].copy()
        if d.empty:return d,False,{'unique_species_cells':0,'status':'all grid centres excluded'}
        cells=d[['row','col']].drop_duplicates().reset_index(drop=True)
        rr=cells.row.to_numpy();cc=cells.col.to_numpy()
        cells['elevation']=cell_values(dem,rr,cc)*dem.scales[0]+dem.offsets[0]
        cells.loc[~cells.elevation.between(-500,9000),'elevation']=np.nan
        available=True
        for k in BIO:
            p=stage/f'bio{k}.tif'
            if not p.exists():available=False;continue
            ds=stack.enter_context(rasterio.open(p));contract,metadata,error=gg.raster_contract(ds)
            if contract is None:available=False;continue
            opts={'src_nodata':contract['nodata'],'nodata':contract['nodata']} if contract['nodata'] is not None else ({'src_nodata':float('nan'),'nodata':float('nan')} if contract['mask']=='explicit_nan' else {'add_alpha':True})
            vrt=stack.enter_context(WarpedVRT(ds,crs=dem.crs,transform=dem.transform,width=dem.width,height=dem.height,resampling=Resampling.nearest,**opts))
            cells[f'clim{k}']=cell_values(vrt,rr,cc)*ds.scales[0]+ds.offsets[0]
        d=d.merge(cells,on=['row','col'],validate='many_to_one')
    climate_cols=[f'clim{k}' for k in BIO]
    available=bool(available and all(k in d for k in climate_cols) and d[climate_cols].notna().all(axis=1).any())
    audit={'unique_species_cells':len(d),'islands_with_observed_cells':int(d.island_id.nunique()),'species_with_observed_cells':int(d.species.nunique()),'elevation_valid_species_cells':int(d.elevation.notna().sum()),'climate_valid_species_cells':int(d[climate_cols].notna().all(axis=1).sum()) if available else 0}
    return d,available,audit

def expected_centroid_dispersion(availability_trace,n_cells,M):
    # Uniform draws WITHOUT replacement from the sampled island pool, independent
    # among species. This preserves species cell counts in the expectation.
    k=np.asarray(n_cells,float)
    if M<2 or not len(k) or (k>M).any():return np.nan
    return float(max(0.,2*availability_trace*np.mean(1/k-1/M)))

def niche_panel(d,roster,traits,env,min_cells=3,unc=500):
    q=d[d.u.le(unc)].dropna(subset=env).copy()
    if q.empty:return pd.DataFrame(),{}
    # Scale absolute environmental coordinates globally across distinct sampled
    # cells; not across record counts. Climate sample is conditional on observations.
    unique=q[['row','col']+env].drop_duplicates(['row','col'])
    sd=unique[env].std(ddof=0)
    if (sd<=1e-12).any():return pd.DataFrame(),{'status':'constant environment'}
    q[env]=(q[env]-unique[env].mean())/sd
    q['genus']=q.species.str.split().str[0]
    pool=q.drop_duplicates(['island_id','row','col'])
    pools={i:(len(g),float(g[env].var(ddof=1).sum())) for i,g in pool.groupby('island_id') if len(g)>=2}
    s=q.groupby(['island_id','genus','species'],as_index=False).agg(**{k:(k,'mean') for k in env},n_cells=('row','size'))
    s=s[s.n_cells.ge(min_cells)].merge(traits[['flower_color','flower_shape']],left_on='species',right_index=True,how='left')
    rr=roster.copy();rr['genus']=rr.species.str.split().str[0]
    total=rr.groupby(['island_id','genus']).species.nunique()
    rows=[]
    for (isl,gen),x in s.groupby(['island_id','genus']):
        if len(x)<3 or isl not in pools:continue
        M,V=pools[isl]
        if not np.isfinite(V) or V<=1e-12:continue
        y=x.dropna(subset=['flower_color','flower_shape'])
        def disp(z):
            if len(z)<3:return (np.nan,np.nan,np.nan)
            absd=b.sqdis(z[env]);null=expected_centroid_dispersion(V,z.n_cells,M)
            return absd,absd/(2*V),(absd-null)/(2*V)
        a,r,n=disp(x);aa,rrr,nn=disp(y)
        n_roster=total.get((isl,gen),0)
        if n_roster<len(x):raise ValueError('own roster support mismatch')
        rows.append(dict(island_id=isl,genus=gen,n_all=len(x),n_match=len(y),rich_all=np.log(len(x)),rich_match=np.log(len(y)) if len(y)>=3 else np.nan,rich_roster=np.log(n_roster),climate_raw_all=a,climate_relative_all=r,climate_excess_all=n,climate_raw_match=aa,climate_relative_match=rrr,climate_excess_match=nn,functional=(b.mismatch(y.flower_color)+b.mismatch(y.flower_shape))/2 if len(y)>=3 else np.nan,coordinate_coverage=len(x)/n_roster,trait_coverage=len(y)/len(x),log_pool=np.log1p(M),mean_log_cells=float(np.log(x.n_cells).mean()),mean_log_cells_matched=float(np.log(y.n_cells).mean()) if len(y)>=3 else np.nan))
    return pd.DataFrame(rows),{'islands':int(q.island_id.nunique()),'species':int(q.species.nunique()),'species_cell_rows':len(q),'species_with_min_cells':int(s.species.nunique()),'genus_island_rows':len(rows)}

def contexts(geo,raster,effort):
    g=b.geography(pd.read_csv(geo,low_memory=False))
    r=m.prepare(raster)
    u=b.xyz(g.island_latitude,g.island_longitude)
    g['inner_gap']=np.log1p(b.km(cKDTree(u).query(u,k=2)[0][:,1]))
    g['outer_gap']=np.log1p(g.distance_to_continent_km);g['area']=np.log1p(g.area_km2);g['bombus']=g.environmental_compatibility_mean;g['abs_lat']=g.island_latitude.abs()
    g['block']=(np.floor((g.island_latitude+90)/10).astype(int).astype(str)+'_'+np.floor((g.island_longitude+180)/10).astype(int).astype(str))
    g['group']=g.island_id
    f=pd.read_csv(effort,usecols=['island_id','n_records'])
    g=g.merge(f,on='island_id',how='left',validate='one_to_one');g['effort']=np.log1p(g.n_records)
    g=g.merge(r[['island_id','relief','fragment','climate']],on='island_id',how='left',validate='one_to_one').rename(columns={'relief':'within_relief','fragment':'within_fragment','climate':'within_climate'})
    return g

def fit_panels(tab,g):
    if tab.empty:return {'status':'no coordinate support'}
    d=tab.merge(g,on='island_id',validate='many_to_one')
    focal=['area','inner_gap','outer_gap','bombus','within_relief','within_fragment']
    if d.within_climate.notna().sum()>=200:focal.append('within_climate')
    b.FOCAL=focal
    xs=focal+b.PC+['abs_lat','effort','coordinate_coverage','log_pool']
    out={}
    for y in ['climate_raw','climate_relative','climate_excess']:
        out['all_'+y]=b.fit(d,['rich_all',y+'_all'],xs+['mean_log_cells'])
        out['matched_'+y]=b.fit(d,['rich_match',y+'_match','functional'],xs+['trait_coverage','mean_log_cells_matched'])
    # Own full observed genus roster count, same coordinate/trait-supported rows.
    out['roster_count_sensitivity']=b.fit(d,['rich_roster','climate_excess_all'],xs+['mean_log_cells'])
    remote=d[d.distance_to_continent_km.ge(300)]
    out['remote_observed_count']=b.fit(remote,['rich_all','climate_excess_all'],xs+['mean_log_cells'])
    out['remote_matched']=b.fit(remote,['rich_match','climate_excess_match','functional'],xs+['trait_coverage','mean_log_cells_matched'])
    return out

def selftest():
    assert np.isclose(expected_centroid_dispersion(1.,[2,2],4),.5)
    assert expected_centroid_dispersion(1.,[4,4],4)==0.
    assert np.isnan(expected_centroid_dispersion(1.,[5],4))
    print('PASS actual-cell availability null identities')

def main(a):
    d,clim,support=sample(a)
    if d.empty:
        pathlib.Path(a.output).write_text(json.dumps({'status':'no recovered eligible coordinates','support':support},indent=2));return
    e=pd.read_csv(a.evidence,low_memory=False);ch=pd.read_csv(a.channels,low_memory=False)
    roster=pd.read_csv(a.roster,usecols=['island_id','species'],dtype=str).drop_duplicates()
    e1=pd.read_csv(a.eligibility,low_memory=False)
    eligible=set(e1.loc[e1.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    roster=roster[roster.species.isin(eligible)&roster.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)]
    g=contexts(a.geo,a.raster,a.effort)
    envs={'elevation':['elevation']}
    if clim:envs['climate']=[f'clim{k}' for k in BIO]
    from seal import seal_centroids
    seal_centroids(d,envs,a.public_key,a.sealed)
    out={'status':'actual own original archived locations, observed environmental niche only','climate_rasters_available':clim,'recovery_support':support,'panels':[]}
    for name,env in envs.items():
        for mode,unc,k in [('strict',500,3),('reported',500,3),('strict',1000,3),('strict',500,5)]:
            t=b.traits(e,ch,mode)
            z,s=niche_panel(d,roster,t,env,k,unc)
            o={'environment':name,'trait_mode':mode,'max_uncertainty_m':unc,'minimum_distinct_cells':k,'support':s,'tests':fit_panels(z,g)}
            out['panels'].append(o)
            print('WITHIN_ISLAND_PANEL',name,mode,unc,k,s,flush=True)
            pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__))))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['db','gpkg','stage','roster','evidence','channels','eligibility','geo','raster','effort','output','public_key','sealed']:p.add_argument('--'+k)
    a=p.parse_args()
    if a.selftest:selftest()
    else:main(a)
