"""Compute raster-derived geographic opportunity on verified GSHHG polygons."""
import argparse, contextlib, hashlib, json, math, pathlib, subprocess, zipfile
import numpy as np
import pandas as pd
from scipy import ndimage

DEM_URLS=[
 "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_30s_elev.zip",
 "https://biogeo.ucdavis.edu/data/worldclim/v2.1/base/wc2.1_30s_elev.zip"]
BIO=[1,4,12,15]
CHELSA_ROOTS=[
 "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio",
 "https://os.zhdk.cloud.switch.ch/envicloud/chelsav2/GLOBAL/climatologies/1981-2010/bio",
 "https://os.zhdk.cloud.switch.ch/envicloud/chelsa/chelsa_V2/GLOBAL/climatologies/1981-2010/bio"]
GPKG_SHA="ad07855d6194b205329f48b052cb93b5057f4fd71d8a0e6aab14740b9c37854a"
MAX_PIX=1_600_000
NATIVE_RES=1/120
STRUCT8=np.ones((3,3),int)
STRUCT4=ndimage.generate_binary_structure(2,1)

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for x in iter(lambda:f.read(1024*1024),b''):h.update(x)
    return h.hexdigest()

def fetch(urls,path):
    for url in urls:
        temp=path.with_suffix(path.suffix+'.part')
        result=subprocess.run(['curl','-fL','-sS','--connect-timeout','25','--max-time','1200','--retry','2','--retry-delay','5',url,'-o',str(temp)])
        if result.returncode==0 and temp.exists() and temp.stat().st_size>100_000:
            temp.replace(path)
            return url
        temp.unlink(missing_ok=True)
    return None

def pair_mass(w):
    return max(0.,float(w.sum()**2-np.square(w).sum()))

def partition_pair_mass(labels,w):
    # weights in square km, denominator excludes pairing a cell with itself
    sums=np.bincount(labels.ravel(),weights=w.ravel())
    squares=np.bincount(labels.ravel(),weights=np.square(w).ravel())
    return max(0.,float((sums[1:]**2-squares[1:]).sum()))

def fragments(elev, valid, w, width=250, connectivity=8):
    """Probability that same-elevation pairs on same connected land are in different patches.
    Conditional denominator excludes sea-separated land components and different elevation bands.
    """
    structure=STRUCT8 if connectivity==8 else STRUCT4
    land,_=ndimage.label(valid,structure)
    if valid.sum()<2:return 0.,0.
    bands=np.zeros(elev.shape,dtype=np.int32)
    bands[valid]=np.floor(elev[valid]/width).astype(np.int32)
    numerator=denom=0.
    for k in np.unique(bands[valid]):
        sel=valid&(bands==k)
        ww=w*sel
        broad=partition_pair_mass(land,ww)
        if broad<=0:continue
        patch,_=ndimage.label(sel,structure)
        narrow=partition_pair_mass(patch,ww)
        denom+=broad
        numerator+=max(0.,broad-narrow)
    return numerator,denom

def quantile(v,w,p):
    order=np.argsort(v);v=v[order];w=w[order]
    return float(np.interp(p,(np.cumsum(w)-.5*w)/w.sum(),v))

def stats(v,w):
    if len(v)<2 or w.sum()<=0:return np.nan,np.nan
    m=np.average(v,weights=w)
    return float(m),float(np.average((v-m)**2,weights=w))

def selftest():
    e=np.array([[0,0,500,0,0],[0,0,500,0,0],[0,0,500,0,0]],float)
    valid=np.ones_like(e,dtype=bool);w=np.ones_like(e)
    n,d=fragments(e,valid,w)
    assert n>0 and 0<n/d<1
    n,d=fragments(np.zeros_like(e),valid,w);assert n==0 and d>0
    mask=valid.copy();mask[:,2]=False
    n,d=fragments(np.zeros_like(e),mask,w);assert n==0 and d>0
    # Entire width in same band: connected notwithstanding relief within band.
    n,d=fragments(e,valid,w,width=1000);assert n==0 and d>0
    assert np.isclose(pair_mass(np.ones(5)),20)
    print('PASS: same-band fragmentation, sea exclusions, weighted pairs')
    try:
        from rasterio.io import MemoryFile
        from rasterio.transform import from_origin
        from shapely.geometry import box
    except ImportError:
        print('Raster integration test requires spatial dependencies; runner executes it')
        return
    with MemoryFile() as f:
        with f.open(driver='GTiff',height=8,width=8,count=1,dtype='float32',crs='EPSG:4326',transform=from_origin(0,8/120,1/120,1/120),nodata=-9999) as ds:
            v=np.zeros((8,8),dtype='float32');v[:,3:5]=500;ds.write(v,1)
            out=metrics(box(0,0,8/120,8/120),ds,[])
            assert out['n_dem_cells']==64 and out['elev_p90']>out['elev_p10'] and out['frag250']>0
            # No valid interior cell must not be manufactured at a representative point.
            out=metrics(box(0,0,.0001,.0001),ds,[])
            assert out['n_dem_cells']==0 and 'elev_p90' not in out
    print('PASS: exact polygon raster masking and terrain metric integration')

def acquire(directory):
    import rasterio
    directory.mkdir(parents=True,exist_ok=True)
    ledger={}
    zp=directory/'wc2.1_30s_elev.zip'
    url=fetch(DEM_URLS,zp)
    if url is None:raise RuntimeError('No verified WorldClim 30s elevation archive could be acquired')
    with zipfile.ZipFile(zp) as z:
        n=[x for x in z.namelist() if x.lower().endswith('.tif')]
        if len(n)!=1:raise ValueError('unexpected elevation archive members')
        dem=directory/'elevation.tif'
        with z.open(n[0]) as i,dem.open('wb') as o:
            import shutil
            shutil.copyfileobj(i,o)
    ledger['elevation']={'url':url,'archive_sha256':sha(zp),'raster_sha256':sha(dem)}
    zp.unlink()
    for bio in BIO:
        basename=f'CHELSA_bio{bio}_1981-2010_V.2.1.tif'
        p=directory/basename
        url=fetch([f'{u}/{basename}' for u in CHELSA_ROOTS],p)
        if url:
            try:
                with rasterio.open(p) as ds:
                    if ds.crs is None or ds.count!=1 or ds.nodata is None or abs(ds.res[0]-NATIVE_RES)>1e-5:raise ValueError('Unexpected climate raster')
                ledger[f'bio{bio}']={'url':url,'raster_sha256':sha(p)}
            except Exception as exc:
                ledger[f'bio{bio}']={'status':'unreadable','error':str(exc)[:200]};p.unlink(missing_ok=True)
        else:ledger[f'bio{bio}']={'status':'not acquired'}
    (directory/'raster_source_receipt.json').write_text(json.dumps(ledger,indent=2))
    print('RASTER_SOURCES',json.dumps(ledger),flush=True)

def metrics(geom,dem,bios):
    from rasterio.features import geometry_mask
    from rasterio.windows import from_bounds,Window
    from affine import Affine
    from shapely.geometry import mapping
    parts=list(geom.geoms) if geom.geom_type=='MultiPolygon' else [geom]
    elevations=[];eweights=[];climates=[];cweights=[]
    n_mask=n_dem=n_clim=0;mask_area=dem_area=clim_area=0.;max_stride=1
    frag={a:[0.,0.] for a in ('frag250','frag500','frag250_4')}
    for part in parts:
        if part.is_empty:continue
        win=from_bounds(*part.bounds,transform=dem.transform)
        r0=max(0,math.floor(win.row_off));c0=max(0,math.floor(win.col_off))
        r1=min(dem.height,math.ceil(win.row_off+win.height));c1=min(dem.width,math.ceil(win.col_off+win.width))
        H,W=r1-r0,c1-c0
        if H<=0 or W<=0:continue
        stride=max(1,math.ceil(math.sqrt(H*W/MAX_PIX)))
        h,w=math.ceil(H/stride),math.ceil(W/stride)
        max_stride=max(max_stride,stride)
        window=Window(c0,r0,W,H)
        transform=dem.window_transform(window)*Affine.scale(W/w,H/h)
        land=geometry_mask([mapping(part)],out_shape=(h,w),transform=transform,invert=True,all_touched=False)
        if not land.any():continue
        # Cell areas in km² by latitude; appropriate at 30 arcsec, no latitude sampling weighting artifact.
        lat=transform.f+(np.arange(h)+.5)*transform.e
        ww=np.broadcast_to((111.195**2*abs(transform.a*transform.e)*np.cos(np.radians(lat)))[:,None],(h,w))
        e=dem.read(1,window=window,out_shape=(h,w),masked=True).astype('float64').filled(np.nan)
        e=e*dem.scales[0]+dem.offsets[0]
        ve=land&np.isfinite(e)&(e>-500)&(e<9000)
        n_mask+=int(land.sum());mask_area+=float(ww[land].sum())
        n_dem+=int(ve.sum());dem_area+=float(ww[ve].sum())
        if ve.any():elevations.append(e[ve]);eweights.append(ww[ve])
        for key,band,conn in [('frag250',250,8),('frag500',500,8),('frag250_4',250,4)]:
            a,b=fragments(e,ve,ww,band,conn);frag[key][0]+=a;frag[key][1]+=b
        if len(bios)==len(BIO):
            vals=[]
            for ds,scale,offset in bios:
                v=ds.read(1,window=window,out_shape=(h,w),masked=True).astype('float64').filled(np.nan)
                vals.append(v*scale+offset)
            vc=land&np.logical_and.reduce([np.isfinite(x) for x in vals])
            n_clim+=int(vc.sum());clim_area+=float(ww[vc].sum())
            if vc.any():
                climates.append(np.column_stack([x[vc] for x in vals]));cweights.append(ww[vc])
    result={'n_mask_cells':n_mask,'n_dem_cells':n_dem,'n_climate_cells':n_clim,'mask_area_km2':mask_area,'dem_area_km2':dem_area,'climate_area_km2':clim_area,'max_native_stride':max_stride}
    elev_pass=n_dem>=8 and mask_area>0 and dem_area/mask_area>=.8
    if elev_pass:
        v=np.concatenate(elevations);w=np.concatenate(eweights)
        result.update(elev_p10=quantile(v,w,.1),elev_p90=quantile(v,w,.9),elev_min=float(v.min()),elev_max=float(v.max()))
        for key,(a,b) in frag.items():result[key]=a/b if b>0 else np.nan
    if n_clim>=8 and mask_area>0 and clim_area/mask_area>=.8:
        v=np.concatenate(climates);w=np.concatenate(cweights)
        for i,b in enumerate(BIO):
            m,var=stats(v[:,i],w);result[f'bio{b}_mean']=m;result[f'bio{b}_var']=var
    return result

def derive(gpkg,geo,stage,out):
    import geopandas as gpd
    import rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.enums import Resampling
    if sha(gpkg)!=GPKG_SHA:raise ValueError('Geometry artifact digest mismatch')
    g=gpd.read_file(gpkg,layer='islands')
    if len(g)!=8256 or not g.island_id.is_unique or g.crs.to_epsg()!=4326:raise ValueError('exact geometry artifact identity mismatch')
    z=pd.read_csv(geo,usecols=['island_id','area_km2'])
    if z.island_id.duplicated().any():raise ValueError('duplicate geography')
    g=g.merge(z.rename(columns={'area_km2':'locked_area'}),on='island_id',how='inner',validate='one_to_one')
    g['area_relative_error']=abs(g.area_km2/g.locked_area-1)
    if g.area_relative_error.gt(.01).any():raise ValueError('geometry area mismatch with original IDs')
    rows=[]
    with contextlib.ExitStack() as stack:
        dem=stack.enter_context(rasterio.open(stage/'elevation.tif'))
        if dem.crs.to_epsg()!=4326 or abs(dem.res[0]-NATIVE_RES)>1e-6:raise ValueError('invalid WorldClim grid')
        bios=[]
        for b in BIO:
            p=stage/f'CHELSA_bio{b}_1981-2010_V.2.1.tif'
            if not p.exists():continue
            ds=stack.enter_context(rasterio.open(p))
            # No interpolation across coastal ocean: nearest cell, nodata preserved.
            if ds.nodata is None:raise ValueError('climate nodata missing')
            vrt=stack.enter_context(WarpedVRT(ds,crs=dem.crs,transform=dem.transform,width=dem.width,height=dem.height,resampling=Resampling.nearest,nodata=ds.nodata))
            bios.append((vrt,ds.scales[0],ds.offsets[0]))
        for idx,r in enumerate(g.itertuples(index=False)):
            result=metrics(r.geometry,dem,bios)
            result.update(island_id=r.island_id,area_km2=r.locked_area,area_relative_error=r.area_relative_error)
            rows.append(result)
            if (idx+1)%500==0:print('raster polygons',idx+1,'/',len(g),flush=True)
    d=pd.DataFrame(rows)
    # Require rasterized area plausibly represents the actual polygon (not a tiny valid sliver).
    d['mask_area_fraction']=d.mask_area_km2/d.area_km2
    d['dem_polygon_fraction']=d.dem_area_km2/d.area_km2
    d['climate_polygon_fraction']=d.climate_area_km2/d.area_km2
    for c in ['elev_p10','elev_p90','elev_min','elev_max','frag250','frag500','frag250_4']+[f'bio{b}_{m}' for b in BIO for m in ('mean','var')]:
        if c not in d:d[c]=np.nan
    gd=d.dem_polygon_fraction.between(.6,1.5)&d.mask_area_fraction.between(.6,1.5)
    gc=d.climate_polygon_fraction.between(.6,1.5)&d.mask_area_fraction.between(.6,1.5)
    d.loc[~gd,['elev_p10','elev_p90','elev_min','elev_max','frag250','frag500','frag250_4']]=np.nan
    d.loc[~gc,[f'bio{b}_{m}' for b in BIO for m in ('mean','var')]]=np.nan
    out.mkdir(parents=True,exist_ok=True);d.to_csv(out/'island_raster_metrics.csv.gz',index=False)
    receipt={'geometry_pin':GPKG_SHA,'exact_joined_islands':len(d),'geo_rows':len(z),'dem_qualified':int(d.elev_p90.notna().sum()),'fragmentation_qualified':int(d.frag250.notna().sum()),'climate_qualified':int(d[[f'bio{b}_mean' for b in BIO]].notna().all(axis=1).sum()),'full_joint_qualified':int(d[['elev_p90','frag250']+[f'bio{b}_mean' for b in BIO]].notna().all(axis=1).sum()),'native_resolution_islands':int(d.max_native_stride.eq(1).sum()),'coverage_gates':'>=8 valid pixels, >=80% rasterized area valid, valid/true area 0.6-1.5, no coastal imputation; adaptive stride only if polygon window >1.6M pixels'}
    (out/'geography_receipt.json').write_text(json.dumps(receipt,indent=2))
    print('GEOGRAPHY_COMPLETE',receipt,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true');p.add_argument('--acquire',action='store_true');p.add_argument('--stage',type=pathlib.Path);p.add_argument('--gpkg');p.add_argument('--geo');p.add_argument('--output',type=pathlib.Path);a=p.parse_args()
    if a.selftest:selftest()
    elif a.acquire:acquire(a.stage)
    else:derive(a.gpkg,a.geo,a.stage,a.output)
