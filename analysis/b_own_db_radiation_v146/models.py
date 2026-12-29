"""B v146: response contrasts with observed within-island geography, no raw biological export."""
import argparse,json,pathlib,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v145'))
import run as b
BIO=(1,4,12,15)
PC=b.PC
ORIG=list(b.FOCAL)
NEW=['within_relief','within_fragment','within_climate']
EXTRA=['log_islands','geo_coverage']
MVAR=[f'bio{k}_mean' for k in BIO]
VVAR=[f'bio{k}_var' for k in BIO]
def prepare(p):
    r=pd.read_csv(p)
    if r.island_id.duplicated().any():raise ValueError('duplicate raster island IDs')
    r['relief']=np.log1p((r.elev_p90-r.elev_p10).clip(lower=0))
    r['fragment']=r.frag250
    good=r.dropna(subset=MVAR+VVAR)
    scale=good[MVAR].std(ddof=0).to_numpy()
    if len(good)>=100 and np.all(np.isfinite(scale)) and (scale>0).all():
        r['climate']=np.log1p((r[VVAR].to_numpy()/scale**2).sum(axis=1))
        r[PC]=(r[MVAR].to_numpy()-good[MVAR].mean().to_numpy())/scale
    else:r['climate']=np.nan;r[PC]=np.nan
    return r

def aggregate(q,r,coverage=.75,native_grid=False,equal=False,band='frag250',climate=True):
    cols=['island_id','relief','climate',band,'max_native_stride','n_dem_cells','n_climate_cells']
    z=q[['island_id','group','area_km2']].merge(r[cols],on='island_id',how='left',validate='one_to_one')
    need=['relief',band]+(['climate'] if climate else [])
    good=z[need].notna().all(axis=1)
    if native_grid:good=good&z.max_native_stride.eq(1)&z.n_dem_cells.ge(20)&(z.n_climate_cells.ge(20) if climate else True)
    z['qualified']=good
    rec=[]
    for group,s in z.groupby('group'):
        t=s[s.qualified]
        if len(s)<3 or len(t)<2:continue
        area_frac=t.area_km2.sum()/s.area_km2.sum();count_frac=len(t)/len(s)
        if min(area_frac,count_frac)<coverage:continue
        w=np.ones(len(t)) if equal else t.area_km2.to_numpy()
        a={'group':group,'geo_coverage':min(area_frac,count_frac),'geo_area_coverage':area_frac,'geo_count_coverage':count_frac,'log_islands':np.log(len(s)),'within_relief':float(np.average(t.relief,weights=w)),'within_fragment':float(np.average(t[band],weights=w))}
        if climate:a['within_climate']=float(np.average(t.climate,weights=w))
        rec.append(a)
    return pd.DataFrame(rec),{'qualified_geography_islands':int(good.sum()),'geometry_joined':int(z.relief.notna().sum()),'qualified_neighborhoods':len(rec),'coverage_gate':coverage,'native_20cell_grid':native_grid,'equal_island_weights':equal,'fragment_band':band,'climate_included':bool(climate)}

def compare(tab,ys,extra,control):
    xs=list(b.BASE)
    if 'rich_all' in ys:xs=[x for x in xs if x!='coverage']
    xs+=control
    joint=tab.dropna(subset=ys+xs+extra).copy()
    # Refit v145 predictors on the same rows before asking what the added geography does.
    b.FOCAL=ORIG
    baseline=b.fit(joint,ys,xs)
    b.FOCAL=ORIG+extra
    extended=b.fit(joint,ys,xs+extra)
    b.FOCAL=ORIG
    return {'same_support_baseline':baseline,'expanded':extended}

def highres_panel(raw,q,r,T,groups):
    # Membership stays fixed; only climate centroid estimation uses raster-qualified islands.
    v=q.drop(columns=PC).merge(r[['island_id']+PC],on='island_id',how='inner')
    v=v.dropna(subset=PC);v=v[v.group.isin(groups)]
    if v.empty:return pd.DataFrame(),{}
    return b.make_panels(raw,v,T)

def island_direct(raw,geo,r,T,include_climate=True):
    """Within-island congener count and functional disparity; no false local climatic niche."""
    cols=['island_id','relief','fragment','climate','max_native_stride','n_dem_cells','n_climate_cells']
    q=geo.merge(r[cols],on='island_id',how='left',validate='one_to_one')
    # Nearest other island centroid, using the whole frozen geo universe, not observed taxa.
    u=b.xyz(q.island_latitude,q.island_longitude)
    q['inner_gap']=np.log1p(b.km(cKDTree(u).query(u,k=2)[0][:,1]))
    q['outer_gap']=np.log1p(q.distance_to_continent_km)
    q['area']=np.log1p(q.area_km2);q['bombus']=q.environmental_compatibility_mean
    q['abs_lat']=q.island_latitude.abs()
    q['block']=(np.floor((q.island_latitude+90)/10).astype(int).astype(str)+'_'+np.floor((q.island_longitude+180)/10).astype(int).astype(str))
    q=q.rename(columns={'relief':'within_relief','fragment':'within_fragment','climate':'within_climate'})
    q['group']=q.island_id
    z=raw.merge(q[['island_id']],on='island_id',how='inner')
    z=z.merge(T[['flower_color','flower_shape']],left_on='species',right_index=True,how='left')
    eff=z.groupby('island_id').n_records.sum()
    keys=['island_id','genus']
    alln=z.groupby(keys).size().rename('n_all')
    v=z.dropna(subset=['flower_color','flower_shape'])
    ns=v.groupby(keys).size().rename('n_match')
    def mismatch(c):
        cnt=v.groupby(keys+[c]).size()
        numerator=(cnt*(cnt-1)).groupby(level=[0,1]).sum()
        return 1-numerator/(ns*(ns-1))
    tab=pd.concat([alln,ns,mismatch('flower_color').rename('color'),mismatch('flower_shape').rename('shape')],axis=1).reset_index()
    tab=tab[tab.n_match.ge(3)&tab.n_all.ge(3)]
    tab['rich_match']=np.log(tab.n_match);tab['functional']=(tab.color+tab['shape'])/2
    tab['coverage']=tab.n_match/tab.n_all
    tab['effort']=np.log1p(tab.island_id.map(eff))
    tab=tab.merge(q[['island_id','group','block','area','inner_gap','outer_gap','bombus','abs_lat']+PC+NEW],on='island_id',validate='many_to_one')
    xs=['area','inner_gap','outer_gap','bombus','abs_lat','effort','coverage']+PC
    new=[x for x in (NEW if include_climate else NEW[:2]) if tab[x].notna().any()]
    if len(new)<2:return {'status':'missing terrain inputs'}
    j=tab.dropna(subset=xs+new+['rich_match','functional'])
    b.FOCAL=['area','inner_gap','outer_gap','bombus']
    base=b.fit(j,['rich_match','functional'],xs)
    b.FOCAL+=new
    fit=b.fit(j,['rich_match','functional'],xs+new)
    b.FOCAL=ORIG
    return {'matched_islands':int(j.island_id.nunique()),'matched_rows':len(j),'same_support_baseline':base,'expanded':fit}

def main(a):
    geo=b.geography(pd.read_csv(a.geo,low_memory=False))
    raster=prepare(a.raster)
    el=pd.read_csv(a.eligibility,low_memory=False)
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    raw=b.load_roster(a.roster,pd.read_csv(a.taxa,low_memory=False),eligible)
    e=pd.read_csv(a.evidence,low_memory=False);c=pd.read_csv(a.channels,low_memory=False)
    T={m:b.traits(e,c,m) for m in ['strict','reported']}
    status=None
    native_note='NOT TESTED: status source unavailable; all outcomes are recorded congener accumulation, not speciation or endemism.'
    if a.native_status:
        ss=pd.read_csv(a.native_status,usecols=['island_id','accepted_species','origin_status']).rename(columns={'accepted_species':'species'})
        if ss.duplicated(['island_id','species']).any():raise ValueError('duplicate status keys')
        status=ss;native_note='Native confirmed rows only; never classify missing/introduced as native.'
    have_climate=bool(raster.climate.notna().sum()>=100)
    extra=NEW if have_climate else NEW[:2]
    out={'sources':'own roster and trait evidence v145; verified GSHHG polygon rasters','status_scope':native_note,'raster_climate_available':bool(have_climate),'own_observed_species':int(raw.species.nunique()),'own_observed_islands':int(raw.island_id.nunique()),'panels':[]}
    for threshold,mode,scope in [(250,'strict','all'),(500,'strict','all'),(250,'reported','all')]+([(250,'strict','native')] if status is not None else []):
        q=b.cluster_geo(geo,threshold)
        # Frozen v145 response cohort: all island occurrences available, not dropped at raster pixel gating.
        tab,supp=b.make_panels(raw,q,T[mode],status if scope=='native' else None)
        rec={'threshold_km':threshold,'mode':mode,'scope':scope,'v145_style_support':supp,'tests':[]}
        if tab.empty:out['panels'].append(rec);continue
        specs=[
           ('primary_area_weighted',.75,False,False,'frag250'),
           ('equal_island_weight',.75,False,True,'frag250'),
           ('native_grid_20cells',.75,True,False,'frag250'),
           ('band500',.75,False,False,'frag500'),
           ('four_connected',.75,False,False,'frag250_4'),
           ('coverage90',.90,False,False,'frag250')]
        # Avoid repeating all sensitivity fits on broad/500 analyses; primary fixed in every panel.
        if threshold!=250 or mode!='strict' or scope!='all':specs=specs[:1]
        if have_climate:specs.append(('terrain_only',.75,False,False,'frag250'))
        for lab,cov,native,equal,band in specs:
            climate=have_climate and lab!='terrain_only'
            extra=NEW if climate else NEW[:2]
            m,gs=aggregate(q,raster,cov,native,equal,band,climate)
            p={'label':lab,'geographic_support':gs}
            if not m.empty:
                d=tab.merge(m,on='group',validate='many_to_one')
                p['paired_raw']=compare(d,['rich_match','climate_raw_match','functional'],extra,EXTRA)
                p['paired_relative']=compare(d,['rich_match','climate_match','functional'],extra,EXTRA)
                p['all_observed']=compare(d,['rich_all','climate_all'],extra,EXTRA)
                p['all_observed_raw']=compare(d,['rich_all','climate_raw_all'],extra,EXTRA)
                if lab=='primary_area_weighted':
                    p['biotic_proxy']=compare(d,['rich_match','climate_raw_match','functional'],extra,EXTRA+['guild_entropy','guild_coverage'])
                    p['remote_geographic_subset']=compare(d[d.min_mainland_km.ge(300)],['rich_match','climate_raw_match','functional'],extra,EXTRA)
                    if have_climate and scope=='all':
                        high,hs=highres_panel(raw,q,raster,T[mode],m.group)
                        p['highres_climate_support']=hs
                        if not high.empty:
                            h=high.merge(m,on='group',validate='many_to_one')
                            p['highres_climate_response_raw']=compare(h,['rich_match','climate_raw_match','functional'],extra,EXTRA)
                            p['highres_climate_response_relative']=compare(h,['rich_match','climate_match','functional'],extra,EXTRA)
                            p['highres_all_observed_raw']=compare(h,['rich_all','climate_raw_all'],extra,EXTRA)
            else:p['status']='insufficient geographic coverage'
            rec['tests'].append(p)
            print('PANEL',threshold,mode,scope,lab,gs,flush=True)
        out['panels'].append(rec)
    out['island_level_response']={mode:island_direct(raw,geo,raster,T[mode]) for mode in T}
    if have_climate:out['island_level_terrain_only']={mode:island_direct(raw,geo,raster,T[mode],False) for mode in T}
    pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__))))
    print('MODELS_COMPLETE',[(p['threshold_km'],p['mode'],p['tests'][0]['geographic_support']) for p in out['panels'] if p['tests']],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for c in ('roster','taxa','geo','evidence','channels','eligibility','raster','output'):p.add_argument('--'+c,required=True)
    p.add_argument('--native-status')
    main(p.parse_args())
