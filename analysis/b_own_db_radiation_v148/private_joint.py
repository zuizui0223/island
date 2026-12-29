"""Author-controlled direct test: documented endemism and observed within-island niche.
Encrypted input contains only derived environmental centroids; status never uploaded.
No row-level output, no unknown-status recoding, no inference of speciation rates.
"""
import argparse,hashlib,io,json,pathlib,zipfile
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
from seal import decrypt
import compact_niches as n
b=n.b
STATUS_SHA='6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a'
def labels(status,eligible):
    s=pd.read_csv(status,usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
    s=s[s.species.isin(eligible)&s.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].copy()
    s['genus']=s.species.str.split().str[0]
    assert not s.duplicated(['island_id','species']).any()
    known=s[s.origin_status.eq('native')&s.endemic_status.isin(['endemic','nonendemic'])].copy()
    known['is_endemic']=known.endemic_status.eq('endemic').astype(int)
    keys=['island_id','genus']
    counts=known.groupby(keys).agg(known_n=('species','size'),endemic_n=('is_endemic','sum')).join(s.groupby(keys).size().rename('all_n')).reset_index()
    return s,known,counts
def build(cent,env,known,counts,traits,k):
    assert set(cent)==set(['island_id','species','n_cells','M','V']+env)
    z=cent[cent.n_cells.ge(k)].merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    z=z.merge(traits[['flower_color','flower_shape']],left_on='species',right_index=True,how='left')
    rows=[]
    for (i,g),x in z.groupby(['island_id','genus']):
        if len(x)<3:continue
        M,V=x.M.iloc[0],x.V.iloc[0]
        assert x.M.eq(M).all() and x.V.eq(V).all() and (x.n_cells<=M).all()
        def metric(y):
            if len(y)<3:return [np.nan]*3
            raw=b.sqdis(y[env]);null=n.expected_centroid_dispersion(V,y.n_cells,M)
            return raw,raw/(2*V),(raw-null)/(2*V)
        y=x.dropna(subset=['flower_color','flower_shape'])
        ar,rr,ex=metric(x);mr,mrel,mex=metric(y)
        rows.append(dict(island_id=i,genus=g,n_coord=len(x),n_match=len(y),endemic_coord=np.log1p(x.is_endemic.sum()),endemic_match=np.log1p(y.is_endemic.sum()) if len(y)>=3 else np.nan,observed_native=np.log(len(x)),niche_raw=ar,niche_relative=rr,niche_excess=ex,niche_raw_match=mr,niche_relative_match=mrel,niche_excess_match=mex,functional=(b.mismatch(y.flower_color)+b.mismatch(y.flower_shape))/2 if len(y)>=3 else np.nan,log_pool=np.log1p(M),mean_log_cells=float(np.log(x.n_cells).mean()),mean_log_cells_match=float(np.log(y.n_cells).mean()) if len(y)>=3 else np.nan))
    if not rows:return pd.DataFrame()
    d=pd.DataFrame(rows).merge(counts,on=['island_id','genus'],validate='one_to_one')
    assert (d.n_coord<=d.known_n).all()
    d['endemic_full']=np.log1p(d.endemic_n);d['status_coverage']=d.known_n/d.all_n
    d['coordinate_coverage']=d.n_coord/d.known_n;d['trait_coverage']=d.n_match/d.n_coord
    return d
def fit(tab,g):
    if tab.empty:return {'status':'no exact matched status and coordinates'}
    d=tab.merge(g,on='island_id',validate='many_to_one')
    base=['area','inner_gap','outer_gap','bombus','within_relief','within_fragment']
    controls=b.PC+['abs_lat','effort','status_coverage','coordinate_coverage','log_pool']
    out={}
    for scope,q in [('global',d),('remote_300km',d[d.distance_to_continent_km.ge(300)])]:
        for terrain in [False,True]:
            x=base+(['within_climate'] if terrain else [])
            if terrain and q.within_climate.notna().sum()<200:continue
            b.FOCAL=['within_relief','within_fragment']+(['within_climate'] if terrain else [])
            common=x+controls
            p={}
            for metric in ['raw','relative','excess']:
                p['exact_species_'+metric]=b.fit(q,['endemic_coord','niche_'+metric],common+['mean_log_cells'])
                p['trait_matched_'+metric]=b.fit(q,['endemic_match','niche_'+metric+'_match','functional'],common+['trait_coverage','mean_log_cells_match'])
            p['full_documented_count']=b.fit(q,['endemic_full','niche_excess'],common+['mean_log_cells'])
            p['known_native_count']=b.fit(q,['observed_native','niche_excess'],common+['mean_log_cells'])
            out[scope+('_with_climate' if terrain else '_terrain_only')]=p
    return out
def main(a):
    if hashlib.sha256(pathlib.Path(a.status).read_bytes()).hexdigest()!=STATUS_SHA:raise ValueError('wrong frozen private status ledger')
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    data=decrypt(pathlib.Path(a.sealed).read_bytes(),key)
    with zipfile.ZipFile(a.traits) as z:
        def read(name):
            p=next(p for p in z.namelist() if p.endswith(name));return pd.read_csv(z.open(p),compression='gzip',low_memory=False)
        el=read('acquisition_status_by_species.csv.gz');e=read('all_species_trait_evidence.csv.gz');ch=read('all_species_trait_value_channels.csv.gz')
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,known,counts=labels(a.status,eligible)
    T={mode:b.traits(e,ch,mode) for mode in ['strict','reported']}
    g=n.contexts(a.geo,a.raster,a.effort)
    out={'estimand':'Documented endemic species count, not in-situ speciation rate; observed environmental centroid disparity, not evolved fundamental niche; unknown status excluded; island/genus rather than inferred colonization events','eligible_rows':len(s),'known_native_status_rows':len(known),'endemic_rows':int(known.is_endemic.sum()),'panels':[]}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        receipt=json.loads(z.read('receipt.json'))
        for p in receipt['panels']:
            cent=pd.read_csv(z.open(p['member']),low_memory=False)
            for mode,k in [('strict',3),('reported',3),('strict',5)]:
                tab=build(cent,p['env'],known,counts,T[mode],k)
                support={} if tab.empty else {'island_genus_rows':len(tab),'islands':int(tab.island_id.nunique()),'genera':int(tab.genus.nunique()),'median_status_coverage':float(tab.status_coverage.median()),'median_coordinate_coverage':float(tab.coordinate_coverage.median()),'median_trait_coverage':float(tab.trait_coverage.median())}
                out['panels'].append({'environment':p['name'],'uncertainty_m':p['unc'],'min_cells':k,'trait_mode':mode,'support':support,'tests':fit(tab,g)})
                print('PRIVATE_JOINT_SUPPORT',p['name'],p['unc'],k,mode,support,flush=True)
                pathlib.Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else (_ for _ in ()).throw(TypeError(type(v).__name__))))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
