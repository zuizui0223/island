"""B v149. Direct, common-species island/genus response contrasts.
Private input only; export anonymous coefficients and coverage. Raw and
availability-adjusted climatic disparity are different estimands.
"""
import argparse,hashlib,io,json,pathlib,sys,zipfile,itertools,functools
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import serialization
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v148'))
from seal import decrypt
import private_joint as prior
b=prior.b
GEOG=['area','inner_gap','outer_gap','bombus','within_relief','within_fragment','within_climate']
FIELDS=['flower_color','flower_shape','pollination_guild','mating_system','self_incompatibility']
# Fixed panels; no selection by observed coefficients.
AXES={'color':('flower_color',),'shape':('flower_shape',),'floral':('flower_color','flower_shape'),
      'pollination':('pollination_guild',),'floral_pollination':('flower_color','flower_shape','pollination_guild'),
      'mating':('mating_system',),'compatibility':('self_incompatibility',)}
# Colors are broad display categories: multi-color sets permit partial overlap.
# Unknown multicolor composition is excluded, not imputed.
CM={'white':'pale','cream':'pale','yellow':'yellow_orange','orange':'yellow_orange','yellow/orange':'yellow_orange',
    'red':'red_pink','pink':'red_pink','red/pink':'red_pink','blue':'blue_purple','purple':'blue_purple','violet':'blue_purple',
    'blue/purple':'blue_purple','green':'green_brown','brown':'green_brown','green/brown/inconspicuous':'green_brown'}
@functools.lru_cache(maxsize=None)
def norm(field,value):
    if not isinstance(value,str):return None
    value=value.strip()
    if not value or value.lower() in ('unknown','nan','likely_sc','likely_si','multicolored/variable'):return None
    if field=='flower_color':
        vals=[CM.get(v.strip().lower()) for v in value.split(',')]
        if any(v is None for v in vals):return None
        return tuple(sorted(set(vals)))
    if field=='flower_shape':
        return tuple(sorted(set(v.strip().lower() for v in value.split(',') if v.strip()))) or None
    return (value.strip().lower(),)
@functools.lru_cache(maxsize=100000)
def jd(a,c):
    aa=set(a);cc=set(c)
    return 1-len(aa&cc)/len(aa|cc)
def dist(v):
    # unordered species pairs, not category pairs.
    v=list(v)
    if len(v)<2:return np.nan
    return float(np.mean([jd(a,c) for a,c in itertools.combinations(v,2)]))
def normalized_traits(T):
    q=T.copy()
    for field in FIELDS:q[field]=q[field].map(lambda v:norm(field,v))
    return q
def load(a):
    if hashlib.sha256(pathlib.Path(a.status).read_bytes()).hexdigest()!=prior.STATUS_SHA:raise ValueError('canonical status mismatch')
    with zipfile.ZipFile(a.traits) as z:
        def read(s):
            n=next(n for n in z.namelist() if n.endswith('/'+s));return pd.read_csv(z.open(n),compression='gzip',low_memory=False)
        el=read('acquisition_status_by_species.csv.gz');e=read('all_species_trait_evidence.csv.gz');ch=read('all_species_trait_value_channels.csv.gz')
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    s,known,counts=prior.labels(a.status,eligible)
    T={m:normalized_traits(b.traits(e,ch,m)) for m in ('strict','reported')}
    geo=prior.n.contexts(a.geo,a.raster,a.effort)
    key=serialization.load_pem_private_key(pathlib.Path(a.key).read_bytes(),password=None)
    data=decrypt(pathlib.Path(a.sealed).read_bytes(),key)
    return s,known,counts,T,geo,data
def build(d,env,counts,fields,min_species):
    # Complete-case matching before computing ANY outcome.
    # Every response within a row is measured on precisely the same species.
    x=d.dropna(subset=list(fields)).copy()
    keys=['island_id','genus']
    keep=x.groupby(keys).species.transform('size').ge(min_species)
    x=x[keep]
    if x.empty:return pd.DataFrame(),{}
    x['inverse_n']=1/x.n_cells;x['log_n']=np.log(x.n_cells)
    gr=x.groupby(keys,sort=False)
    q=gr.agg(n_species=('species','size'),endemic_n_matched=('is_endemic','sum'),M=('M','first'),V=('V','first'),mean_log_cells=('log_n','mean'),mean_inv_cells=('inverse_n','mean'))
    q['raw']=2*gr[env].var(ddof=1).sum(axis=1,min_count=len(env))
    q['relative']=q.raw/(2*q.V)
    q['excess']=q.relative-(q.mean_inv_cells-1/q.M)
    q['endemic']=np.log1p(q.endemic_n_matched)
    q['endemic_fraction']=q.endemic_n_matched/q.n_species
    q['log_n_species']=np.log(q.n_species)
    q['log_pool']=np.log1p(q.M)
    if fields:
        vals=[gr[f].agg(dist).rename(f) for f in fields]
        q['functional']=pd.concat(vals,axis=1).mean(axis=1)
    xq=d.groupby(keys).size().rename('n_coord')
    q=q.join(xq).reset_index().merge(counts,on=keys,validate='one_to_one')
    assert q.n_species.le(q.n_coord).all() and q.n_coord.le(q.known_n).all() and q.endemic_n_matched.le(q.n_species).all()
    q['status_coverage']=q.known_n/q.all_n
    q['coordinate_coverage']=q.n_coord/q.known_n
    q['trait_coverage']=q.n_species/q.n_coord
    q['full_documented_endemic']=np.log1p(q.endemic_n)
    support={'island_species_rows':len(x),'distinct_species':int(x.species.nunique()),'documented_endemic_island_species_rows':int(x.is_endemic.sum()),'island_genus_rows':len(q),'islands':int(q.island_id.nunique()),'genera':int(q.genus.nunique()),'median_matched_species':float(q.n_species.median()),'median_status_coverage':float(q.status_coverage.median()),'median_coord_coverage':float(q.coordinate_coverage.median()),'median_trait_coverage':float(q.trait_coverage.median())}
    return q,support
def fit(q,geo,fields,conditional=False):
    if q.empty:return {}
    d=q.merge(geo,on='island_id',validate='many_to_one')
    out={}
    controls=b.PC+['abs_lat','effort','status_coverage','coordinate_coverage','log_pool','mean_log_cells']
    # A trait-coverage indicator is constant for the coordinate-only panel.
    if fields and d.trait_coverage.std()>1e-10:controls+=['trait_coverage']
    b.FOCAL=GEOG
    for scope,p in [('global',d),('remote_300km',d[d.distance_to_continent_km.ge(300)])]:
        res={}
        for metric in ['raw','excess']:
            ys=['endemic',metric]+(['functional'] if fields else [])
            res[metric]=b.fit(p,ys,GEOG+controls)
        if conditional:
            ys=['endemic_fraction','excess']+(['functional'] if fields else [])
            res['fraction_given_matched_richness']=b.fit(p,ys,GEOG+controls+['log_n_species'])
        out[scope]=res
    return out
def focal_only(test):
    # Keep ALL focal slopes and paired differences, not only significant ones.
    for v in test.values():
        for m in v.values():
            if 'models' in m:m['models']=[x for x in m['models'] if x['predictor'] in GEOG]
    return test
def holm_across_primary(out):
    # A single family of all paired response contrasts across planned trait panels
    # (primary 500 m, >=3 cells, >=3 congeners, reported; raw & excess, global).
    rows=[]
    for p in out['panels']:
        if not p['primary']:continue
        for name,m in p['tests'].get('global',{}).items():
            if name not in ('raw','excess'):continue
            rows.extend(x for x in m.get('models',[]) if x['type']=='paired_difference')
    # Include nonpositive-variance tests as p=1 in the family, not as significant.
    rows.sort(key=lambda x:x.get('p',1.0));prev=0
    for i,x in enumerate(rows):
        prev=max(prev,min(1,(len(rows)-i)*x.get('p',1.0)))
        x['p_holm_all_primary']=float(prev)
    out['primary_contrast_family_size']=len(rows)
def main(a):
    s,known,cnts,T,geo,data=load(a)
    out={'scope':'all 103 exact original GBIF archives; common documented native species within island and genus; documented endemic count, not speciation rates. Reproductive trait disparity is not directly observed realized biotic niche. Climate relative/excess uses observed available environmental cells, and is not absolute niche disparity. Unknown status and inferred traits excluded.',
         'source_run':52517767112,'eligible_status_rows':len(s),'known_native_status_rows':len(known),
         'documented_endemic_status_rows':int(known.is_endemic.sum()),'sealed_sha256':hashlib.sha256(pathlib.Path(a.sealed).read_bytes()).hexdigest(),
         'trait_axes':{k:list(v) for k,v in AXES.items()},'trait_species_coverage':{m:{f:int(t[f].notna().sum()) for f in FIELDS} for m,t in T.items()},'panels':[]}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        receipt=json.loads(z.read('receipt.json'))
        for p in receipt['panels']:
            if p['name']!='climate':continue
            cent=pd.read_csv(z.open(p['member']),low_memory=False)
            cent=cent.merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
            for mode,k,ns in [('reported',3,3),('reported',3,2),('strict',3,3),('reported',5,3)]:
                # Strict & five-cell sensitivity use the primary uncertainty.
                if p['unc']==1000 and (mode=='strict' or k==5):continue
                base=cent[cent.n_cells.ge(k)].merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
                for axis,fields in {'coordinate_only':(),**AXES,'pollination_nonmixed':('pollination_guild',)}.items():
                    if axis=='coordinate_only' and mode=='strict':continue
                    # This preplanned narrower pollination panel excludes ambiguous mixed guilds.
                    d=base if axis!='pollination_nonmixed' else base[base.pollination_guild.map(lambda x:x!=('mixed',))]
                    q,sp=build(d,p['env'],cnts,fields,ns)
                    # For nonmixed sensitivity, coordinate coverage uses original
                    # eligible coordinate-native sample, not the filtered guild subset.
                    if axis=='pollination_nonmixed' and not q.empty:
                        n_all=base.groupby(['island_id','genus']).size().rename('n_coord_original')
                        q=q.merge(n_all,on=['island_id','genus'],validate='one_to_one')
                        q['n_coord']=q.n_coord_original
                        q['coordinate_coverage']=q.n_coord/q.known_n
                        q['trait_coverage']=q.n_species/q.n_coord
                        sp['median_coord_coverage']=float(q.coordinate_coverage.median());sp['median_trait_coverage']=float(q.trait_coverage.median())
                    primary=bool(p['unc']==500 and mode=='reported' and k==3 and ns==3 and axis not in ('coordinate_only','pollination_nonmixed'))
                    cond=bool(p['unc']==500 and mode=='reported' and k==3 and ns==3)
                    tests=focal_only(fit(q,geo,fields,conditional=cond))
                    out['panels'].append({'uncertainty_m':p['unc'],'min_cells':k,'min_congeners':ns,'trait_mode':mode,'axis':axis,'primary':primary,'support':sp,'tests':tests})
                    print('JOINT',p['unc'],mode,k,ns,axis,'matched',sp.get('island_genus_rows',0),'fit',tests.get('global',{}).get('excess',{}).get('n',0),flush=True)
                holm_across_primary(out)
                pathlib.Path(a.output).write_text(json.dumps(out,allow_nan=False,separators=(',',':'),default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))))
    print('COMPLETE',len(out['panels']),out['primary_contrast_family_size'],flush=True)
def selftest():
    assert norm('flower_color','pink, red')==('red_pink',)
    assert norm('flower_color','multicolored/variable') is None
    assert np.isclose(jd(('pale','red_pink'),('pale',)),.5)
    # Same known coordinates, third species lacks trait and must be dropped from
    # endemic count and climate disparity as well as the functional response.
    d=pd.DataFrame({'island_id':['a']*3,'genus':['X']*3,'species':['X a','X b','X c'],'is_endemic':[1,0,1],'n_cells':[3,4,5],'M':[10]*3,'V':[2.]*3,'clim':[0.,2.,100.],'flower_color':[('pale',),('red_pink',),None]})
    cnt=pd.DataFrame({'island_id':['a'],'genus':['X'],'known_n':[3],'endemic_n':[2],'all_n':[4]})
    q,s=build(d,['clim'],cnt,('flower_color',),2)
    assert q.n_species.iloc[0]==2 and q.endemic_n_matched.iloc[0]==1 and np.isclose(q.raw.iloc[0],4) and q.functional.iloc[0]==1
    assert np.isclose(q.excess.iloc[0],1-(.5*(1/3+1/4)-1/10))
    assert build(d,['clim'],cnt,('flower_color',),3)[0].empty
    print('PASS same species support, Jaccard, centroid dispersion and sampling null')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','key','sealed','output']:p.add_argument('--'+k)
    a=p.parse_args()
    if a.selftest:selftest()
    else:main(a)
