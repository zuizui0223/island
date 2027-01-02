"""Replay V9 per-island joins and visual aggregates; private raw inputs never exported."""
import os, pathlib, sys, json, hashlib, collections
import numpy as np,pandas as pd, yaml
from scipy.stats import t,norm
from scipy.special import expit
from island_v2.chapter1_all_data_probability import _prepare,_fit_single_beta_binomial,_standardize
from island_v2.chapter1_h1_traitwise import holm_fixed
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
from island_v2.chapter1_v14_h2_decomposition import _clustered_ols
ROOT=pathlib.Path(sys.argv[1]).resolve(); B=ROOT/'run42'; OUT=B/'paper/results'; PRIV=B/'private'
O=ROOT/'run38/replay/owner'; os.chdir(O)
R=B/'restore/run19'; A={s:pd.DataFrame(json.load(open(R/'work'/f))) for s,f in [('All','owner_all_candidate.json'),('Direct + source','owner_direct_plus_source.json')]}
fl=pd.read_csv('data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'})
ids=set(open('config/db2_frozen_h1_islands.txt').read().splitlines());fl=fl[fl.island_id.isin(ids)].copy();assert (len(fl),fl.island_id.nunique())==(1037175,4379)
g=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str,'spatial_block':str})
c1=yaml.safe_load(open('config/chapter1_h1_final_traitwise_t_20261004.yml'));c2=yaml.safe_load(open('config/chapter1_v14_h2_decomposition.yml'));sy=yaml.safe_load(open('config/chapter1_pr138_pollination_syndromes.yml'))
regions=c1['contexts']; DIST='log_distance_to_continent_km'; COV=['log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']; S='spatial_block'
def dump(f,o): (OUT/f).write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item())+'\n')
def binary(a,trait,pos,neg,single=False):
 x=a[a.trait_name.eq(trait)];r={}
 for n,v in zip(x.accepted_species,x.canonical_signature):
  st=set(str(v).split('|'))
  if st and (st<=pos or st<=neg) and (not single or len(st)==1):r[n]=int(st<=pos)
 return r
def counts(vals):
 d=fl[fl.accepted_species.isin(vals)].copy();d['state']=d.accepted_species.map(vals)
 return d.groupby('island_id',as_index=False).agg(successes=('state','sum'),trials=('state','size'))
def bins(x,y,w=None,minn=10,n=8):
 d=pd.DataFrame({'x':x,'y':y,'w':np.ones(len(x)) if w is None else w}).dropna()
 q=pd.qcut(d.x,n,duplicates='drop');r=[]
 for _,s in d.groupby(q,observed=True):
  if len(s)<minn:continue
  r.append({'x':float(np.average(s.x,weights=s.w)),'y':float(np.average(s.y,weights=s.w)),'n':len(s)})
 return r
def ols(d,response,cols,cluster=S,rawfirst=True):
 x=d[cols].to_numpy(float);mx=x.mean(0);sd=x.std(0);assert (sd>0).all()
 x=(x-mx)/sd
 if rawfirst:x[:,0]*=sd[0]
 X=np.c_[np.ones(len(x)),x];y=d[response].to_numpy(float);beta=np.linalg.lstsq(X,y,rcond=None)[0];H=np.linalg.pinv(X.T@X);e=y-X@beta;G=d[cluster].nunique();u=np.array([X[d[cluster].to_numpy()==k].T@e[d[cluster].to_numpy()==k] for k in d[cluster].unique()]);V=H@u.T@u@H*G/(G-1)*(len(x)-1)/(len(x)-X.shape[1]);se=np.sqrt(V[1,1]);q=t.ppf(.975,G-1)
 return dict(n=len(x),blocks=G,beta=float(beta[1]),se=float(se),p=float(2*t.sf(abs(beta[1]/se),G-1)),ci=[float(beta[1]-q*se),float(beta[1]+q*se)],mean=float(beta[0]),xmean=float(mx[0]))
def curve(x,y,beta,xsd=1,w=None):
 x=np.asarray(x);y=np.asarray(y);xm=np.average(x,weights=w);ym=np.average(y,weights=w);xx=np.linspace(np.quantile(x,.05),np.quantile(x,.95),80)
 return {'bins':bins(x,y,w),'line_x':xx.tolist(),'line_y':(ym+beta*(xx-xm)/xsd).tolist()}
h1=pd.DataFrame(json.load(open(B/'refit/h1.json')));h2=json.load(open(B/'refit/h2.json'));h3=json.load(open(B/'refit/h3.json'));h4=json.load(open(B/'refit/h4.json'))
panel={'h1':[],'h2':[],'pair':[],'h3':[],'h4':[]};pairout=[]; geocounts=[]
for reg in regions:
 d=g[g.island_id.isin(ids)&g.analysis_regime.eq(reg)];geocounts.append(dict(region=reg,n=len(d),median_distance=float(d.distance_to_continent_km.median()),median_area=float(d.area_km2.median())))
# Map of public geography only, aggregate 10-degree bins; no trait data or exact coordinates.
gg=g[g.island_id.isin(ids)].copy();gg['lon']=(gg.island_longitude//10)*10+5;gg['lat']=(gg.island_latitude//10)*10+5;panel['map']=gg.groupby(['lat','lon']).size().rename('n').reset_index().to_dict('records')
panel['regional_sample']=geocounts
for scope,a in A.items():
 tag='v9_partial_all' if scope=='All' else 'v9_partial_direct'
 for outcome,spec in c1['broad_outcomes'].items():
  cnt=counts(binary(a,spec['trait_name'],set(spec['positive_states']),set(spec['negative_states'])))
  cnt['outcome']=outcome;cnt['stratum']='all_observed';z=_prepare(cnt,g,c1)
  z.to_csv(PRIV/f'{tag}_{outcome}_island.csv.gz',index=False)
  if scope=='All' and outcome in ('self_compatibility','selfing_mating_system','autonomous_selfing'):
   for reg in regions:
    d=z[z.analysis_regime.eq(reg)].sort_values('island_id');pred=[*c1['baseline_covariates'],c1['geography_column']];X=np.column_stack([np.ones(len(d)),*[_standardize(d[k]) for k in pred]])
    f=_fit_single_beta_binomial(d.successes.to_numpy(float),d.trials.to_numpy(float),X,['intercept',*pred],max_iter=5000)
    assert f['success'];xx=np.linspace(np.quantile(d[DIST],.05),np.quantile(d[DIST],.95),80);xz=(xx-d[DIST].mean())/d[DIST].std(ddof=1)
    # Match original standardization directly by fitting mapping from actual raw to standardized predictor
    xz=np.interp(xx,np.sort(d[DIST]),np.sort(X[:,-1]));yy=expit(f['theta'][0]+f['theta'][len(pred)]*xz)
    panel['h1'].append(dict(region=reg,outcome=outcome,bins=bins(d[DIST],d.successes/d.trials),line_x=xx.tolist(),line_y=yy.tolist()))
 ss={k:build_species_score(a,sy['syndromes'][v],minimum_informative_traits=2,require_all=False) for k,v in [('reproductive','selfing_core'),('accessibility','generalized_accessible')]}
 sr=aggregate_island_score(fl,ss['reproductive'],score_name='reproductive');ar=aggregate_island_score(fl,ss['accessibility'],score_name='accessibility')
 j=sr.merge(ar,on='island_id').merge(g,on='island_id',validate='one_to_one');j.to_csv(PRIV/f'{tag}_scores_island.csv.gz',index=False)
 for reg in regions:
  w=j[j.analysis_regime.eq(reg)].dropna(subset=['accessibility','reproductive',DIST,*COV,S]).copy();w=w[w[S].astype(str).ne('')]
  r=next(r for r in h2 if r['scope']==tag and r['context']==reg and r['conditional'])
  beta=r['coefficients']['z_'+DIST]['estimate']
  # Adjust observations to mean covariates before binning; avoid mixing raw and conditional predictions.
  resid=w.accessibility.copy()
  for k in COV+['reproductive']:
   co=r['coefficients'].get('z_'+k)
   if co:resid-=co['estimate']*((w[k]-w[k].mean())/w[k].std(ddof=0))
  panel['h2'].append(dict(scope=scope,region=reg,n=len(w),beta=beta,se=r['coefficients']['z_'+DIST]['se'],p=r['coefficients']['z_'+DIST]['p'],**curve(w[DIST],resid,beta,w[DIST].std(ddof=0))))
 # original direct paired method (single-state, genus-like binomial taxon names)
 rad=binary(a,'floral_symmetry',{'actinomorphic'},{'zygomorphic'},True);dep=binary(a,'tube_depth_class',{'absent_or_open','shallow'},{'deep'},True)
 valid={n for n in rad.keys()&dep.keys() if len(n.split())>=2};q=fl[fl.accepted_species.isin(valid)].copy();q['rad']=q.accepted_species.map(rad);q['open']=q.accepted_species.map(dep)
 q['rd']=q.rad*(1-q.open);q['rs']=q.rad*q.open
 ag=q.groupby('island_id').agg(carrier_n=('rad','size'),shallow_n=('open','sum'),raddeep=('rd','sum'),radshallow=('rs','sum')).reset_index();ag['deep_n']=ag.carrier_n-ag.shallow_n;ag['coverage']=ag.carrier_n/ag.island_id.map(fl.groupby('island_id').size());ag['log_carriers']=np.log(ag.carrier_n);ag['pdeep']=ag.raddeep/ag.deep_n;ag['pshallow']=ag.radshallow/ag.shallow_n;ag['difference']=ag.pdeep-ag.pshallow;ag['marginal']=(ag.raddeep+ag.radshallow-ag.shallow_n)/ag.carrier_n
 ag=ag.merge(g,on='island_id');cols=[DIST,*COV,'log_carriers','coverage'];ag=ag.dropna(subset=cols+[S]).query('deep_n>=5 and shallow_n>=5').copy();ag.to_csv(PRIV/f'{tag}_paired_island.csv.gz',index=False)
 for reg in regions:
  d=ag[ag.analysis_regime.eq(reg)].copy()
  if len(d)<50 or d[S].nunique()<10:pairout.append(dict(scope=scope,region=reg,n=len(d),blocks=d[S].nunique(),status='insufficient'));continue
  z=dict(scope=scope,region=reg,status='fit',species=int(q[q.island_id.isin(d.island_id)].accepted_species.nunique()))
  for endpoint in ['pdeep','pshallow','difference','marginal']:z[endpoint]=ols(d,endpoint,cols)
  if reg=='tropical':
   # same-island comparison for whole-flora minimum-two, SC and autonomy; no claim of within-carrier mechanism
   for label,score in [('min2',sr[['island_id','reproductive']].rename(columns={'reproductive':'adjust'})),('SC',counts(binary(a,'self_incompatibility',{'SC'},{'SI'})).assign(adjust=lambda x:x.successes/x.trials).query('trials>=10')[['island_id','adjust']]),('autonomy',counts(binary(a,'autonomous_selfing_capacity',{'autonomous','delayed'},{'absent'})).assign(adjust=lambda x:x.successes/x.trials).query('trials>=10')[['island_id','adjust']])]:
    if label=='min2' and 'reproductive_n_species' in sr:score=sr[sr.reproductive_n_species.ge(10)][['island_id','reproductive']].rename(columns={'reproductive':'adjust'})
    w=d.merge(score,on='island_id').dropna(subset=['adjust'])
    if len(w)>=50 and w[S].nunique()>=10:z[label]={'before':ols(w,'difference',cols),'after':ols(w,'difference',cols+['adjust'])}
   if scope=='Direct + source':
    for endpoint in ['pdeep','pshallow']:
     panel['pair'].append(dict(endpoint=endpoint,**curve(d[DIST],d[endpoint],z[endpoint]['beta'])))
  pairout.append(z)
 # H4 actual island rows/curves
 match=pd.read_csv(ROOT/'run38/bee/match',dtype={'island_id':str}).merge(g,on='island_id');match=match[match.island_id.isin(ids)]
 for name,trait,pos,neg in [('depth','tube_depth_class',{'absent_or_open','shallow'},{'deep'}),('sc','self_incompatibility',{'SC'},{'SI'})]:
  co=counts(binary(a,trait,pos,neg));co[name]=co.successes/co.trials;co=co.rename(columns={'trials':name+'_n'});match=match.merge(co[['island_id',name,name+'_n']],on='island_id',how='left')
 match['bee']=np.log10(match.FinalRichNat+1);match['effort']=np.log10(match.coverage_adj+.01)
 for reg in ['northern_midlatitude','tropical']:
  d=match[match.analysis_regime.eq(reg)&match.depth_n.ge(10)&match.sc_n.ge(10)].dropna(subset=[DIST,*COV,'bee','effort','sc','depth',S]);rr=next(r for r in h4 if r['scope']==tag and r['region']==reg and r['sc'])
  panel['h4'].append(dict(scope=scope,region=reg,n=len(d),beta=rr['bee_given_distance']['beta'],ci=[rr['bee_given_distance']['ci_low'],rr['bee_given_distance']['ci_high']],p=rr['bee_given_distance']['p'],**curve(d.bee,d.depth,rr['bee_given_distance']['beta'])))
 match.to_csv(PRIV/f'{tag}_bee_island.csv.gz',index=False)
# H3 independent experiments re-create exact data using the original refit segment and then weighted marginal predictions
from island_v2 import chapter1_h5_glopl_global_distance as gd
from island_v2.chapter1_v14_h4_family_bridge import aggregate_family_cells
from island_v2.chapter1_v14_h4_exact_h2_score_bridge import _name_key
p=B/'input/GloPL.csv';cfg=gd.load_config(pathlib.Path('config/chapter1_h5_glopl_global_distance_v1.yml'));meta=gd.read_preflight_metadata(p,cfg);meta.insert(0,'row_id',np.arange(len(meta),dtype=int))
meta['latitude']=pd.to_numeric(meta.Latitude,errors='coerce');meta['longitude']=pd.to_numeric(meta.Longitude,errors='coerce');meta['valid_coordinate']=meta.latitude.between(-90,90)&meta.longitude.between(-180,180);meta['site_key']=gd._site_key(meta.latitude,meta.longitude);meta['study_key']=gd.build_study_key(meta);meta['analysis_regime']=gd.assign_context(meta.latitude,cfg)
site=pd.read_csv('results/geography_20260924/glopl_corrected_site_distances.csv',dtype={'site_key':str});meta['log1p_distance_to_major_continent_km']=np.log1p(meta.site_key.map(site.set_index('site_key').spherical_distance_km))
rows=gd.prepare_analysis_rows(gd.read_effect_columns(p,cfg),meta,cfg)
cells,mean,sd=gd._standardize_distance(gd.aggregate_measurement_cells(rows,cfg));print('h3 cells',list(cells.columns),flush=True)
def effectcol(d):
 return next(x for x in ['effect_size','PL_Effect_Size','effect','y'] if x in d)
def wcol(d):
 return next((x for x in ['weight','analysis_weight','publication_weight','cell_weight'] if x in d),None)
def getw(d):return d[wcol(d)] if wcol(d) else 1/d.groupby('study_key').study_key.transform('size')
panel['h3'].append(dict(endpoint='distance',**curve(cells.z_log1p_distance_to_major_continent_km,cells[effectcol(cells)],h3['h3a']['distance_slope'],w=getw(cells))))
names=pd.read_csv(p,usecols=['Species_accepted_names'],dtype=str,encoding='latin-1').fillna('');rows['species_key']=rows.row_id.map(names.Species_accepted_names).map(_name_key);rows['z_distance']=(rows.log1p_distance_to_major_continent_km-mean)/sd;rows=rows[rows.species_key.ne('')]
for k,v in [('reproductive','selfing_core'),('accessibility','generalized_accessible')]:
 sc=build_species_score(A['Direct + source'],sy['syndromes'][v],minimum_informative_traits=2,require_all=False).dropna(subset=['score']).copy()
 sc['species_key']=sc.accepted_species.map(_name_key);sc['score']=(sc.score+1)/2;conf=sc.groupby('species_key').score.nunique();sc=sc[~sc.species_key.isin(conf[conf.gt(1)].index)].drop_duplicates('species_key')
 d=aggregate_family_cells(rows,sc,score_name='score',publication_total_weight=1.);r=next(r for r in h3['h3b'] if r['scope']=='v9_partial_direct' and r['family']==k and r['analysis']=='primary');assert len(d)==r['n_cells'];panel['h3'].append(dict(endpoint=k,**curve(d.score,d[effectcol(d)],r['estimate'],w=getw(d))))
for scope in A:
 ss=[r for r in pairout if r['scope']==scope]
 pv=[r[e]['p'] if r['status']=='fit' else 1. for r in ss for e in ['difference','marginal']]
 adj=holm_fixed(pv)
 for i,r in enumerate(ss):
  if r['status']=='fit':r['difference']['holm8']=float(adj[2*i])
dump('figure_aggregates.json',panel);dump('paired_v9.json',pairout)
print('PAIRED',[(r['scope'],r['region'],r.get('difference'),r.get('n')) for r in pairout],flush=True)
