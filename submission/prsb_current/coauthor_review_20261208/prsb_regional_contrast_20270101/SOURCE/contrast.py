"""Regional raw-log-isolation contrasts from versioned DB2 refit cohorts and receipts."""
import sys, pathlib, json, pandas as pd, numpy as np, yaml
from scipy.stats import t
root=pathlib.Path(sys.argv[1]).resolve()
repo=root/'run15/repo'; sys.path.insert(0,str(repo/'src'))
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score, aggregate_island_score
from island_v2.chapter1_all_data_probability import _prepare
c1=yaml.safe_load((repo/'config/chapter1_h1_final_traitwise_t_20261004.yml').read_text())
c2=yaml.safe_load((repo/'config/chapter1_v14_h2_decomposition.yml').read_text())
sy=yaml.safe_load((repo/'config/chapter1_pr138_pollination_syndromes.yml').read_text())
g=pd.read_csv(repo/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
flora=pd.read_csv(repo/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'})
ids=set((repo/'config/db2_frozen_h1_islands.txt').read_text().splitlines()); assert len(ids)==4379
flora=flora[flora.island_id.isin(ids)]
geo=c2['geography_column']; cluster=c2['cluster_column']; regs=c2['contexts']
out=[]
for v,run in [(9,19),(11,21),(12,22)]:
 base=root/f'run{run}'
 for scope,file in [('all','owner_all_candidate.json'),('direct','owner_direct_plus_source.json')]:
  label=f'v{v}_'+('partial_' if v==9 else '')+scope
  a=pd.read_json(base/'work'/file)
  def binary():
   spec=c1['broad_outcomes']['shallow_open_tube']; r=a[a.trait_name.eq(spec['trait_name'])]
   pos=set(spec['positive_states']);neg=set(spec['negative_states'])
   vals={}
   for n,s in zip(r.accepted_species,r.canonical_signature):
    states={x.strip() for x in str(s).split('|') if x.strip()}
    if states and (states<=pos or states<=neg): vals[n]=int(states<=pos)
   d=flora[flora.accepted_species.isin(vals)].copy();d['state']=d.accepted_species.map(vals)
   return _prepare(d.groupby('island_id',as_index=False).agg(successes=('state','sum'),trials=('state','size')),g,c1)
  ss={k:build_species_score(a,sy['syndromes'][name],minimum_informative_traits=2,require_all=False) for k,name in [('reproductive','selfing_core'),('accessibility','generalized_accessible')]}
  d1=aggregate_island_score(flora,ss['reproductive'],score_name='reproductive')
  d2=aggregate_island_score(flora,ss['accessibility'],score_name='accessibility')
  joined=d1.merge(d2,on='island_id').merge(g,on='island_id',validate='one_to_one').dropna(subset=['accessibility','reproductive',geo,*c2['baseline_covariates'],cluster])
  joined=joined[joined[cluster].astype(str).ne('')]
  for endpoint,cohort in [('shallow_open_tube',binary()),('adjusted_accessibility',joined)]:
   receipt=json.loads((base/'refit_receipt'/('h1.json' if endpoint=='shallow_open_tube' else 'h2.json')).read_text())
   stats={}; groups={}
   for region in regs:
    part=cohort[cohort.analysis_regime.eq(region)]
    r=next(x for x in receipt if x['scope']==label and x['context']==region and (x.get('outcome')==endpoint if endpoint=='shallow_open_tube' else x['conditional']))
    assert part.island_id.nunique()==r['n_islands'], (label,endpoint,region,len(part),r['n_islands'])
    c=r if endpoint=='shallow_open_tube' else r['coefficients']['z_'+geo]
    sd=part[geo].std(ddof=0); G=part[cluster].nunique(); assert G==r['n_clusters']
    stats[region]={'n':len(part),'G':G,'beta':c['estimate']/sd,'se':c['se']/sd,'regional_beta':c['estimate'],'regional_p':c.get('p',c.get('p_two_sided')),'distance_sd':sd}
    groups[region]=set(part[cluster].astype(str))
   for north in ['northern_midlatitude','northern_high_latitude']:
    south='southern_extratropical'; assert not groups[north]&groups[south]
    x,y=stats[north],stats[south]; v1,v2=x['se']**2,y['se']**2
    se=np.sqrt(v1+v2); diff=x['beta']-y['beta']; df=(v1+v2)**2/(v1**2/(x['G']-1)+v2**2/(y['G']-1))
    out.append(dict(version=v,scope=scope,endpoint=endpoint,north=north,south=south,north_stats=x,south_stats=y,difference=diff,se=se,df=df,p=2*t.sf(abs(diff/se),df),ci_low=diff-t.ppf(.975,df)*se,ci_high=diff+t.ppf(.975,df)*se))
  print(v,scope,flush=True)
pathlib.Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
