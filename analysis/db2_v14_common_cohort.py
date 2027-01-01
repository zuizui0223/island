"""V13 versus V14 H2: identical island support, same covariates and weights."""
import sys,pathlib,json,pandas as pd,numpy as np,yaml
from scipy.stats import t
p=pathlib.Path(sys.argv[1]).resolve();repo=p/'run15/repo';sys.path.insert(0,str(repo/'src'))
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
from island_v2.chapter1_v14_h2_decomposition import _clustered_ols
g=pd.read_csv(repo/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
flora=pd.read_csv(repo/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'})
ids=set((repo/'config/db2_frozen_h1_islands.txt').read_text().splitlines());assert len(ids)==4379;flora=flora[flora.island_id.isin(ids)]
sy=yaml.safe_load((repo/'config/chapter1_pr138_pollination_syndromes.yml').read_text())['syndromes'];cfg=yaml.safe_load((repo/'config/chapter1_v14_h2_decomposition.yml').read_text());geo=cfg['geography_column'];cluster=cfg['cluster_column'];out=[]
for scope,fn in [('all','owner_all_candidate.json'),('direct','owner_direct_plus_source.json')]:
 datasets={}
 for ver,folder in [('v13','run24'),('v14','run25')]:
  a=pd.DataFrame(json.load(open(p/folder/'work'/fn)))
  r=aggregate_island_score(flora,build_species_score(a,sy['selfing_core'],minimum_informative_traits=2,require_all=False),score_name='reproductive')
  q=aggregate_island_score(flora,build_species_score(a,sy['generalized_accessible'],minimum_informative_traits=2,require_all=False),score_name='accessibility')
  w=r.merge(q,on='island_id').merge(g,on='island_id',validate='one_to_one').dropna(subset=['accessibility','reproductive',geo,*cfg['baseline_covariates'],cluster]);w=w[w[cluster].astype(str).ne('')]
  datasets[ver]=w
 common=set(datasets['v13'].island_id)&set(datasets['v14'].island_id)
 for ver,w in datasets.items():
  for context in cfg['contexts']:
   d=w[w.island_id.isin(common)&w.analysis_regime.eq(context)];z=_clustered_ols(d,response='accessibility',predictors=[geo,*cfg['baseline_covariates'],'reproductive'],cluster_column=cluster);c=z['coefficients']['z_'+geo];df=z['n_clusters']-1
   out.append(dict(scope=scope,version=ver,region=context,n=z['n_islands'],beta=c['estimate'],se=c['se'],p_t=float(2*t.sf(abs(c['estimate']/c['se']),df))))
(p/'run25/receipt/common_cohort.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
