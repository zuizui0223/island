from wp import tree,ancestry
import pandas as pd,numpy as np,yaml
from scipy.sparse import csr_matrix
from scipy.stats import t
from pathlib import Path
import sys
r=Path(sys.argv[1]);base=r/'work/traitwise/source'
cfg=yaml.safe_load((r/'config/chapter1_h1_final_traitwise_t_20261004.yml').read_text())

raw=pd.read_csv(base/'fixed/canonical/input/chapter1_status_flora.csv.gz')
ranges=pd.read_csv(base.parent/'wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz')
mapping=pd.read_csv(base.parent/'status/resolved/island_tdwg_l3_mapping.csv')
m=raw.merge(ranges[['accepted_species','native_l3_codes']].drop_duplicates('accepted_species'),how='left').merge(mapping[['island_id','tdwg_l3_code','tdwg_match_status']].drop_duplicates('island_id'),how='left')
ok=np.array([bool(c) and c in str(x).split('|') for c,x in zip(m.tdwg_l3_code.fillna(''),m.native_l3_codes)])
flora=m[(m.origin_status=='native')|((m.origin_status=='unresolved')&(m.tdwg_match_status=='accepted')&ok)][['island_id','accepted_species']]
assert len(flora)==513320
cols=[*cfg['baseline_covariates'],cfg['geography_column']]
cov=pd.read_csv(r/'results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id').dropna(subset=cols+['analysis_regime','spatial_block'])
tips,par=tree('WP')

out=[];B=9999
def code(v,s):
 u=set(str(v).split('|'))
 return 1 if u<=set(s['positive_states']) else 0 if u<=set(s['negative_states']) else np.nan
def regression(X,ids,y):
 H=np.linalg.pinv(X);b=H@y;G=ids.max()+1;n,p=X.shape
 u=np.bincount(ids,weights=H[-1]*(y-X@b));se=np.sqrt(u@u*G/(G-1)*(n-1)/(n-p))
 return b[-1],se,2*t.sf(abs(b[-1]/se),G-1) if se>0 else 1
m['source']=np.where(m.origin_status!='unresolved',m.origin_status,np.where((m.tdwg_match_status=='accepted')&ok,'compatible','unknown'))
m=m[['island_id','accepted_species','source']].drop_duplicates()
assert not m.duplicated(['island_id','accepted_species']).any()
m=m[m.island_id.isin(cov.index)]
out=[];cnt=[]
diagnostics=[]
def analyze(scope,tabs):
 C,A=tabs.values()
 d=m[m.accepted_species.isin(C.index)&m.accepted_species.str.lower().isin(tips)].copy()
 d['compat']=d.accepted_species.map(C)
 d['aut']=d.accepted_species.map(A)
 regions=['northern_midlatitude','tropical','southern_extratropical']
 common=cov.loc[cov.analysis_regime.isin(regions),cols[-1]].std(ddof=0)
 s=d[(d.compat==1)&(d.source!='introduced')&d.island_id.isin(cov.index[cov.analysis_regime.eq(regions[-1])])]
 x=s.groupby('island_id').aut.agg(['size','count','sum']).join(cov)
 x=x[x['count']>0]
 print(x[['size','count','area_km2','island_latitude','island_longitude']].describe())
 x.to_csv('private_'+scope+'.csv')
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
