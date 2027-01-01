import json, pathlib as P,pandas as pd,numpy as np
from scipy.stats import t
p=P.Path('run22');root=P.Path('run15/repo')
g=pd.read_csv(root/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});ids=set((root/'config/db2_frozen_h1_islands.txt').read_text().splitlines())
flora=pd.read_csv(root/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'});flora=flora[flora.island_id.isin(ids)]
match=pd.read_csv('v5/reference/bee_match.csv',dtype={'island_id':str}).merge(g,on='island_id',validate='one_to_one');match=match[match.island_id.isin(ids)]
COV=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
struct={r['species'] for r in json.load(open(p/'receipt/new_evidence_ledger.json')) if r.get('disposition')=='new_atomic' and r.get('derivation','').startswith('structurally')}
def binary(a,trait,pos,neg):
 vals={}
 for n,v in a[a.trait_name.eq(trait)][['accepted_species','canonical_signature']].itertuples(index=False):
  s=set(v.split('|'))
  if s and (s<=pos or s<=neg):vals[n]=int(s<=pos)
 return vals
def ag(a,exclude=False):
 z=match.copy()
 for name,trait,pos,neg in [('depth','tube_depth_class',{'absent_or_open','shallow'},{'deep'}),('sc','self_incompatibility',{'SC'},{'SI'})]:
  vals=binary(a,trait,pos,neg)
  if name=='depth' and exclude:vals={k:v for k,v in vals.items() if k not in struct}
  d=flora[flora.accepted_species.isin(vals)].copy();d['state']=d.accepted_species.map(vals)
  z=z.merge(d.groupby('island_id').state.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name}),on='island_id',how='left',validate='one_to_one')
 d=z[z.analysis_regime.eq('northern_midlatitude')&z.depth_n.ge(10)&z.sc_n.ge(10)].copy()
 d['bee']=np.log10(d.FinalRichNat+1);d['effort']=np.log10(d.coverage_adj+.01)
 return d.dropna(subset=COV+['effort','sc','bee','depth','spatial_block']).sort_values('island_id')
def fit(d):
 cols=COV+['effort','sc','bee'];Xd=d[cols].to_numpy();sd=Xd.std(0);Xs=(Xd-Xd.mean(0))/sd;Xs[:,-1]*=sd[-1]; X=np.column_stack([np.ones(len(d)),Xs]);y=d.depth.to_numpy();groups=d.spatial_block.to_numpy(str)
 H=np.linalg.pinv(X.T@X);b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b;u=np.array([X[groups==k].T@e[groups==k] for k in np.unique(groups)]);n,p=X.shape;G=len(u);V=H@u.T@u@H*G/(G-1)*(n-1)/(n-p);se=np.sqrt(V[-1,-1])
 return dict(n=n,blocks=G,beta=float(b[-1]),se=float(se),p=float(2*t.sf(abs(b[-1]/se),G-1)))
result={}
for s,f in [('all','owner_all_candidate.json'),('direct','owner_direct_plus_source.json')]:
 a=pd.DataFrame(json.load(open('run21/work/'+f)));b=pd.DataFrame(json.load(open('run22/work/'+f)))
 ds={'v11':ag(a),'v12':ag(b),'v12_without_new_structural_absence':ag(b,True)}
 common=set.intersection(*(set(d.island_id) for d in ds.values()))
 result[s]={k:fit(d[d.island_id.isin(common)]) for k,d in ds.items()}
 result[s]['common_islands']=len(common)
result['new_structurally_absent_taxa']=len(struct)
(p/'receipt/h4_source_diagnostic.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
