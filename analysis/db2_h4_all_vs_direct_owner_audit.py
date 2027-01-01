import json, numpy as np, pandas as pd
from scipy.stats import t
from pathlib import Path
g=pd.read_csv('run15/repo/results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
ids=set(Path('run15/repo/config/db2_frozen_h1_islands.txt').read_text().splitlines());g=g[g.island_id.isin(ids)]
f=pd.read_csv('run15/repo/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(ids)]
b=pd.read_csv('run26/refit_work/bee_match.csv',dtype={'island_id':str});b['bee']=np.log10(b.FinalRichNat+1);b['effort']=np.log10(b.coverage_adj+.01)
g=g.merge(b[['island_id','bee','effort']],on='island_id');g=g[g.analysis_regime.eq('northern_midlatitude')]
cov=['log_distance_to_continent_km','log_island_area_km2',*['climate_pc'+str(i) for i in range(1,5)],'effort']
def data(fn):
 a=json.load(open('run19/work/'+fn+'.json'));r={}
 for tr,pos,neg in [('tube_depth_class',{'absent_or_open','shallow'},{'deep'}),('self_incompatibility',{'SC'},{'SI'})]:
  r[tr]={j['accepted_species']:int(s<=pos) for j in a if j['trait_name']==tr and j['resolved_for_primary'] and (s:=set(j['canonical_signature'].split('|'))) and (s<=pos or s<=neg)}
 return r['tube_depth_class'],r['self_incompatibility']
def agg(v,name):
 z=f[f.species.isin(v)].copy();z['x']=z.species.map(v);return z.groupby('island_id').x.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
def fit(q,y,sc=None):
 cols=cov+([sc] if sc else [])+['bee'];q=q.dropna(subset=cols+[y,'spatial_block']);X=q[cols].to_numpy(float);X[:,:-1]=(X[:,:-1]-X[:,:-1].mean(0))/X[:,:-1].std(0);X=np.column_stack([np.ones(len(X)),X]);Y=q[y].to_numpy();B=np.linalg.inv(X.T@X);beta=B@X.T@Y;U=X*(Y-X@beta)[:,None];G=q.spatial_block.to_numpy();ng=len(set(G));u=np.array([U[G==j].sum(0) for j in np.unique(G)]);V=B@u.T@u@B*ng/(ng-1)*(len(q)-1)/(len(q)-len(beta));se=float(np.sqrt(max(0,V[-1,-1])));bt=float(beta[-1]);return dict(n=len(q),blocks=ng,beta=bt,se=se,p=float(2*t.sf(abs(bt/se),ng-1)) if se else None,ci=[bt-t.ppf(.975,ng-1)*se,bt+t.ppf(.975,ng-1)*se])
r={}
for ver,an,dn in [('DB1','owner_all_original','owner_direct_original'),('V9','owner_all_candidate','owner_direct_plus_source')]:
 A,SA=data(an);D,SD=data(dn);R={k:v for k,v in A.items() if k not in D}
 DA={k:A[k] for k in D if k in A}
 q=g.copy()
 for v,name in [(A,'all'),(D,'direct'),(R,'extra'),(DA,'direct_all_label'),(SA,'sc_all'),(SD,'sc_direct')]:q=q.merge(agg(v,name),on='island_id',how='left')
 out={'species':{'all':len(A),'direct':len(D),'extra_only':len(R),'direct_not_all':len(set(D)-set(A)),'shared_label_conflicts':sum(A[k]!=D[k] for k in DA),'all_shallow':sum(A.values()),'direct_shallow':sum(D.values()),'extra_shallow':sum(R.values())},'fits':{}}
 for name in ['all','direct']:
  z=q[q[name+'_n'].ge(10)]
  out['fits'][name+'_unadjusted']=fit(z,name)
  sc='sc_'+name;z=z[z[sc+'_n'].ge(10)];out['fits'][name+'_adjusted']=fit(z,name,sc)
 z=q[q.all_n.ge(10)&q.direct_n.ge(10)&q.sc_all_n.ge(10)&q.sc_direct_n.ge(10)].copy()
 z['addition_effect']=z['all']-z['direct'];z['extra_fraction']=z.extra_n.fillna(0)/z.all_n
 for name in ['all','direct','extra','addition_effect','extra_fraction','direct_all_label']:
  out['fits'][name+'_common_SCdirect']=fit(z,name,'sc_direct')
 out['common_medians']={c:float(z[c].median()) for c in ['all_n','direct_n','extra_n','all','direct','extra','extra_fraction']}
 out['common_aggregate_occurrences']={c:int(z[c].sum()) for c in ['all_n','direct_n','extra_n']}
 # weighted gap, on same common islands; only where extra exists.
 out['common_extra_min']=int(z.extra_n.min());r[ver]=out
Path('run30/all_vs_direct.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps(r,indent=2))
