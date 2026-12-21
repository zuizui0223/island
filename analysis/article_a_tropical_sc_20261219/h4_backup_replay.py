"""Refit private-data FWL aggregate crossproducts, pool 500 reach draws, report spatial/source contrasts."""
import pandas as pd,numpy as np
from scipy.stats import t
from pathlib import Path
import os
models=pd.concat([pd.read_csv('h4_backup_models.csv'),pd.read_csv('h4_backup_diversity_models.csv')],ignore_index=True)
rows=[]
for m in models.itertuples():
 z=np.load('h4_backup_fit_'+m.tag+'.npz')
 A,B,V,C,p=[z[k] for k in ['A','B','V','contrast','permp']];df=int(z['df'])
 assert A.shape==(500,4,4) and B.shape[:2]==(500,4) and df==m.blocks-1
 assert np.linalg.eigvalsh(A).min()>0 and np.isfinite(B).all() and np.isfinite(V).all()
 b=np.linalg.solve(A,B)
 for j,label in enumerate(z['labels']):
  effect=b[:,:,j]@C.T
  variance=np.einsum('ki,nij,kj->nk',C,V[:,j],C)
  assert variance.min()>-1e-6
  mean=effect.mean(0);se=np.sqrt(np.maximum(variance.mean(0),0)+1.002*effect.var(0,ddof=1))
  for k,term in enumerate(z['terms']):
   rows.append([m.tag,label,term,mean[k],mean[k]-t.ppf(.975,df)*se[k],mean[k]+t.ppf(.975,df)*se[k],2*t.sf(abs(mean[k]/se[k]),df),p[j,k]])
d=pd.DataFrame(rows,columns='tag endpoint term estimate lo hi spatial_p plant_p'.split())
# The three floral regional interaction tests are one primary family, separately for each p-value type.
for pcol in ['spatial_p','plant_p']:
 d[pcol+'_holm']=np.nan
 ix=d.index[(d.tag=='primary')&d.endpoint.isin(['shallow','radial','plain'])&(d.term=='backup_reach_T_minus_N')]
 p=d.loc[ix,pcol].to_numpy();o=np.argsort(p);adjusted=np.empty(len(p));adjusted[o]=np.minimum(1,np.maximum.accumulate(p[o]*np.arange(len(p),0,-1)));d.loc[ix,pcol+'_holm']=adjusted
d.to_csv('h4_backup_results.csv',index=False)
print(models.to_string(index=False))
print(d[(d.tag=='primary')&d.term.isin(['backup_reach_T_minus_N','backup_richness_T_minus_N','regional_diff_backup_reach_minus_richness'])].to_string(index=False))
assert set(models.tag)>={'primary','moth','near','diversity'}
if 'GITHUB_STEP_SUMMARY' in os.environ:
 with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:
  f.write('## H4 macro alternative-guild source modification\n\n')
  f.write('Refitted from 500 anonymized FWL crossproducts; raw protected flora, occurrence and location preprocessing is local.\n\n')
  f.write(' ```\n'+models.to_string(index=False)+'\n```\n')
