"""Descriptive external field-visit context, not an island-level H4 retest.
Each observed plant taxon-site contributes one bee share; per-site Spearman and permutation,
all six sites and both morphological variables; no selection by effect.
"""
import pandas as pd,numpy as np,json,pathlib as P
from scipy.stats import spearmanr
p=P.Path('run26');f=p/'acq/files/ishii_DataSheet.xlsx';a=pd.read_excel(f,sheet_name='Sheet S3');b=pd.read_excel(f,sheet_name='Sheet S4')
z=a.merge(b,left_on=['species','site'],right_on=['species','Site'],validate='one_to_one');z['Total']=z.filter(regex='^P[0-9]').sum(axis=1);z=z[z.Total.gt(0)];z['bee_share']=(z.P01eusocial_bees+z.P02other_bees)/z.Total
z['bilateral']=z.Symmetry.map({'zygomorphic':1,'actinomorphic':0})
out=[];rng=np.random.default_rng(1701)
for site,d in z.groupby('site'):
 for trait in ['Tube_length','bilateral']:
  w=d[['bee_share',trait]].dropna();x=w[trait].rank().to_numpy();y=w.bee_share.rank().to_numpy();x=x-x.mean();y=y-y.mean();den=np.linalg.norm(x)*np.linalg.norm(y)
  if den==0:continue
  r=float(x@y/den);null=np.array([x@rng.permutation(y)/den for _ in range(9999)]);pval=(1+np.sum(abs(null)>=abs(r)))/(len(null)+1)
  out.append(dict(site=site,trait=trait,n=len(w),rho=r,p_permutation=float(pval),bee_visit_share_pooled=float((d.P01eusocial_bees+d.P02other_bees).sum()/d.Total.sum()),visits=int(d.Total.sum())))
q=1
for i,r in reversed(list(enumerate(sorted(out,key=lambda r:r['p_permutation'])))):
 q=min(q,r['p_permutation']*len(out)/(i+1));r['bh12']=q
(p/'receipt/ishii_observed_visit_context_group_sum.json').write_text(json.dumps({'matched_site_taxa':len(z),'visits':int(z.Total.sum()),'models':out,'note':'Descriptive, observed bee visitation share, not fitness, pollination efficiency or island bee richness. Shared morphology lineage with Keasar; no independent H4 confirmation.'},indent=2));print(json.dumps(out,indent=2))
