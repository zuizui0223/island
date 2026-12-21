"""Fit species-by-region and island fixed-effect occurrence contrasts, 500 aligned reach draws."""
from pathlib import Path
import pandas as pd,numpy as np,yaml
from scipy.sparse import csr_matrix
from scipy.stats import t
from wp import tree,ancestry
from collections import defaultdict
fd=np.load('private_detect.npz');rr=np.load('private_redundancy.npz');ids=fd['ids']
src=rr['source']; e=rr['expected']; z=fd['prob'];assert src.shape==(500,276,100) and np.array_equal(rr['ids'],ids)
assert np.isfinite(e).all() and np.isfinite(z).all()
data=pd.read_csv('private_h4_species_panel.csv.gz')
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
panel=pd.read_csv('private_trio_known.csv',index_col=0)
cfg=yaml.safe_load(open('config/chapter1_h1_final_traitwise_t_20261004.yml'))
cv=cov.loc[ids,cfg['baseline_covariates']+[cfg['geography_column']]].join(panel[['records','rich','apishare','flyshare','diversity','coverage']])
cv[['records','rich']]=np.log1p(cv[['records','rich']])
cv["coverage"]=panel.loc[ids,"measured"].fillna(0)/panel.loc[ids,"rich"]
assert cv.notna().all().all()
cv=(cv-cv.mean())/cv.std()
tips,par=tree('WP')
def stratum(s):
 a=ancestry(tips[s.lower()],par)
 return str(max((k for k in a if a[k]<=20),key=a.get))
data['clade']=data.accepted_species.map({s:stratum(s) for s in data.accepted_species.unique()})
# Source opportunity filter fixed across all draws, not outcome-dependent.
data['sourceprob']=np.mean(src[:,data.island_idx,data.depth_idx]>0,axis=0)
def fac(x):return pd.factorize(np.asarray(x))[0]
def sums(v,k,n):return np.column_stack([np.bincount(k,weights=v[:,j],minlength=n) for j in range(v.shape[1])])
class Resid:
 def __init__(self,g,i):
  self.g=g;self.i=i;self.ng=g.max()+1;self.ni=i.max()+1
  self.cg=np.bincount(g);self.ci=np.bincount(i)
  M=csr_matrix((np.ones(len(g)),(g,i)),shape=(self.ng,self.ni))
  assert M.max()<=1
  G=np.diag(self.ci)-(M.T@M.multiply(1/self.cg[:,None])).toarray()
  self.inv=np.linalg.pinv(G,hermitian=True,rcond=1e-10)
 def __call__(self,x):
  if x.ndim==1:x=x[:,None]
  q=x-sums(x,self.g,self.ng)[self.g]/self.cg[self.g,None]
  b=self.inv@sums(q,self.i,self.ni)
  q=q-b[self.i]; q-=sums(q,self.g,self.ng)[self.g]/self.cg[self.g,None]
  return q
def fit(tag,local,strict,source_filter,scenario=0,min_depth=0):
 d=data[data.depth.ge(min_depth)].copy()
 if strict:d=d[d.status.ne('unknown')].copy()
 if source_filter:d=d[d.sourceprob>=.95].copy()
 d['g']=d.accepted_species if not local else d.accepted_species+'|'+d.block
 # Retain only strata with observed positive and negative records. Iterate island and stratum singletons.
 n0=len(d)
 for _ in range(20):
  n=len(d); good=d.groupby('g').record.transform('nunique').eq(2)
  d=d[good];d=d[d.groupby('island_id').record.transform('size')>=2]
  if n==len(d):break
 assert len(d)>0 and d.groupby('g').record.nunique().eq(2).all()
 i=fac(d.island_id);g=fac(d.g);cl=fac(d.clade);bl=fac(d.block);cb=fac(d.clade+'|'+d.block)
 j=d.island_idx.values;k=d.depth_idx.values;D=Resid(g,i)
 Y=d.record.values*100.;Y0=D(Y)[:,0]
 ld=np.log(d.depth.values);ld=(ld-ld.mean())/ld.std()
 C=np.column_stack([cv.values[j]*ld[:,None],cv.values[j]*(ld**2)[:,None],d.area_fraction.values])
 C0=D(C);U,S,V=np.linalg.svd(C0,full_matrices=False);Q=U[:,S>1e-7]
 def project(a):
  a=D(a);return a-Q@(Q.T@a)
 Y=Y0-Q@(Q.T@Y0)
 # Draw-shared between-cell scales, allowing standardized comparison; use all same cells.
 Lm=np.mean(np.log2(1+src[:,j,k])-np.log2(1+e[scenario][:,j,k]),axis=0)
 Zm=np.mean(z[scenario][:,j,k],axis=0)
 scale=np.array([Lm.std(),Zm.std()]);assert np.all(scale>0)
 effect=[];covs=[];raw=[];cor=[];sensitivity=[]
 for draw in range(500):
  a=np.log2(1+src[draw,j,k])
  X=project(np.column_stack([(a-np.log2(1+e[scenario,draw,j,k]))/scale[0],z[scenario,draw,j,k]/scale[1],a]))
  # Partial out the matched source reach capacity.
  if np.dot(X[:,2],X[:,2])>1e-9:
   X[:,:2]-=np.outer(X[:,2],X[:,2]@X[:,:2]/(X[:,2]@X[:,2]))
   yy=Y-X[:,2]*(X[:,2]@Y)/(X[:,2]@X[:,2])
  else:yy=Y
  X=X[:,:2];A=X.T@X; b=X.T@yy
  if np.linalg.matrix_rank(A)<2:raise ValueError('unidentified draw')
  inv=np.linalg.inv(A);beta=inv@b;er=yy-X@beta
  # Clustered scores: conservative sum of clade and spatial block CR1,
  # and standard inclusion-exclusion two-way covariance as an explicit sensitivity.
  s=X*er[:,None];meats=[]
  for c in [cl,bl,cb]:
   n=c.max()+1;ss=sums(s,c,n);meats.append(ss.T@ss*n/(n-1))
  V=inv@(meats[0]+meats[1])@inv; V2=inv@(meats[0]+meats[1]-meats[2])@inv
  raw.append([A[0,0],A[0,1],A[1,1],b[0],b[1],V[0,0],V[0,1],V[1,1],V2[0,0],V2[0,1],V2[1,1]])
  cor.append(A[0,1]/np.sqrt(A[0,0]*A[1,1]));effect.append(beta);covs.append(V);sensitivity.append(V2)
 # Numerical diagnostics on main model: exactly annihilate island and stratum effects.
 assert np.max(np.abs(np.bincount(g,weights=Y)))<1e-5
 assert np.max(np.abs(np.bincount(i,weights=Y)))<1e-5
 np.savez_compressed('h4_species_'+tag+'.npz',fit=np.array(raw))
 out=dict(tag=tag,candidates_before_variation=n0,cells=len(d),islands=int(d.island_id.nunique()),species=int(d.accepted_species.nunique()),strata=int(d.g.nunique()),clades=int(d.clade.nunique()),blocks=int(d.block.nunique()),recorded=int(d.record.sum()),median_depth=float(d.depth.median()),depth_min=float(d.depth.min()),depth_max=float(d.depth.max()),loss_sd=scale[0],zero_sd=scale[1],mean_partial_corr=float(np.mean(cor)),draws=len(effect),zero_prob_gt_half_cells=int((Zm>.5).sum()),zero_sd_resid=float(np.std(project(Zm))))
 df=min(out['clades'],out['blocks'])-1
 for a,b in [(np.array(effect),np.array(covs))]:
  mu=a.mean(0);V=b.mean(0)+(1+1/500)*np.cov(a.T)
  print(tag,out,flush=True)
  for v in [np.array([1.,0.]),np.array([0.,1.]),np.array([1.,-1.])]:
   se=np.sqrt(v@V@v);est=v@mu
   print('estimate',est,'CI',est+np.array([-1,1])*t.ppf(.975,df)*se,'p',2*t.sf(abs(est/se),df),flush=True)
 return out
out=pd.read_csv('h4_species_support.csv').to_dict('records') if Path('h4_species_support.csv').exists() else []
for args in [('local_main',True,False,True,0),('species_main',False,False,True,0),('local_compatible',True,True,True,0),('local_allsource',True,False,False,0),('local_deep10',True,False,True,0,10),('local_deep20',True,False,True,0,20),('local_det1',True,False,True,1),('local_det2',True,False,True,2)]:
 if args[0] in {x['tag'] for x in out} and Path('h4_species_'+args[0]+'.npz').exists():continue
 out.append(fit(*args))
 pd.DataFrame(out).to_csv('h4_species_support.csv',index=False)
