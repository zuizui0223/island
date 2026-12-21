"""Global source-matched H4: family-standardized reach-composition loss vs total richness loss."""
import numpy as np,pandas as pd,yaml
from pathlib import Path
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from wp import tree,ancestry
from scipy.stats import t
from itertools import combinations
r=Path('.');base=r/'work/traitwise/source'
cfg=yaml.safe_load((r/'config/chapter1_h1_final_traitwise_t_20261004.yml').read_text())
raw=pd.read_csv(base/'fixed/canonical/input/chapter1_status_flora.csv.gz')
raw=raw[raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
a=pd.read_csv(base/'snapshot/chapter1_trait_state_audit_direct.csv.gz');a=a[a.resolved_for_primary]
tips,par=tree('WP')
names0=['shallow','radial','plain','SC','autonomous']
defs=[('tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'}),('self_incompatibility',{'SC'},{'SI'}),('autonomous_selfing_capacity',{'autonomous','delayed'},{'absent'})]
def code(x,p,n):
 u=set(x.split('|'))
 return 1. if u<=p else 0. if u<=n else np.nan
d0={}
for label,(trait,p,n) in zip(names0,defs):
 s=a[a.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(lambda x:code(x,p,n)).dropna()
 s=s[s.index.str.lower().isin(tips)&s.index.isin(raw.accepted_species)].sort_index()
 d0[label]=s
clade_cache={}
def clade(sp,depth):
 k=(sp,depth)
 if k not in clade_cache:
  an=ancestry(tips[sp.lower()],par);clade_cache[k]=max((j for j in an if an[j]<=depth),key=an.get)
 return clade_cache[k]
p=pd.read_csv('private_macro_h4_panel.csv.gz');sources=pd.read_csv('private_backup_source_features.csv.gz');draws=np.load('private_macro_h4_draws.npz')['values']
assert len(p)==len(draws) and draws.shape[1:]==(500,3)
counts=pd.DataFrame({k:raw[raw.accepted_species.isin(s.index)].groupby('island_id').size() for k,s in d0.items()}).fillna(0)
regionmap={'northern_midlatitude':'N','tropical':'T','southern_extratropical':'S','northern_high_latitude':'H'}
p['reg']=p.region.map(regionmap);p['block']=p.id.map(cov.spatial_block)
p['cut']=p.family.map({'apidae':10,'fly':5,'moth':30})
p['all3']=p.id.map(counts[names0[:3]].min(axis=1)).fillna(0)
p['all5']=p.id.map(counts.min(axis=1)).fillna(0)
support=[];fits=[];files={}
for radius in [500,1000]:
 for cover in [.5,.8]:
  a0=p[(p.radius==radius)&(p.mm==p.cut)&(p.main_cov>=cover)&(p.isl_cov>=cover)]
  for (reg,f),g in a0.groupby(['reg','family']):
   support.append([radius,cover,reg,f,len(g),g.block.nunique(),int((g.all3>=3).sum()),g.loc[g.all3>=3,'block'].nunique(),int((g.all5>=3).sum()),g.loc[g.all5>=3,'block'].nunique(),g.main_cov.median(),g.isl_cov.median(),g.relative_loss.std()])

# primary N/T, plus 500km, high coverage and moth-only sensitivity; all endpoints use same island rows.
scenarios=[('primary',1000,.5,'all',3,20,'all','butter'),('strict_source',1000,.5,'all',3,20,'all','butter'),('near',500,.5,'all',3,20,'all','butter'),('strict',1000,.8,'all',3,20,'all','butter'),('moth',1000,.5,'moth',3,20,'all','butter'),('replicated',1000,.5,'all',3,20,'replicated','butter'),('clade_centered',1000,.5,'all',3,20,'all','clade_backup'),('any_backup',1000,.5,'all',3,20,'all','any')]
rng=np.random.default_rng(20261220)
summary=[]
for tag,radius,cover,family,which,dep,scope,feature in scenarios:
 labels=names0[:which]
 z=p[(p.radius==radius)&(p.mm==p.cut)&(p.main_cov>=cover)&(p.isl_cov>=cover)&p.reg.isin(['N','T'])&(p['all'+str(which)]>=3)].copy()
 f0=sources[(sources.radius==radius)&(sources.scope==scope)].set_index('id')
 z=z.join(f0[['pool_n','assessed_n','coverage',feature]],on='id').dropna(subset=[feature])
 z=z[z.assessed_n>= (10 if tag=='strict_source' else 5)]
 if family!='all':z=z[z.family==family]
 # retain families with both regions supported; minimum per-family 5 tropical islands, 3 blocks.
 g=z.groupby(['family','reg']).agg(n=('id','size'),b=('block','nunique'))
 eligible=[f for f in z.family.unique() if all((f,reg) in g.index and g.loc[(f,reg),'n']>=5 and g.loc[(f,reg),'b']>=3 for reg in ['N','T'])]
 z=z[z.family.isin(eligible)]
 controls=cfg['baseline_covariates']+[cfg['geography_column']]
 z=z.join(cov[controls],on='id').dropna(subset=controls+['block'])
 if len(z)==0:continue
 nt=z.groupby('reg').id.nunique().to_dict();nb=z.groupby('reg').block.nunique().to_dict()
 if min(nt.values())<15 or min(nb.values())<6:continue
 D=draws[z.index];z=z.reset_index(drop=True);I=z.id.nunique();G=z.block.nunique()
 # common island weights, not repeated unweighted family observations.
 w=1/z.groupby('id').id.transform('size').values;sw=np.sqrt(w)
 # independent standardization by family, fixed across draws and regions.
 def zfamily(x):
  x=x.copy()
  for f in z.family.unique():
   k=z.family.eq(f).values;mu=x[:,k].mean(0).mean();sd=x[:,k].mean(0).std()
   if sd<1e-5: return None
   x[:,k]=(x[:,k]-mu)/sd
  return x
 L=zfamily(D[:,:,0].T);R=zfamily(np.broadcast_to(z.richness_loss.to_numpy(),(500,len(z))).copy())
 if L is None or R is None:continue
 S=D[:,:,2].T
 iv=pd.Index(z.id.unique());idx=iv.get_indexer(z.id)
 # phylogenetic expected values from full global scored pool, not from observed island sample.
 yy=[];nulls=[]
 for lab in labels:
  v=d0[lab];group=pd.factorize(np.array([clade(sp,dep) for sp in v.index]))[0]
  mu=(np.bincount(group,weights=v)/np.bincount(group))[group];res=v.to_numpy()-mu
  h=raw[raw.accepted_species.isin(v.index)&raw.island_id.isin(iv)]
  ii=iv.get_indexer(h.island_id);jj=v.index.get_indexer(h.accepted_species)
  M=csr_matrix((100/np.bincount(ii,minlength=len(iv))[ii],(ii,jj)),shape=(len(iv),len(v)))
  yy.append((M@res)[idx])
  # coherent species-state permutations, retain entire clade and same island assignments
  mat=np.zeros((len(v),999),np.float32)
  for j in np.unique(group):
   k=np.flatnonzero(group==j)
   if np.ptp(res[k])>0:mat[k]=res[k[np.argsort(rng.random((len(k),999)),axis=0)]]
  nulls.append((M@mat)[idx])
 Y=np.array(yy).T;N=np.array(nulls).transpose(1,0,2)
 response_labels=labels+['shallow_minus_'+k for k in labels[1:]]
 Y=np.column_stack([Y]+[Y[:,0]-Y[:,j] for j in range(1,len(labels))])
 # Do not use contrast null: distinct endpoint species pools do not preserve joint labels.
 Z=z[controls].copy()
 for k in ['draw','main_rec','isl_rec','main_rich']:Z[k]=np.log1p(z[k])
 for k in ['main_cov','isl_cov']:Z[k]=z[k]
 for k in labels:Z['n_'+k]=np.log1p(z.id.map(counts[k]))
 Z['gap']=1-z.id.map(counts.shallow)/z.id.map(raw.groupby('island_id').size())
 for k in ['pool_n','assessed_n']:Z[k]=np.log1p(z[k])
 Z['source_cov']=z.coverage
 # Standardize backup across unique islands; regional/family fixed effects remove baseline differences.
 f1=z.drop_duplicates('id')[feature];modifier=(z[feature].to_numpy()-f1.mean())/f1.std(ddof=0)
 Z['modifier']=modifier
 K=Z.to_numpy(float);K=K[:,K.std(0)>1e-9];K=(K-K.mean(0))/K.std(0)
 fre=pd.get_dummies(z.family+'_'+z.reg,dtype=float).to_numpy()
 # family-specific nuisance slopes for reach and total richness, allowing regional contrast independent of family composition.
 ff=pd.get_dummies(z.family,dtype=float).to_numpy()[:,1:]
 T=z.reg.eq('T').to_numpy(float)
 dist=np.clip(cdist(z[['x','y','z']],z[['x','y','z']])*6371.0088/(2*radius),0,1)
 kernel=((np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi+np.equal.outer(z.block.to_numpy(),z.block.to_numpy()))/2
 # weighted HC3, block and source overlap kernel; each draw refits slope model.
 bs=[];vs=[];cross=[];weights=[]
 for l,rr,s in zip(L,R,S):
  W=np.column_stack([K,fre,s,ff*l[:,None],ff*rr[:,None],l,rr,l*T,rr*T,modifier*T])
  X0=W*sw[:,None]
  Q=np.column_stack([l*modifier,l*modifier*T,rr*modifier,rr*modifier*T])*sw[:,None];YW=Y*sw[:,None]
  H0=np.linalg.pinv(X0);q=Q-X0@(H0@Q);yr=YW-X0@(H0@YW)
  A=q.T@q;B=q.T@yr
  if np.linalg.matrix_rank(A)<4:continue
  bh=np.linalg.solve(A,B);H=np.linalg.solve(A,q.T)
  full=np.column_stack([X0,Q]);HH=np.linalg.pinv(full);lev=1-np.einsum('ij,ji->i',full,HH)
  if lev.min()<1e-7:continue
  e=(yr-q@bh)/lev[:,None]
  V=np.array([(H*e[:,j])@kernel@(H*e[:,j]).T for j in range(Y.shape[1])])
  # standardized response slopes averaged over the same family weights for region contrast; baseline is reference family.
  bs.append(bh);vs.append(V);cross.append((A,B));weights.append(H*sw)
 if len(bs)!=500: print('skip',tag,len(bs),flush=True);continue
 A=np.array([x[0] for x in cross]);B=np.array([x[1] for x in cross]);V=np.array(vs);b=np.array(bs);h=np.mean(weights,axis=0)
 contrast=np.array([[1,0,0,0],[1,1,0,0],[0,1,0,0],[0,0,1,0],[0,0,1,1],[0,0,0,1],[1,0,-1,0],[1,1,-1,-1],[0,1,0,-1]])
 c_names=['backup_reach_N','backup_reach_T','backup_reach_T_minus_N','backup_richness_N','backup_richness_T','backup_richness_T_minus_N','backup_reach_minus_richness_N','backup_reach_minus_richness_T','regional_diff_backup_reach_minus_richness']
 # Null weights for each primary endpoint. Difference endpoints only spatial inference.
 pn=np.full((len(response_labels),len(contrast)),np.nan)
 for j in range(len(labels)):
  obs=contrast@b.mean(0)[:,j];sim=contrast@h@N[:,j,:];pn[j]=(1+(np.abs(sim)>=np.abs(obs[:,None])).sum(1))/1000
 np.savez_compressed('h4_backup_fit_'+tag+'.npz',A=A,B=B,V=V,contrast=contrast,permp=pn,df=np.array(G-1),labels=np.array(response_labels),terms=np.array(c_names))
 summary.append([tag,I,len(z),nt['N'],nt['T'],nb['N'],nb['T'],G,'|'.join(sorted(eligible)),len(labels),float(z.drop_duplicates('id').assessed_n.median()),float(z.drop_duplicates('id').coverage.median()),float(z.drop_duplicates('id').query("reg=='N'")[feature].mean()),float(z.drop_duplicates('id').query("reg=='T'")[feature].mean())])
 print(tag,summary[-1],flush=True)
pd.DataFrame(summary,columns='tag islands family_island_rows north tropical north_blocks tropical_blocks blocks families endpoints assessed_median coverage_median source_N source_T'.split()).to_csv('h4_backup_models.csv',index=False)
