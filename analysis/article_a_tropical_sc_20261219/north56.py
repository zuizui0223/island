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
out=[];distances=[]
panels={k:pd.read_csv('private_trio_'+k+'.csv',index_col=0) for k in ['known','inclusive','wild']}
u=pd.DataFrame(index=panels['inclusive'].query('minCount==3').index)
def run(scope='direct',depth=20,endpoint='binary'):
 d=pd.read_csv(base/f'snapshot/chapter1_trait_state_audit_{scope}.csv.gz')
 d=d[(d.trait_name=='tube_depth_class')&d.resolved_for_primary].set_index('accepted_species').canonical_signature
 y=d.map({'shallow':1,'deep':0,'intermediate':0 if endpoint!='strict' else np.nan}).dropna()
 y=y[y.index.str.lower().isin(tips)&y.index.isin(m.accepted_species)].sort_index()
 def group(sp):
  a=ancestry(tips[sp.lower()],par)
  return max((k for k in a if a[k]<=depth),key=a.get)
 ix=pd.factorize(np.array([group(sp) for sp in y.index]))[0]
 size=np.bincount(ix);pos=np.bincount(ix,weights=y).astype(int)
 pool=m[m.island_id.isin(u.index)&(m.source!='introduced')]
 a=pool[pool.accepted_species.isin(y.index)]
 species=pd.Index(sorted(a.accepted_species.unique()))
 k=ix[y.index.get_indexer(species)]
 mu=(pos/size)[k]
 rng=np.random.default_rng(20261220)
 perm=np.zeros((len(k),B))
 for j in np.unique(k):
  good=np.full(B,pos[j])
  for l,i in enumerate(np.where(k==j)[0]):
   draw=rng.random(B)<good/(size[j]-l)
   good-=draw
   perm[i]=draw-mu[i]
 x=u.join(a.groupby('island_id').size().rename('n')).dropna()
 x['gap']=1-x.n/pool.groupby('island_id').size()
 M=pd.crosstab(a.island_id,a.accepted_species).reindex(index=x.index,columns=species).values/x.n.values[:,None]*100
 obs=M@y.loc[species].values;expected=M@mu
 z=panels['known'].query('minCount==3 and perGroup>=2').join(x,how='inner')
 assert len(z)==56 and cov.loc[z.index,'analysis_regime'].eq('northern_midlatitude').all()
 i=x.index.get_indexer(z.index)
 Y=obs[i]-expected[i]
 N=M[i]@perm
 ids=pd.factorize(cov.loc[z.index,'spatial_block'])[0]
 G=ids.max()+1
 assert G==17
 S=np.eye(G)[ids].T
 def fit(label,target,others,mix=True,more=()):
  D=cov.loc[z.index,cols].copy()
  for v in ['records','rich','n']:D[v]=np.log1p(z[v])
  for v in ['coverage','diversity','gap']:D[v]=z[v]
  if mix:
   D['beeShare']=z.apishare
   D['flyShare']=z.flyshare
  for name in more:D[name]=extra[name].loc[z.index]
  for name in others:D[name]=nameval(name,z)
  D=(D-D.mean())/D.std(ddof=0)
  f=nameval(target,z).to_numpy(float)
  X=np.column_stack([np.ones(len(z)),D,(f-f.mean())/f.std()])
  n,p=X.shape
  assert np.linalg.matrix_rank(X)==p
  H=np.linalg.pinv(X);w=H[-1]
  R=np.eye(n)-X@H
  A=(S*w)@R
  scale=G/(G-1)*(n-1)/(n-p)
  def stat(V):
   return (w@V)/np.sqrt(scale*np.sum((A@V)**2,axis=0))
  b,se,sp=regression(X,ids,Y)
  assert np.isclose(stat(Y),b/se)
  def pv(v,t0):return (1+np.sum(abs(v)>=abs(t0)-1e-9))/(1+len(v))
  raw=pv(w@N,b)
  stud=pv(stat(N),stat(Y))
  # Restricted residuals, all 2^(G-1) Rademacher patterns modulo overall sign.
  X0=X[:,:-1]
  residual=Y-X0@np.linalg.lstsq(X0,Y,rcond=None)[0]
  E=S.T*residual[:,None]
  T=(w@E@signs)/np.sqrt(scale*np.sum(((A@E)@signs)**2,axis=0))
  wild=np.mean(abs(T)>=abs(stat(Y))-1e-9)
  if label=='joint':
   from scipy.spatial.distance import cdist
   lat,lon=np.radians(cov.loc[z.index,['island_latitude','island_longitude']].values.T)
   xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])*6371
   distance=cdist(xyz,xyz)
   for radius in [100,250,500,1000]:
    ratio=distance/radius
    K=np.maximum(1-ratio,0)**4*(1+4*ratio)
    L=w[:,None]*R/np.diag(R)[:,None]
    def spread(V):
     Q=L@V
     return np.sqrt((Q*(K@Q)).sum(axis=0))
    err=spread(Y)
    prob=pv((w@N)/spread(N),b/err)
    distances.append([scope,depth,endpoint,radius,b,err,prob])
  loo=[]
  for g in range(G):
   keep=ids!=g
   assert np.linalg.matrix_rank(X[keep])==p
   loo.append(np.linalg.pinv(X[keep])[-1]@Y[keep])
  width=t.ppf(.975,G-1)*se
  out.append([scope,depth,endpoint,label,n,G,(M[i].sum(0)>0).sum(),p,f.std(),n*(w@w),w@obs[i],w@expected[i],b,se,b-width,b+width,sp,raw,stud,wild,min(loo),max(loo)])
 fit('replay','moth',[],False)
 fit('mouths','moth',['apidae','fly'],False)
 fit('shares','moth',[])
 fit('joint','moth',['apidae','fly'])
 fit('joint_cont_controls','moth',['apidaeLog','flyLog'])
 fit('all_continuous','mothLog',['apidaeLog','flyLog'])
 fit('no_long_record','zero',['apidae','fly'])
 fit('sampling','moth',['apidae','fly'],True,['mothN','beeN','flyN'])
 fit('bee','apidae',['moth','fly'])
 fit('hoverfly','fly',['moth','apidae'])
def nameval(name,z):
 if name=='zero':return z.moth.eq(1)
 return z[name] if name in z else extra.loc[z.index,name]
from trio_traits import traits
extra=pd.DataFrame(index=panels['known'].index)
for g,tbl in traits.items():
 h=pd.read_csv('private_'+g+'.csv').dropna(subset=['species','speciesKey'])
 h=h[h.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+')]
 eligible=h.groupby('species').speciesKey.nunique().eq(1)
 h=h[h.coordinateUncertaintyInMeters.between(0,1000)&h.species.map(eligible)].drop_duplicates(['island_id','species'])
 h['length']=h.species.map(tbl)
 h=h.dropna(subset=['length'])
 a=h.groupby('island_id')
 extra[g+'Log']=-np.log(h.length).groupby(h.island_id).mean()
 extra[('bee' if g=='apidae' else g)+'N']=np.log1p(a.size())
 q=h.length.lt(np.quantile(list(tbl.values()),.75)).groupby(h.island_id).mean()
 assert np.allclose(q,panels['known'].loc[q.index,g])
signs=1.-2.*((np.arange(65536)[None,:]>>np.arange(17)[:,None])&1)
for args in [(),('all',),('direct',10),('direct',40),('direct',20,'strict')]:run(*args)
pd.DataFrame(out,columns='scope depth endpoint model islands blocks plants parameters sd vif observed expected excess se lo hi spatial_p perm_p student_perm_p wild_p drop_min drop_max'.split()).to_csv('north56.csv',index=False,float_format='%.9g')

pd.DataFrame(distances,columns='scope depth endpoint km excess hc3_hac_se student_perm_p'.split()).to_csv('north56_distance.csv',index=False,float_format='%.9g')
