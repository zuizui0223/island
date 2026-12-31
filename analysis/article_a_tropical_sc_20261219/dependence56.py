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
z=pd.read_csv('private_trio_known.csv',index_col=0).query('minCount==3 and perGroup>=2')
assert len(z)==56 and cov.loc[z.index,'analysis_regime'].eq('northern_midlatitude').all()
pool=m[m.island_id.isin(z.index)&(m.source!='introduced')]
ids=pd.factorize(cov.loc[z.index,'spatial_block'])[0]
G=ids.max()+1
assert G==17
S=np.eye(G)[ids].T
D=cov.loc[z.index,cols].copy()
for v in ['records','rich']:D[v]=np.log1p(z[v])
for v in ['coverage','diversity','apishare','flyshare','apidae','fly']:D[v]=z[v]
F=(z.moth-z.moth.mean())/z.moth.std(ddof=0)
signs=1.-2.*((np.arange(65536)[None,:]>>np.arange(17)[:,None])&1)
out=[];support=[]
def clade(sp,depth):
 v=ancestry(tips[sp.lower()],par)
 return max((j for j in v if v[j]<=depth),key=v.get)
def run(scope='direct',depth=20,endpoint='binary',tag='all',minimum=5,metric='share',null='conditional'):
 d=pd.read_csv(base/f'snapshot/chapter1_trait_state_audit_{scope}.csv.gz')
 d=d[(d.trait_name=='tube_depth_class')&d.resolved_for_primary].set_index('accepted_species').canonical_signature
 y=d.map({'shallow':1,'deep':0,'intermediate':0 if endpoint!='strict' else np.nan}).dropna()
 y=y[y.index.str.lower().isin(tips)&y.index.isin(m.accepted_species)].sort_index()
 g=pd.read_csv('private_links_'+tag+'.csv',index_col=0)
 g=g[g.degree>=minimum].reindex(y.index).dropna()
 a=pool[pool.accepted_species.isin(g.index)]
 M=pd.crosstab(a.island_id,a.accepted_species).reindex(index=z.index,fill_value=0)
 sp=M.columns
 f=g.loc[sp]
 L=M.values.astype(float)
 positive=f.hawks.gt(0).values
 index=f.share.values.copy()
 if metric=='any':index=positive.astype(float)
 if metric=='two':index=f.hawks.ge(2).values.astype(float)
 if metric=='rank':index=f.share.rank(pct=True).values
 if metric=='cap':index=np.minimum(index,.1)
 if metric=='log':index=np.log1p(100*index)
 if metric=='count':index=np.log1p(f.hawks.values)
 if metric=='positive':
  L[:,~positive]=0
 if metric=='two':L[:,f.hawks.eq(1).values]=0
 positive=positive & (L.sum(0)>0)
 sd=index[L.sum(0)>0].std()
 adj=np.log(f.degree.values)
 def weights(C):
  P=C/C.sum(1,keepdims=True)
  V=index-P@index[:,None]
  J=adj-P@adj[:,None]
  if metric!='unadjusted':
   V-=J*((P*V*J).sum(1)/(P*J**2).sum(1))[:,None]
  W=P*V
  return W*sd/(W@index)[:,None]
 valid=np.array([len(set(index[row>0]))>1 and row.sum()>=4 for row in L])
 key=[scope,depth,endpoint,tag,minimum,metric,null]
 support.append(key+[valid.sum(),(L.sum(0)>0).sum(),positive.sum(),int(y.loc[sp[positive]].sum()),int(L.sum()),int((L@positive).min()),sd])
 if not valid.all():return
 W=weights(L)
 if not np.isfinite(W).all():return
 assert np.allclose(W.sum(1),0) and np.allclose(W@index,sd)
 J=D.copy();J['n']=np.log1p(L.sum(1));J['gap']=1-L.sum(1)/pool.groupby('island_id').size().reindex(z.index)
 X=np.column_stack([np.ones(len(z)),(J-J.mean())/J.std(),F])
 n,p=X.shape
 assert np.linalg.matrix_rank(X)==p
 if metric=='pooled':
  root=1/np.linalg.norm(W,axis=1)
  X=X*root[:,None]
  W=W*root[:,None]
 H=np.linalg.pinv(X);w=H[-1]
 R=np.eye(n)-X@H
 A=(S*w)@R
 scale=G/(G-1)*(n-1)/(n-p)
 strata=[(clade(s,depth),int(g.at[s,'hawks']>0) if null=='conditional' else 0) for s in g.index]
 ix=pd.factorize(pd.MultiIndex.from_tuples(strata))[0]
 size=np.bincount(ix);pos=np.bincount(ix,weights=y.loc[g.index]).astype(int)
 k=ix[g.index.get_indexer(sp)]
 mu=(pos/size)[k]
 rng=np.random.default_rng(20261220)
 perm=np.zeros((len(k),B))
 for j in np.unique(k):
  good=np.full(B,pos[j])
  for l,i in enumerate(np.where(k==j)[0]):
   draw=rng.random(B)<good/(size[j]-l)
   good-=draw
   perm[i]=draw-mu[i]
 obs=100*W@y.loc[sp].values
 Y=obs-100*W@mu
 N=100*W@perm
 def stat(V):return (w@V)/np.sqrt(scale*np.sum((A@V)**2,axis=0))
 b,se,spatial=regression(X,ids,Y)
 assert np.isclose(stat(Y),b/se)
 def pv(a,v):return (1+np.sum(abs(a)>=abs(v)-1e-9))/(B+1)
 e=Y-X[:,:-1]@np.linalg.lstsq(X[:,:-1],Y,rcond=None)[0]
 E=S.T*e[:,None]
 T=(w@E@signs)/np.sqrt(scale*np.sum(((A@E)@signs)**2,axis=0))
 loo=[]
 for j in range(G):
  keep=ids!=j
  loo.append(np.linalg.pinv(X[keep])[-1]@Y[keep])
 single=[]
 for j in ([] if metric=='pooled' else np.where(positive)[0]):
  C=L.copy();C[:,j]=0
  with np.errstate(invalid='ignore',divide='ignore'):
   val=100*w@weights(C)@(y.loc[sp].values-mu)
  if np.isfinite(val):single.append(val)
 width=t.ppf(.975,G-1)*se
 out.append(key+[w@obs,w@obs-b,b,b-width,b+width,spatial,pv(w@N,b),pv(stat(N),stat(Y)),np.mean(abs(T)>=abs(stat(Y))-1e-9),min(loo),max(loo),len(single),min(single,default=np.nan),max(single,default=np.nan),int(((mu>0)&(mu<1)&positive).sum())])
run()
for metric in ['pooled','any','two','rank','cap','log','count','positive','unadjusted']:run(metric=metric)
for tag in ['omit','poll','long']:run(tag=tag)
for n in [1,3,10]:run(minimum=n)
for depth in [10,40]:run(depth=depth)
run(scope='all')
run(endpoint='strict')
run(null='clade')
cols='scope depth endpoint source minimum metric null '
pd.DataFrame(support,columns=(cols+'islands plants linked linked_shallow occurrences min_linked predictor_sd').split()).to_csv('dependence_support.csv',index=False)
pd.DataFrame(out,columns=(cols+'observed expected excess lo hi spatial_p perm_p student_p wild_p block_min block_max deletions plant_min plant_max variable_linked').split()).to_csv('dependence_results.csv',index=False,float_format='%.8g')
