from wp import tree,ancestry
import pandas as pd,numpy as np,yaml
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
m['source']=np.where(m.origin_status!='unresolved',m.origin_status,np.where((m.tdwg_match_status=='accepted')&ok,'compatible','unknown'))
m=m[['island_id','accepted_species','source']].drop_duplicates()
assert not m.duplicated(['island_id','accepted_species']).any()
m=m[m.island_id.isin(cov.index)]
out=[];distances=[]
panels={k:pd.read_csv('private_trio_'+k+'.csv',index_col=0) for k in ['known','inclusive','wild']}
u=pd.DataFrame(index=panels['inclusive'].query('minCount==3').index)
from scipy.spatial.distance import cdist
support=[];meta=[]
b=pd.read_csv('private_supply.csv')
frames={}
for radius,t0 in b.groupby('radius'):
 g=t0.groupby('id')
 d=g[['main_long','main_rec','main_n','main_rareLong','isl_rareLong','main_rareTotal','isl_rareTotal','sharedLong','sharedShort','draw']].sum()
 assert not t0.duplicated(['id','group']).any()
 d['shared']=g.matchedLong.sum()
 d['turn']=np.minimum(d.main_rareLong,d.isl_rareLong)-d.shared
 d['within']=np.minimum(t0.main_rareLong,t0.isl_rareLong).groupby(t0.id).sum()-d.shared
 d['short_turn']=np.minimum(d.main_rareTotal-d.main_rareLong,d.isl_rareTotal-d.isl_rareLong)-g.matchedShort.sum()
 d['island_only']=g.isl_long.sum()-d.sharedLong
 d['raw_loss']=d.main_long-g.isl_long.sum()
 d['unmatched']=np.minimum(d.main_long,g.isl_long.sum())-d.sharedLong
 assert (d[['within','turn','short_turn']]>=-1e-8).all().all()
 assert (d.within<=d.turn+1e-8).all()
 assert np.allclose(2*d.turn+abs(d.main_rareLong-d.isl_rareLong),d.main_rareLong+d.isl_rareLong-2*d.shared)
 d['loss']=d.main_rareLong-d.isl_rareLong
 d['deficit']=d.loss.clip(lower=0)
 d['gain']=(-d.loss).clip(lower=0)
 d['minLong']=g.main_long.min()
 d['groups']=g.size()
 d=d.join(g[['x','y','z']].first())
 frames[radius]=d[(d.groups==3)&(d.minLong>=1)&(d.main_long>=5)&(d.main_rec>=50)].join(panels['known'].drop(columns=['groups']),how='inner')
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
 for radius,df in frames.items():
  for roster in ['north56','expanded']:
   z=df.join(x,how='inner')
   z=z.loc[cov.loc[z.index,'analysis_regime'].eq('northern_midlatitude')]
   if roster=='north56':z=z[z.perGroup>=2]
   i=x.index.get_indexer(z.index)
   ids=pd.factorize(cov.loc[z.index,'spatial_block'])[0];G=ids.max()+1
   if len(i)<50 or G<10:continue
   S=np.eye(G)[ids].T
   Y=obs[i]-expected[i]
   N=M[i]@perm
   P=z[['x','y','z']].values
   ratio=np.clip(cdist(P,P)*6371.0088/(2*radius),0,1)
   K=(np.arccos(ratio)-ratio*np.sqrt(1-ratio**2))*2/np.pi
   d=cov.loc[z.index,cols].copy()
   for v0 in ['records','rich','n','main_rec','draw']:d[v0]=np.log1p(z[v0])
   for v0 in ['coverage','diversity','apishare','flyshare','gap']:d[v0]=z[v0]
   d['baseline']=z.main_rareLong
   d=d.loc[:,d.std()>1e-10]
   D=(d-d.mean())/d.std(ddof=0)
   f=z.loss.to_numpy()
   baseX=np.column_stack([np.ones(len(z)),D])
   a=np.abs(f)
   v=z.turn.to_numpy()
   def test(label,other,target):
    X=np.column_stack([baseX,*other,target])
    n,p=X.shape
    assert np.linalg.matrix_rank(X)==p and z.index.is_unique
    H=np.linalg.pinv(X)
    R=np.eye(n)-X@H
    w=H[-1]
    A=(S*w)@R
    scale=G/(G-1)*(n-1)/(n-p)
    L=w[:,None]*R/np.diag(R)[:,None]
    def pv(v,t0):
     assert np.isfinite(v).all() and np.isfinite(t0)
     return (1+np.sum(abs(v)>=abs(t0)-1e-9))/(1+len(v))
    def block(V):return scale*np.sum((A@V)**2,axis=0)
    def kernel(V,C):
     Q=L@V
     return (Q*(C@Q)).sum(axis=0)
    def joint(V):return (w@V)/np.sqrt(block(V)+kernel(V,K))
    C=(K+S.T@S)/2
    def mixed(V):return (w@V)/np.sqrt(kernel(V,C))
    vals,U=np.linalg.eigh(C)
    assert vals.min()>-1e-8
    root=U*np.sqrt(vals.clip(0))
    X0=X[:,:-1]
    R0=np.eye(n)-X0@np.linalg.pinv(X0)
    def wild(V):
     err=(R0@V)/np.diag(R0)
     # Null fitted values lie in X0, annihilated by both w and R.
     rng2=np.random.default_rng(2187)
     draws=[mixed(err[:,None]*(root@rng2.normal(size=(n,9999 if j==0 else 10000)))) for j in range(10 if roster=="north56" and radius==500 and (scope,depth,endpoint)==("direct",20,"binary") else 1)]
     return pv(np.concatenate(draws),mixed(V))
    loo=[]
    for j in range(G):
     keep=ids!=j
     assert np.linalg.matrix_rank(X[keep])==p
     loo.append(np.linalg.pinv(X[keep])[-1]@Y[keep])
    b=w@Y
    width=t.ppf(.975,G-1)*np.sqrt(block(Y))
    row=dict(scope=scope,depth=depth,endpoint=endpoint,km=radius,roster=roster,
      islands=n,blocks=G,plants=(M[i].sum(0)>0).sum(),parameters=p,
      term=label,mean=target.mean(),sd=target.std(),positive=sum(target>1e-8),
      support_blocks=len(set(ids[target>1e-8])),vif=(w@w)*n*target.var(),
      raw=w@obs[i],expected=w@expected[i],excess=b)
    row.update(block_lo=b-width,block_hi=b+width,block_p=2*t.sf(abs(b)/np.sqrt(block(Y)),G-1),
       combined_p=pv(joint(N),joint(Y)),mix_perm_p=pv(mixed(N),mixed(Y)),
       wild_p=wild(Y),raw_wild_p=wild(obs[i]),drop_min=min(loo),drop_max=max(loo))
    out.append(row)
   test('turn',[f,a],v)
   test('loss_side',[np.maximum(-f,0),v],np.maximum(f,0))
   test('gain_side',[np.maximum(f,0),v],np.maximum(-f,0))
   test('net',[a,v],f)
   test('absolute',[f,v],a)
   test('bend_after',[f,v],np.maximum(f,0))
   test('bend_before',[f],np.maximum(f,0))
   test('turn_linear',[f],v)
   test('turn_short_adjusted',[f,a,z.short_turn],v)
   test('within_family',[f,a],z.within.to_numpy())
   assert (z.island_only==0).all() and (z.unmatched==0).all()
   test('raw_loss',[z.main_long],z.raw_loss.to_numpy())
   if (scope,depth,endpoint)==('direct',20,'binary'):
    meta.append([radius,roster,len(z),int(z.island_only.sum()),int(z.unmatched.sum()),int(z.raw_loss.gt(0).sum()),z.raw_loss.mean(),int((v>1e-8).sum()),int((f< -1e-9).sum()),z.main_long.sum(),z.sharedLong.sum()])
for args in [(),('all',),('direct',10),('direct',40),('direct',20,'strict')]:run(*args)
pd.DataFrame(out).to_csv('turn_results.csv',index=False,float_format='%.10g')
pd.DataFrame(meta,columns='km roster islands island_only raw_replacements raw_loss_islands mean_raw_loss matched_replacement_islands matched_gain_islands mainland_incidences shared_incidences'.split()).to_csv('turn_support.csv',index=False)
