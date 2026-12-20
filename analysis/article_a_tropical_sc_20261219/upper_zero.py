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
from select50 import ids as fixed,v as nests
fd=np.load('private_upper.npz')
assert (fd['ids']==fixed).all()
frames={}
for radius,t0 in nests.groupby('km'):
 z=panels['known'].loc[fixed].copy()
 z['main_rec']=t0.groupby('id').main.sum()
 z['draw']=t0.groupby(['id','family'])[['main','island']].sum().min(axis=1).groupby(level=0).sum()
 loc=pd.read_csv('private_supply.csv').query('radius==@radius').groupby('id')[['x','y','z']].first()
 frames[radius]=z.join(loc)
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
  for roster in ['north56']:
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
   for v0 in ['records','rich','n','main_rec']:d[v0]=np.log1p(z[v0])
   for v0 in ['coverage','diversity','apishare','flyshare','gap']:d[v0]=z[v0]
   assert z.index.equals(fixed) and G==14
   d=d.loc[:,d.std()>1e-10]
   D=(d-d.mean())/d.std(ddof=0)
   baseX=np.column_stack([np.ones(len(z)),D])
   C=(K+S.T@S)/2
   from upper_pool import pool
   primary=(depth==20 and endpoint=='binary' and scope=='direct')
   if (scope,depth,endpoint)!=('direct',20,'binary'):continue
   from upper_pool import pool
   vals=fd['primary'+str(radius)].transpose(1,2,0)
   L,J,F,I=vals[:4]
   A0,A1=[np.maximum(a-1,0) for a in vals[18:20]]
   for pct,q in [(5,4),(10,10)]:
    for label,e in [('reach',vals[q+2]),('names',vals[q+1]==1)]:
        T=e.mean(0)
        X=np.column_stack([baseX,np.log(L).mean(0),np.log(J).mean(0),vals[q].mean(0),A0.mean(0),T,(A0-A1).mean(0)])
        H=np.linalg.pinv(X);w=H[-2]
        R=np.eye(len(z))-X@H
        score=w*(R@Y)/R.diagonal()
        se=np.sqrt(score@C@score);b0=w@Y
        out.append([radius,pct,label,e.mean(),np.median(e.sum(1)),sum(e.sum(1)>=5),T.max(),sum(T>.5),b0*.1,se*.1,2*t.sf(abs(b0/se),G-1),(1+sum(abs(w@N)>=abs(b0)))/(B+1)])
run()
pd.DataFrame(out,columns='km pct event probability median_events draws_at_least_five max_probability above_half slope_per_tenth se mix_p plant_p'.split()).to_csv('upper_zero.csv',index=False,float_format='%.9g')
