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
u=pd.DataFrame(index=panels['known'].index)
from scipy.spatial.distance import cdist
support=[];meta=[]
fd=np.load('private_vanish.npz')
anchors=pd.read_csv('private_anchors.csv',index_col=0)
nests=pd.read_csv('private_nest.csv')
frames={}
for km,t0 in nests.groupby('km'):
 selected=fd['ids'+str(km)]
 z=panels['known'].loc[selected].copy()
 z["coverage"]=z.measured.fillna(0)/z.rich
 z['main_rec']=t0.groupby('id').main.sum()
 frames[km]=z.join(anchors)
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
  z=df.join(x,how='inner').dropna(subset=['n','gap','coverage','diversity','apishare','flyshare'])
  sel=pd.Index(fd['ids'+str(radius)]).get_indexer(z.index)
  counts=fd[str(radius)][sel]
  i=x.index.get_indexer(z.index)
  Y=obs[i]-expected[i];N=M[i]@perm
  block=cov.loc[z.index,'spatial_block'].to_numpy()
  dist=np.clip(cdist(z[['x','y','z']],z[['x','y','z']])*6371.0088/(2*radius),0,1)
  C=((np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi+np.equal.outer(block,block))/2
  d=cov.loc[z.index,cols].copy()
  for name in ['records','rich','n','main_rec']:d[name]=np.log1p(z[name])
  for name in ['coverage','diversity','apishare','flyshare','gap']:d[name]=z[name]
  covariates=d.loc[:,d.std()>1e-9].to_numpy()
  for j,mm in enumerate([10,20,30]):
   if (depth!=20 or endpoint!='binary') and mm!=20:continue
   L,J,F,I=counts[:,[0,1,2+2*j,3+2*j]].transpose(1,2,0)
   rows=[];weights=[];support=[]
   for draw in range(500):
    keep=F[draw]>0
    state=np.minimum(2,I[draw,keep]).astype(int)
    ns=np.bincount(state,minlength=3)
    blocks=[len(set(block[keep][state==k])) for k in range(3)]
    if min(ns)<3 or min(blocks)<2:continue
    controls=np.column_stack([covariates[keep],np.log1p(L[draw,keep]),np.log1p(J[draw,keep]),np.log1p(F[draw,keep])])
    controls-=controls.mean(0)
    X=np.column_stack([np.eye(3)[state],controls])
    H=np.linalg.pinv(X);R=np.eye(len(state))-X@H
    if np.linalg.matrix_rank(X)<X.shape[1] or min(R.diagonal())<1e-7:continue
    h=H[:3];err=(R@Y[keep])/R.diagonal()
    score=h*err
    V=score@C[np.ix_(keep,keep)]@score.T
    w=np.zeros((3,len(z)));w[:,keep]=h
    weights.append(w);rows.append(np.r_[h@Y[keep],V[np.triu_indices(3)]])
    support.append([*ns,*blocks,len(set(block[keep]))])
   if not rows:continue
   means=np.mean(weights,axis=0)
   tag=f'{radius}_{mm}_{depth}_{endpoint}'
   np.savetxt('vz_'+tag+'.csv',rows,delimiter=',',fmt='%.10g')
   contrasts=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1],[0,1,-1]])
   null=contrasts@means@N;observed=contrasts@means@Y
   p=(1+(abs(null)>=abs(observed[:,None])).sum(1))/10000
   out.append([tag,len(z),len(rows),*np.mean(support,0),min(np.array(support)[:,-1]),*p])
for args in [(),('direct',10),('direct',40),('direct',20,'strict')]:run(*args)
pd.DataFrame(out,columns='tag islands draws zero one several blocks0 blocks1 blocks2 blocks df_blocks p0 p1 p2 p01 p02 p12'.split()).to_csv('vanish_support.csv',index=False)
