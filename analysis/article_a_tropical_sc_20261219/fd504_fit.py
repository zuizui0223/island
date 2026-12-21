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
fd=np.load('private_fd.npz')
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
   for mode in ['primary','weak','all_moths','full_records','no_moths','range','no_richness','unconditional']:
    if mode!='primary' and (depth!=20 or endpoint!='binary' or scope!='direct'):continue
    src='primary' if mode in ['no_richness','unconditional'] else mode
    F,L,I,J=fd[src+str(radius)].transpose(1,2,0)
    loss=F-I
    coef=[];var=[];weights=[];deletions=[]
    for j in range(len(loss)):
        pred=[F[j],np.log(L[j]),np.log(J[j]),loss[j]/.1]
        if mode=='no_richness':pred=[F[j],loss[j]/.1]
        if mode=='unconditional':pred=pred[1:]
        X=np.column_stack([baseX,*pred])
        assert np.linalg.matrix_rank(X)==X.shape[1]
        H=np.linalg.pinv(X)
        w=H[-1]
        R=np.eye(len(z))-X@H
        assert R.diagonal().min()>1e-8
        scores=w*(R@Y)/R.diagonal()
        weights.append(w);coef.append(w@Y);var.append(scores@C@scores)
        if mode=='primary' and depth==20 and endpoint=='binary' and scope=='direct':
            deletions.append([np.linalg.lstsq(X[ids!=l],Y[ids!=l],rcond=None)[0][-1] for l in range(G)])
    w=np.mean(weights,axis=0)
    b0=w@Y
    se=np.sqrt(np.mean(var)+(1+1/len(coef))*np.var(coef,ddof=1))
    width=t.ppf(.975,G-1)*se
    drop=np.mean(deletions,axis=0) if deletions else [np.nan]
    out.append([scope,depth,endpoint,radius,mode,len(z),G,(M[i].sum(0)>0).sum(),X.shape[1],len(coef),
      F.mean(),I.mean(),loss.mean(),np.mean(loss>0),sum(loss.mean(0)>0),sum((loss>0).mean(0)>=.95),
      w@obs[i],w@expected[i],b0,b0-width,b0+width,2*t.sf(abs(b0/se),G-1),
      (1+sum(abs(w@N)>=abs(b0)))/(B+1),np.mean(np.array(coef)>0),min(drop),max(drop)])
for args in [(),('direct',10),('direct',40),('direct',20,'strict'),('all',)]:run(*args)
pd.DataFrame(out,columns='scope depth endpoint km mode n blocks plants parameters draws main_fd island_fd loss positive_fraction positive_islands positive95 raw expected excess lo hi mix_p plant_p positive_slopes drop_min drop_max'.split()).to_csv('fd504_results.csv',index=False,float_format='%.8g')
