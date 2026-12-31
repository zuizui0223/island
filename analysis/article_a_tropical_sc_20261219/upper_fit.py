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
   for mode in ['primary','weak','full_records','all_moths','no_moths','range_control','quantile','replacement','count','positive','ten','thirty']:
    if not primary and mode!='primary':continue
    src=mode if mode in ['weak','full_records','all_moths','no_moths'] else 'primary'
    vals=fd[src+str(radius)].transpose(1,2,0)
    L,J,F,I=vals[:4]
    cut={'ten':10,'thirty':30}.get(mode,20)
    r=16+2*([10,20,30].index(cut))
    U,V=vals[r:r+2]
    A0,A1=[a if mode=='count' else np.maximum(a-1,0) for a in (U,V)]
    Dloss=A0-A1
    if mode=='positive':Dloss=Dloss.clip(min=0)
    for pct,q in [(5,4),(10,10)]:
        start,absent,none,shift,net,nupper=vals[q:q+6]
        T=shift/np.log(2) if mode=='quantile' else net if mode=='replacement' else absent
        sums=[];weights=[];drops=[];skip=0
        for j in range(len(T)):
            controls=[baseX,np.log(L[j]),np.log(J[j]),start[j],A0[j]]
            if mode=='range_control':controls.extend([F[j],F[j]-I[j]])
            X=np.column_stack(controls)
            target=np.column_stack([T[j],Dloss[j]])
            Z=np.column_stack([X,target])
            if np.linalg.matrix_rank(Z)!=Z.shape[1]:
                skip+=1;continue
            H=np.linalg.pinv(Z)
            R=np.eye(len(z))-Z@H
            if min(R.diagonal())<1e-7:
                skip+=1;continue
            Q=target-X@(np.linalg.pinv(X)@target)
            gram=Q.T@Q
            score=Q*((R@Y)/R.diagonal())[:,None]
            meat=score.T@C@score
            row=np.r_[gram[0],gram[1,1],Q.T@Y,meat[0],meat[1,1]]
            assert np.allclose(np.linalg.solve(gram,Q.T@Y),H[-2:]@Y,atol=1e-6)
            sums.append(row);weights.append(H[-2:])
            if primary and mode=='primary':
                drops.append([np.linalg.lstsq(Z[ids!=l],Y[ids!=l],rcond=None)[0][-2:] for l in range(G)])
        if not sums:continue
        W=np.mean(weights,axis=0)
        res=pool(sums)
        assert np.allclose(res[[0,4]],W@Y)
        null=W@N
        pv=(1+(np.abs(null)>=np.abs(W@Y)[:,None]).sum(1))/(B+1)
        if primary and mode=='primary' and radius==500:
            np.savetxt('upper_sums'+str(pct)+'.csv',sums,delimiter=',',fmt='%.11g',header='xx,xy,yy,xResponse,yResponse,meat11,meat12,meat22',comments='')
            np.savetxt('upper_null'+str(pct)+'.csv',null.T,delimiter=',',fmt='%.7g',header='tail,redundancy',comments='')
        loo=np.mean(drops,axis=0) if drops else np.full((1,2),np.nan)
        out.append([scope,depth,endpoint,radius,mode,pct,cut,len(z),G,(M[i].sum(0)>0).sum(),len(sums),skip,nupper.mean(),absent.mean(),none.mean(),A0.mean(),A1.mean(),(A0>A1).mean(),(A0.mean(0)>A1.mean(0)).sum(),*res,*pv,*loo.min(0),*loo.max(0)])
for args in [(),('direct',10),('direct',40),('direct',20,'strict'),('all',)]:run(*args)
pd.DataFrame(out,columns='scope depth endpoint km mode pct mm n blocks plants usable skipped upper_n absent_fraction no_replacement main_backup island_backup decline_fraction declining_islands tail lo_t hi_t p_t redundant lo_r hi_r p_r p_joint perm_t perm_r min_t min_r max_t max_r'.split()).to_csv('upper_results.csv',index=False,float_format='%.9g')
