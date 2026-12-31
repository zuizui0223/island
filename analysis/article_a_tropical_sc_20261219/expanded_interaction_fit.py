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
fd=np.load('private_detect.npz')
anchors=pd.read_csv('private_anchors.csv',index_col=0)
from scipy.spatial.distance import cdist
import hashlib
assert hashlib.sha256(Path('nhm_depth.csv').read_bytes()).hexdigest()=='7548836b788ad5c9a3a6eaf382c05646ac2b0be73d889092228a3fba9dea5e0b'
d=pd.read_csv('nhm_depth.csv',low_memory=False)
a,b=[pd.to_numeric(d[k].str.extract(r'^([0-9.]+) cm$')[0],errors='coerce')*10 for k in ['corolla tube min. length [cm]','corolla tube max. length [cm]']]
depth=pd.Series(((a+b)/2).values,index=d.taxon).loc[~d.taxon.duplicated().values]
depth=depth[depth.between(1,100)&(a<=b).values[~d.taxon.duplicated().values]]
d=pd.read_csv(base/'snapshot/chapter1_trait_state_audit_direct.csv.gz')
d=d[(d.trait_name=='tube_depth_class')&d.resolved_for_primary].set_index('accepted_species').canonical_signature
y=d.map({'shallow':1,'deep':0,'intermediate':0}).dropna()
y=y[y.index.str.lower().isin(tips)&y.index.isin(m.accepted_species)].sort_index()
# Freeze reference depths over the entire eligible global plant pool, not each island's observed flora.
deep=depth.reindex(y[y==0].index.intersection(d[d=='deep'].index)).dropna()
numeric_depth=depth.reindex(y.index).dropna()
print('reference',len(deep),'numeric match',len(numeric_depth),deep.describe())
ref=np.bincount(np.rint(deep).astype(int),minlength=101)[1:]/len(deep)
assert np.isclose(ref.sum(),1)
pr=fd['prob']
rr=np.load('private_redundancy.npz')
assert np.array_equal(rr['ids'],fd['ids'])
main=rr['source']; expect=rr['expected']
assert np.all(expect>=0)
assert np.all((1-pr)<=expect+1e-5)
def exposure_pair(ref,scenario,conditional=True):
    # Fixed global species depth weights, not the island's realized flower mix.
    weights=ref*(main>0) if conditional else np.broadcast_to(ref,main.shape)
    coverage=weights.sum(-1)
    assert coverage.min()>0
    w=weights/coverage[:,:,None]
    source=(np.log2(1+main)*w).sum(-1)
    deficit=source-(np.log2(1+expect[scenario])*w).sum(-1)
    zero=(pr[scenario]*w).sum(-1)
    return deficit,zero,source,coverage

a0=pd.read_csv('expanded_coverage.csv')
draws=np.load('expanded_features.npz')
scenarios=[('page_main_wild_importance_all_10',0),('page_main_wild_importance_all_20',0),
 ('page_main_native_importance_all_10',0),('page_allnh_native_importance_all_10',0),
 ('pc_main_native_10',0),('pc_allnh_native_10',0)]
features={k:(draws[k],a0[a0.score.eq(k)].assessed.values,a0[a0.score.eq(k)].pool.values) for k,_ in scenarios}
rows=[]

from itertools import combinations


def run(endpoint,clade):
 yy=y if endpoint=='classes' else (numeric_depth<10).astype(float)
 def group(sp):
  a=ancestry(tips[sp.lower()],par)
  return max((k for k in a if a[k]<=clade),key=a.get)
 ix=pd.factorize([group(s) for s in yy.index])[0]
 size=np.bincount(ix);pos=np.bincount(ix,weights=yy).astype(int)
 pool=m[m.island_id.isin(u.index)&(m.source!='introduced')]
 a=pool[pool.accepted_species.isin(yy.index)]
 species=pd.Index(sorted(a.accepted_species.unique()))
 k=ix[yy.index.get_indexer(species)]
 mu=(pos/size)[k]
 rng=np.random.default_rng(20261220)
 perm=np.zeros((len(k),B))
 for j in np.unique(k):
    good=np.full(B,pos[j])
    for l,i in enumerate(np.where(k==j)[0]):
        draw=rng.random(B)<good/(size[j]-l);good-=draw;perm[i]=draw-mu[i]
 x=u.join(a.groupby('island_id').size().rename('n')).dropna()
 x['gap']=1-x.n/pool.groupby('island_id').size()
 M=pd.crosstab(a.island_id,a.accepted_species).reindex(index=x.index,columns=species).values/x.n.values[:,None]*100
 Y0=M@(yy.loc[species].values-mu)
 N0=M@perm
 for score,scenario in scenarios:
    z=panels['known'].loc[fd['ids']].join(x,how='inner').join(anchors)
    z=z.loc[pd.Index(fd['ids'][features[score][1]>0])]
    z['coverage']=z.measured.fillna(0)/z.rich
    z['main_rec']=pd.read_csv('private_nest.csv').query('km==500').groupby('id').main.sum()
    i=x.index.get_indexer(z.index);sel=pd.Index(fd['ids']).get_indexer(z.index)
    Y=Y0[i];N=N0[i]
    block=cov.loc[z.index,'spatial_block'].values
    G=len(set(block))
    dist=np.clip(cdist(z[['x','y','z']],z[['x','y','z']])*6371.0088/1000,0,1)
    C=((np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi+np.equal.outer(block,block))/2
    controls=cov.loc[z.index,cols].copy()
    for name in ['records','rich','n','main_rec']:controls[name]=np.log1p(z[name])
    for name in ['coverage','diversity','apishare','flyshare','gap']:controls[name]=z[name]
    D=controls.loc[:,controls.std()>1e-9].values
    D=(D-D.mean(0))/D.std(0)
    folds=[np.where(block==b)[0] for b in sorted(set(block))]
    train=[np.setdiff1d(np.arange(len(z)),test) for test in folds]
    assert len(z)>=200 and G>=18
    L,Z,S,A=[v[:,sel] for v in exposure_pair(ref,scenario,True)]
    m0,nscore,ntotal=features[score]
    U=m0[:,sel];ns=nscore[sel];nt=ntotal[sel]
    scale=np.array([L.mean(0).std(),Z.mean(0).std(),U.mean(0).std()])
    mean=np.array([L.mean(),Z.mean(),U.mean()])
    assert min(scale)>1e-9,(score,scale)
    tag=f'{endpoint}_{clade}_{score}_det{scenario}'
    if Path('expanded_mod_'+tag+'.npz').exists():
        old=np.load('expanded_mod_'+tag+'.npz')
        corr=old['fit'][:,1]/np.sqrt(old['fit'][:,0]*old['fit'][:,2])
        vif=1/(1-corr**2)
        rows.append(dict(tag=tag,islands=len(z),blocks=G,plants=int((M[i].sum(0)>0).sum()),modifier_mean=mean[2],modifier_sd=scale[2],loss_sd=scale[0],zero_sd=scale[1],assessed_min=int(ns.min()),assessed_median=float(np.median(ns)),modifier_positive_islands=int((U.mean(0)>1e-8).sum()),positive_blocks=len(set(block[U.mean(0)>1e-8])),partial_corr=np.mean(corr),vif=np.mean(vif),valid_draws=int(old['valid_draws']),invalid_draws=int(old['invalid_draws'])))
        print('resumed',tag,flush=True)
        continue
    fits=[];weights=[];cv=[];corr=[];vif=[];invalid=0
    for l,p,s,a,mod in zip(L,Z,S,A,U):
        q=(np.column_stack([l,p,mod])-mean)/scale
        K=np.column_stack([q,D,s,a,np.log1p(ns),np.log1p(nt)])
        K=K[:,K.std(0)>1e-9]
        K=(K-K.mean(0))/K.std(0)
        K=np.column_stack([np.ones(len(z)),K])
        # On this restricted support some nuisance controls are linearly dependent.
        # Retain the main exposure/modifier terms first, remove only exact redundant columns.
        keep=[]
        for j in range(K.shape[1]):
            if np.linalg.matrix_rank(K[:,keep+[j]],tol=1e-8)>len(keep):keep.append(j)
        K=K[:,keep]
        Q=q[:,:2]*q[:,2,None]
        X=np.column_stack([K,Q])
        H=np.linalg.pinv(X); R=np.eye(len(z))-X@H
        if np.linalg.matrix_rank(X)!=X.shape[1]:
            invalid+=1;continue
        W=H[-2:]
        # A nuisance-only singleton can have h=1. Its partial interaction
        # coefficient weight must be zero; it contributes no interaction variance.
        good=R.diagonal()>1e-7
        if np.max(np.abs(W[:,~good]),initial=0)>=1e-7:
            invalid+=1;continue
        ss=W*np.divide(R@Y,R.diagonal(),out=np.zeros(len(z)),where=good)
        V=ss@C@ss.T
        # FWL sufficient crossproducts allow Actions to independently refit interaction contrasts.
        KK=np.linalg.pinv(K); qr=Q-K@(KK@Q); yr=Y-K@(KK@Y)
        A2=qr.T@qr; b=qr.T@yr
        cc=np.corrcoef(qr.T)[0,1]
        var=[];ww=[];cvrows=[];bad=False
        for use in [[],[0],[1],[0,1]]:
            X0=np.column_stack([K,Q[:,use]])
            HH=np.linalg.pinv(X0);res=Y-X0@(HH@Y)
            if len(use)==1:
                h=HH[-1]; diag=1-np.einsum('ij,ji->i',X0,HH)
                good=diag>1e-7
                if np.max(np.abs(h[~good]),initial=0)>=1e-7:
                    bad=True;break
                sc=h*np.divide(res,diag,out=np.zeros(len(z)),where=good)
                var.append(sc@C@sc);ww.append(h)
            # refit by leaving out an entire spatial block; Gram downdate is an exact OLS solve
            gram=X0.T@X0; cross=X0.T@Y
            pred=np.empty(len(z))
            for test,tr in zip(folds,train):
                te=X0[test]
                g=gram-te.T@te; k=cross-te.T@Y[test]
                if np.linalg.cond(g)<1e8:
                    beta=np.linalg.solve(g,k)
                else:beta=np.linalg.lstsq(X0[tr],Y[tr],rcond=None)[0]
                pred[test]=te@beta
            cvrows.append((Y-pred)**2)
        if bad:
            invalid+=1;continue
        corr.append(cc);vif.append(1/(1-cc**2))
        fits.append([A2[0,0],A2[0,1],A2[1,1],*b,*var,V[0,0],V[0,1],V[1,1]])
        weights.append(np.vstack([ww,W,W[0]-W[1]]))
        cv.append([np.sum(np.asarray(cvrows)[:,test],axis=1) for test in folds])
    tag=f'{endpoint}_{clade}_{score}_det{scenario}'
    print(tag,'valid draws',len(fits),'invalid',invalid,flush=True)
    if len(fits)<2:continue
    w=np.mean(weights,axis=0)
    pv=(1+np.sum(abs(w@N)>=abs(w@Y)[:,None],axis=1))/(B+1)
    cv=np.asarray(cv)
    np.savez_compressed('expanded_mod_'+tag+'.npz',fit=np.asarray(fits),cv=cv.mean(0),p=pv,blocksizes=np.array([len(f) for f in folds]),valid_draws=len(fits),invalid_draws=invalid)
    rows.append(dict(tag=tag,islands=len(z),blocks=G,plants=int((M[i].sum(0)>0).sum()),modifier_mean=mean[2],modifier_sd=scale[2],loss_sd=scale[0],zero_sd=scale[1],assessed_min=int(ns.min()),assessed_median=float(np.median(ns)),modifier_positive_islands=int((U.mean(0)>1e-8).sum()),positive_blocks=len(set(block[U.mean(0)>1e-8])),partial_corr=np.mean(corr),vif=np.mean(vif),valid_draws=len(fits),invalid_draws=invalid))
    print(tag,'WP',pv,'RMSE',np.sqrt(cv.mean(0).sum(0)/len(z)),flush=True)
for endpoint in ['classes','numeric']:
 for clade in [20]:run(endpoint,clade)
pd.DataFrame(rows).to_csv('expanded_interaction_support.csv',index=False)
