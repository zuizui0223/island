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

exposure=pr@ref
# Published measured species means from the alpine study preview.
import re,html
ss=Path('alpine_measure.html').read_text()
ar=[[html.unescape(x.strip()) for x in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>',r,re.S)] for r in re.findall(r'<tr[^>]*>(.*?)</tr>',ss,re.S)]
alpine=pd.DataFrame(ar[1:],columns=ar[0])
alpine['MEAN']=pd.to_numeric(alpine.MEAN,errors='coerce')
alpine=alpine.dropna(subset=['MEAN'])
assert len(alpine)==26
ad=alpine.set_index('PLANT.SPECIES').MEAN
deep_alp=ad[ad>=10]
alp_ref=np.bincount(np.rint(deep_alp).astype(int),minlength=101)[1:]/len(deep_alp)
assert np.isclose(alp_ref.sum(),1)
alpine_exposure=pr[0]@alp_ref
comparison=pd.concat([ad.rename('measured'),depth.rename('extracted')],axis=1).dropna()
matches=m[m.island_id.isin(fd['ids'])&m.accepted_species.isin(ad.index)&(m.source!='introduced')]
pd.DataFrame([dict(measured_species=len(ad),deep_species=len(deep_alp),overlap_species=len(comparison),mae_mm=np.abs(comparison.measured-comparison.extracted).mean(),matched_species=matches.accepted_species.nunique(),matched_islands=matches.island_id.nunique(),incidences=len(matches))]).to_csv('depth_measured_support.csv',index=False)

# numeric-flower subset: independent species-wise measurements, common 10-mm response definition
rows=[];aggregates=[]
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
 z=panels['known'].loc[fd['ids']].join(x,how='inner').join(anchors)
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

 scenarios=[('depth_reference',ref,0,True),('low_detection',ref,1,True),('high_detection',ref,2,True),
            ('all_depths',ref,0,False),('fixed20',np.eye(100)[19],0,True),
            ('alpine_measured_reference',alp_ref,0,True)]
 for label,reference,scenario,conditional in scenarios:
    if clade!=20 and label!='depth_reference':continue
    L,Z,S,A=[v[:,sel] for v in exposure_pair(reference,scenario,conditional)]
    # beta in units of one SD of island exposure, normalized by fixed across-draw scale.
    scales=np.array([L.mean(0).std(),Z.mean(0).std()])
    assert min(scales)>1e-8
    fits=[];weights=[];cv=[];cor=[];vif=[]
    folds=[np.where(block==b)[0] for b in sorted(set(block))]
    for l,p,s,a in zip(L,Z,S,A):
        K=np.column_stack([D,s,a])
        K=K[:,K.std(0)>1e-9]
        K=(K-K.mean(0))/K.std(0)
        K=np.column_stack([np.ones(len(z)),K])
        Q=np.column_stack([l,p])/scales
        X=np.column_stack([K,Q])
        H=np.linalg.pinv(X); R=np.eye(len(z))-X@H
        assert np.linalg.matrix_rank(X)==X.shape[1] and R.diagonal().min()>1e-7
        W=H[-2:]; score=W*((R@Y)/R.diagonal())
        V=score@C@score.T
        # FWL sufficient crossproducts; Actions will refit both single models and joint model.
        q=Q-K@np.linalg.pinv(K)@Q
        yres=Y-K@np.linalg.pinv(K)@Y
        A2=q.T@q; b=q.T@yres
        cor.append(np.corrcoef(q.T)[0,1]);vif.append(1/(1-cor[-1]**2))
        small=[]
        ww=[]
        errors=[]
        for use in [[],[0],[1],[0,1]]:
            design=np.column_stack([K,Q[:,use]])
            HH=np.linalg.pinv(design); residual=Y-design@(HH@Y)
            if len(use)==1:
                w=HH[-1]; scores=w*residual/(1-np.einsum('ij,ji->i',design,HH))
                small.append(scores@C@scores);ww.append(w)
            # spatial leave-one-block-out, excluding all islands in the held-out block
            pred=np.empty(len(z))
            for test in folds:
                train=np.ones(len(z),bool);train[test]=False
                beta=np.linalg.lstsq(design[train],Y[train],rcond=None)[0]
                pred[test]=design[test]@beta
            errors.append((Y-pred)**2)
        fits.append([A2[0,0],A2[0,1],A2[1,1],*b,*small,V[0,0],V[0,1],V[1,1]])
        weights.append(np.vstack([ww,W,W[0]-W[1]]))
        cv.append([np.sum(np.asarray(errors)[:,test],axis=1) for test in folds])
    tag=f'{endpoint}_{clade}_{label}'
    meanW=np.mean(weights,axis=0)
    obs=meanW@Y;null=meanW@N
    pv=(1+np.sum(abs(null)>=abs(obs[:,None]),axis=1))/(B+1)
    # Store only anonymous crossproducts, covariance elements and block-aggregate errors.
    cv=np.asarray(cv)
    np.savez_compressed('red_'+tag+'.npz',fit=np.asarray(fits),cv=cv.mean(0),p=pv,blocksizes=np.array([len(f) for f in folds]))
    rows.append(dict(tag=tag,islands=len(z),blocks=G,plants=int((M[i].sum(0)>0).sum()),loss_mean=L.mean(),loss_sd=scales[0],zero_mean=Z.mean(),zero_sd=scales[1],source_coverage=A.mean(),min_coverage=A.min(),corr=np.corrcoef(L.mean(0),Z.mean(0))[0,1],partial_corr=np.mean(cor),vif=np.mean(vif),zero_above_half=int((Z.mean(0)>.5).sum())))
    print(tag, 'p_perm', pv, 'rmse',np.sqrt(cv.mean(0).sum(0)/len(z)),flush=True)
for endpoint in ['classes','numeric']:
 for clade in [20,10,40]:run(endpoint,clade)
pd.DataFrame(rows).to_csv('redundancy_support.csv',index=False)
