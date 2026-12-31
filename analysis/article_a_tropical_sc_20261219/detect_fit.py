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
 for label,P in [('depth_reference',exposure[0]),('low_detection',exposure[1]),('high_detection',exposure[2]),('fixed20',pr[0,:,:,19]),('alpine_measured_reference',alpine_exposure)]:
    if clade!=20 and label!='depth_reference':continue
    P=P[:,sel]
    fits=[];weights=[]
    for p in P:
        X=np.column_stack([np.ones(len(z)),D,p*10])
        H=np.linalg.pinv(X);R=np.eye(len(z))-X@H
        w=H[-1];scores=w*(R@Y)/R.diagonal()
        fits.append([w@Y,scores@C@scores]);weights.append(w)
    tag=endpoint+'_'+str(clade)+'_'+label
    np.savetxt('det_'+tag+'.csv',fits,delimiter=',',fmt='%.10g')
    w=np.mean(weights,axis=0)
    null=w@N
    pv=(1+sum(abs(null)>=abs(w@Y)))/(B+1)
    rows.append([tag,len(z),G,(M[i].sum(0)>0).sum(),P.mean(),P.mean(0).std(),int((P.mean(0)>.5).sum()),pv])
for endpoint in ['classes','numeric']:
 for clade in [20,10,40]:run(endpoint,clade)
pd.DataFrame(rows,columns='tag islands blocks plants mean_probability sd_probability above_half plant_p'.split()).to_csv('detect_models.csv',index=False)
pd.DataFrame([dict(deep_ref=len(deep),numeric=len(numeric_depth),deep_median=deep.median(),deep_q25=deep.quantile(.25),deep_q75=deep.quantile(.75))]).to_csv('depth_support.csv',index=False)
