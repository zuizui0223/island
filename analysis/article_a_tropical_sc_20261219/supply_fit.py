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
from scipy.spatial.distance import cdist
support=[];meta=[]
b=pd.read_csv('private_supply.csv')
frames={}
for radius,t0 in b.groupby('radius'):
 g=t0.groupby('id')
 d=g[['main_long','main_rec','main_n','main_rareLong','isl_rareLong','main_rareTotal','isl_rareTotal','sharedLong','sharedShort','draw']].sum()
 d['loss']=d.main_rareLong-d.isl_rareLong
 d['deficit']=d.loss.clip(lower=0)
 d['gain']=(-d.loss).clip(lower=0)
 d['otherLoss']=d.main_rareTotal-d.isl_rareTotal-d.loss
 d['absent']=1-d.sharedLong/d.main_long
 d['otherAbsent']=1-d.sharedShort/(d.main_n-d.main_long)
 d['netShare']=g.main_share.mean()-g.isl_share.mean()
 d['logGap']=g.main_logLen.mean()-g.isl_logLen.mean()
 d['mainShare']=g.main_share.mean()
 d['mainLog']=g.main_logLen.mean()
 d['minLong']=g.main_long.min()
 d['minDraw']=g.draw.min()
 d['minSpecies']=g.main_n.min()
 d['groups']=g.size()
 d['mainShort']=d.main_rareTotal-d.main_rareLong
 for group,h in t0.groupby('group'):
  h=h.set_index('id')
  d[group+'Loss']=h.main_rareLong-h.isl_rareLong
  d[group+'Base']=h.main_rareLong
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
   def fit(label,target,controls):
    D=d.copy()
    for name in controls:D[name]=z[name]
    D=D.loc[:,D.std()>1e-10]
    D=(D-D.mean())/D.std(ddof=0)
    f=z[target].to_numpy(float)
    X=np.column_stack([np.ones(len(z)),D,(f-f.mean())/f.std()])
    n,p=X.shape
    if np.linalg.matrix_rank(X)<p:return
    H=np.linalg.pinv(X);w=H[-1]
    R=np.eye(n)-X@H
    A=(S*w)@R
    scale=G/(G-1)*(n-1)/(n-p)
    def stat(V):return (w@V)/np.sqrt(scale*np.sum((A@V)**2,axis=0))
    b,se,sp=regression(X,ids,Y)
    assert np.isclose(stat(Y),b/se)
    def pv(v,t0):return (1+np.sum(abs(v)>=abs(t0)-1e-9))/(1+len(v))
    stud=pv(stat(N),stat(Y))
    L=w[:,None]*R/np.diag(R)[:,None]
    def spread(V):
     Q=L@V
     return np.sqrt((Q*(K@Q)).sum(axis=0))
    raw_block=regression(X,ids,obs[i])[2]
    both=lambda V: np.sqrt(spread(V)**2+scale*np.sum((A@V)**2,axis=0))
    joint=pv((w@N)/both(N),b/both(Y))
    shared=pv((w@N)/spread(N),b/spread(Y))
    loo=[]
    for j in range(G):
     keep=ids!=j
     if np.linalg.matrix_rank(X[keep])==p:loo.append(np.linalg.pinv(X[keep])[-1]@Y[keep])
    width=t.ppf(.975,G-1)*se
    out.append([scope,depth,endpoint,radius,roster,label,n,G,(M[i].sum(0)>0).sum(),p,f.mean(),f.std(),(f>0).sum(),n*(w@w),w@obs[i],w@expected[i],b,b-width,b+width,sp,pv(w@N,b),stud,shared,joint,raw_block,min(loo),max(loo)])
   fit('matched','loss',['main_rareLong'])
   fit('deficit','deficit',['gain','main_rareLong'])
   fit('specific','loss',['main_rareLong','otherLoss','mainShort'])
   fit('unconditional','loss',[])
   fit('fraction','netShare',['mainShare'])
   fit('length','logGap',['mainLog'])
   fit('missing','absent',['main_long','otherAbsent'])
   for group in ['moth','fly','apidae']:
    fit(group,group+'Loss',[g+'Base' for g in ['moth','fly','apidae']]+[g+'Loss' for g in ['moth','fly','apidae'] if g!=group])
   if (scope,depth,endpoint)==('direct',20,'binary'):
    meta.append([radius,roster,len(z),G,z.main_long.min(),z.main_long.median(),z.main_long.max(),z.main_rec.median(),z.minDraw.median(),np.mean(K[np.triu_indices(len(z),1)]),z.index.nunique(),obs[i].mean(),expected[i].mean()])
for args in [(),('all',),('direct',10),('direct',40),('direct',20,'strict')]:run(*args)
pd.DataFrame(out,columns='scope depth endpoint km roster target islands blocks plants parameters mean sd positive vif observed expected excess lo hi block_p perm_p student_p anchor_p combined_p raw_block_p drop_min drop_max'.split()).to_csv('supply_results.csv',index=False,float_format='%.9g')
pd.DataFrame(meta,columns='km roster islands blocks min_long median_long max_long median_records median_min_draw mean_overlap unique_islands mean_shallow expected'.split()).to_csv('supply_support.csv',index=False)
