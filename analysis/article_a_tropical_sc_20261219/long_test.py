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
import json
from guilds import keys
from collections import defaultdict
rich=defaultdict(list)
for a in json.load(open('gbif_spectra.json')):rich[sum(a)].append(len(a))
look=defaultdict(set)
for a in pd.read_csv('insect_counts.csv').itertuples():
 look[a.insects,a.other,a.families,a.years,a.focal,a.overlap].add(a.identified)
rows=[]
for p in sorted(Path('effort').glob('*.json')):
 d=json.loads(p.read_text())
 f={int(t['name']):t['count'] for t in d['counts'].get('FAMILY_KEY',[])}
 bees=sum(f.get(j,0) for j in keys)
 hover=f.get(6920,0);focal=bees+hover
 other=sum(f.values())-focal
 ids=look[d['count'],other,len(f.keys()-keys-{6920}),len(d['counts'].get('YEAR',[])),focal,round(d['ratio'],6)]
 assert ids
 s=[v for i in ids for v in rich[i]]
 butterfly=sum(f.get(j,0) for j in [7017,9417,5481,1933999,5473,6953])
 fly=f.get(5569,0);moth=f.get(8868,0)
 g=np.array([bees,hover,f.get(7285,0),butterfly,fly,moth])
 if not g.sum():continue
 def div(x):return 1-(x@x)/max(x.sum(),1)**2 if x.sum() else 0
 rows.append([p.stem,g.sum(),focal,min(s),max(s),np.mean(s),div(g),div(g[:4]),sum(j in f for j in keys|{6920,7285,5569,8868,7017,9417,5481,1933999,5473,6953}),sum(f.values()),int(not moth),int(not (fly+moth)),int(not (f.get(4334,0)+f.get(7911,0))),d['ratio']])
u=pd.DataFrame(rows,columns='id rec focal low high richness diversity background families total noMoth noEither noBee iou'.split()).set_index('id')
print(u.describe().T)
out=[]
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
 def fit(label,mask,proxy='noEither',s='richness',div='diversity'):
  z=x.loc[mask]
  i=x.index.get_indexer(z.index)
  D=cov.loc[z.index,cols].copy()
  for v in [s,'rec','total','n']:D[v]=np.log1p(z[v])
  D['gap']=z.gap;D['div']=z[div]
  D=(D-D.mean())/D.std()
  X=np.column_stack([np.ones(len(z)),D,z[proxy]])
  blocks=pd.factorize(cov.loc[z.index,'spatial_block'])[0]
  if min(z[proxy].sum(),len(z)-z[proxy].sum())<5 or len(z)<25 or np.linalg.matrix_rank(X)<X.shape[1]:return
  w=np.linalg.pinv(X)[-1]
  b,se,p=regression(X,blocks,obs[i]-expected[i])
  null=(w@M[i])@perm
  loo=[]
  for g in set(blocks):
   keep=blocks!=g
   if np.linalg.matrix_rank(X[keep])==X.shape[1]:loo.append(np.linalg.pinv(X[keep])[-1]@(obs[i]-expected[i])[keep])
  active=np.unique(k[(M[i].sum(0)>0)&(mu>0)&(mu<1)])
  out.append([scope,depth,endpoint,label,proxy,len(z),z[proxy].sum(),len(set(blocks)),(M[i].sum(0)>0).sum(),len(active),w@obs[i],w@expected[i],b,se,p,(1+(abs(null)>=abs(b)-1e-10).sum())/(B+1),min(loo),max(loo)])
 mask=x.rec>=10
 fit('base',mask)
 fit('low',mask,s='low')
 fit('high',mask,s='high')
 fit('moth',mask,'noMoth')
 fit('bee',mask,'noBee')
 fit('families',mask,s='families')
 fit('unambiguous',mask&(x.low==x.high))
 fit('background',mask,div='background')
 fit('more',x.rec>=50)
 fit('known',mask&(x.focal>=1))
 fit('plants',mask&(x.n>=10))
 fit('all',x.rec>=1)
 fit('geometry',mask&(x.iou>=.95))
for args in [(),('all',),('direct',10),('direct',40),('direct',20,'strict')]:run(*args)
pd.DataFrame(out,columns='scope depth endpoint panel proxy islands missing blocks species variable_clades observed expected excess se spatial_p perm_p drop_min drop_max'.split()).to_csv('long_results.csv',index=False,float_format='%.8g')
