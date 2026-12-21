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
out=[];cnt=[]
diagnostics=[]
replay={}
limits=[]
def analyze(scope,tabs):
 C,A=tabs.values()
 d=m[m.accepted_species.isin(C.index)&m.accepted_species.str.lower().isin(tips)].copy()
 d['compat']=d.accepted_species.map(C)
 d['aut']=d.accepted_species.map(A)
 regions=['northern_midlatitude','tropical','southern_extratropical']
 common=cov.loc[cov.analysis_regime.isin(regions),cols[-1]].std(ddof=0)
 s=d[d.compat.eq(1)].copy()
 south=s[s.island_id.isin(cov.index[cov.analysis_regime.eq(regions[-1])]) & s.source.ne('introduced')]
 f=s.dropna(subset=['aut'])
 pool=f.drop_duplicates('accepted_species').sort_values('accepted_species')
 names=pd.Index(pool.accepted_species)
 y=pool.aut.to_numpy(float)
 def strata(names):
  groups=[]
  for sp in names:
   v=ancestry(tips[sp.lower()],par)
   groups.append(max((k for k in v if v[k]<=20),key=v.get))
  return pd.factorize(pd.Index(groups))[0]
 ii=strata(names)
 mu=(np.bincount(ii,weights=y)/np.bincount(ii))[ii]
 rng=np.random.default_rng(20261219)
 mats=[]; info=[]
 def incidence(df,ids,names):
  b=df[df.island_id.isin(ids)]
  i=ids.get_indexer(b.island_id);j=names.get_indexer(b.accepted_species)
  assert min(j)>=0 and min(np.bincount(i,minlength=len(ids)))>0
  return csr_matrix((1/np.bincount(i)[i],(i,j)),shape=(len(ids),len(names)))
 def design(ids):
  X=cov.loc[ids,cols]
  X=(X-X.mean())/X.std(ddof=0)
  X[cols[-1]]/=common/cov.loc[ids,cols[-1]].std(ddof=0)
  X.columns=[*cols[:-1],'D']
  X.insert(0,'intercept',1.)
  return X
 x=south.groupby('island_id').aut.agg(['size','count'])
 x=x[x['count']>0].join(visitors)
 x['missing']=1-x['count']/x['size']
 x['few']=-np.log(x['count'])
 def fit(panel,sub,variables):
  ids=sub.index
  if len(ids)<25:return
  M=incidence(south.dropna(subset=['aut']),ids,names)
  X=design(ids)
  for v in variables:
   X[v]=(sub[v]-sub[v].mean())/(1 if v in binary else sub[v].std(ddof=0))
   X['D_'+v]=X.D*X[v]
  if np.linalg.matrix_rank(X.values)<X.shape[1]:return
  gid=pd.factorize(cov.loc[ids,'spatial_block'])[0]
  for term in ['D']+['D_'+v for v in variables]:
   xx=X[[c for c in X if c!=term]+[term]].values
   hh=np.linalg.pinv(xx)[-1]
   h=M.T@hh
   val,se,p=regression(xx,gid,M@(y-mu))
   assert abs(val-h@(y-mu))<1e-8
   vif=(hh@hh)*((xx[:,-1]-xx[:,-1].mean())**2).sum()
   mats.append(100*h)
   info.append([scope,panel,term,len(ids),gid.max()+1,100*se,p,vif])
 x['noID']=(x.identified==0).astype(float)
 x['noFamily']=(x.focal==0).astype(float)
 x['logOther']=np.log1p(x.other)
 x['logFamilies']=np.log1p(x.families)
 x['qualified']=((x.other>=10)&(x.families>=5)&(x.years>=3)).astype(float)
 x['other10']=(x.other>=10).astype(float)
 x['noInsects']=(x.insects==0).astype(float)
 x['logTotal']=np.log1p(x.other+x.focal)
 covars=['missing','few']
 def test(panel,b,terms):
  cnt.append([scope,panel,len(b),int(b.noID.sum()),int(b.noFamily.sum()),int(b.qualified.sum()),cov.loc[b.index,'spatial_block'].nunique()])
  if any(v in terms and min(b[v].sum(),len(b)-b[v].sum())<5 for v in binary):return
  fit(panel,b,terms)
 binary=['noID','noFamily','qualified','other10','noInsects']
 test('base',x,[])
 z=x[x.noID==1]
 test('noID_base',z,[])
 test('noID_effort',z,['logOther']+covars)
 test('noID_family_breadth',z,['logFamilies']+covars)
 test('noID_repeated',z,['qualified']+covars)
 test('noID_threshold',z,['other10']+covars)
 test('noID_limited',z[z.other<10],[])
 test('noID_other10',z[z.other>=10],[])
 test('noID_repeated_only',z[z.qualified==1],[])
 test('noID_background_positive',z[z.other>0],[])
 test('noID_no_background',z[z.other==0],[])
 test('noID_zero_contrast',z,['noInsects']+covars)
 test('zero_contrast',x,['noInsects']+covars)
 test('any_insects',x[x.insects>0],[])
 test('any_family',x[(x.other+x.focal)>0],[])
 test('other_positive',x[x.other>0],[])
 test('noID_any_insects',z[z.insects>0],[])
 for label,b in [('all',x),('other10',x[x.other>=10]),('other50',x[x.other>=50]),('other100',x[x.other>=100]),('repeated',x[x.qualified==1]),('overlap95',x[x.overlap>=.95])]:
  test(label+'_baseline',b,[])
  test(label+'_absence',b,['noID','logOther']+covars)
  test(label+'_family',b,['noFamily','logOther']+covars)
 for draw in [10,50,100]:
  b=x[x.other+x.focal>=draw].copy()
  b['miss']=[miss(n+k,k,draw) for n,k in zip(b.other,b.focal)]
  test('standardized_'+str(draw),b,['miss','logTotal']+covars)
  test('fixed100_'+str(draw),b[b.other+b.focal>=100],['miss','logTotal']+covars)
 W=np.array(mats).T
 chunks={}
 for ar in np.split(np.argsort(ii),np.cumsum(np.bincount(ii))[:-1]):
  if np.ptp(y[ar])>0:chunks.setdefault(len(ar),[]).append(ar)
 null=np.zeros((B,len(info)))
 for n,arrays in chunks.items():
  ar=np.array(arrays);Y=y[ar]-mu[ar];mat=W[ar].reshape(-1,len(info))
  for start in range(0,B,100):
   count=min(100,B-start);j=rng.random((count,len(ar),n)).argsort(axis=2)
   null[start:start+count]+=np.take_along_axis(Y[None,:,:],j,axis=2).reshape(count,-1)@mat
 obs=W.T@y;exp=W.T@mu;ex=obs-exp
 def pv(v,x):
  return (1+(np.abs(v)>=abs(x)-1e-10).sum())/(B+1)
 for j,row in enumerate(info):
  out.append(row+[obs[j],exp[j],ex[j],null[:,j].std(),pv(null[:,j],ex[j])])

from effort_report import miss
visitors=pd.read_csv('private_effort.csv',index_col='island_id')
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
pd.DataFrame(out,columns='scope panel term islands blocks spatial_se spatial_p vif observed expected excess null_sd perm_p'.split()).to_csv('effort_models.csv',index=False,float_format='%.9g')
pd.DataFrame(cnt,columns='scope panel islands noID noFamily qualified blocks'.split()).to_csv('effort_panels.csv',index=False)
