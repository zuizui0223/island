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
 # Sharp bounds for binary completions of the entire global SC pool.
 # Each species has just one unknown score across all islands, including its role in clade means.
 full=s.drop_duplicates('accepted_species').sort_values('accepted_species')
 idx=pd.Index(full.accepted_species);ii0=strata(idx);a=full.aut.to_numpy(float)
 x=south.groupby('island_id').aut.agg(['size','count'])
 for roster,ids in [('all_SC',x.index),('scored_islands',x.index[x['count']>0])]:
  h=100*incidence(south,ids,idx).T@np.linalg.pinv(design(ids).values)[-1]
  w=h-(np.bincount(ii0,weights=h)/np.bincount(ii0))[ii0]
  val=w@np.nan_to_num(a);u=w[np.isnan(a)]
  assert abs(w.sum())<1e-7
  diagnostics.append([scope,roster,len(ids),int(x.loc[ids,'size'].sum()),int(x.loc[ids,'count'].sum()),val+u[u<0].sum(),val+u[u>0].sum()])
 x=x[x['count']>0].join(visitors)
 x['missing']=1-x['count']/x['size']
 x['few']=-np.log(x['count'])
 x['low']=-np.log(x.richness.where(x.richness>0))
 x['effort']=np.log(x.records.where(x.records>0))
 x['rare5']=-x.es5
 x['rare10']=-x.es10
 x['poorFit']=-cov.bombus_channel_state
 def fit(panel,sub,variables):
  ids=sub.index
  if len(ids)<25:return
  M=incidence(south.dropna(subset=['aut']),ids,names)
  X=design(ids)
  for v in variables:
   X[v]=(sub[v]-sub[v].mean())/sub[v].std(ddof=0)
   X['D_'+v]=X.D*X[v]
  if np.linalg.matrix_rank(X.values)<X.shape[1]:return
  gid=pd.factorize(cov.loc[ids,'spatial_block'])[0]
  for term in ['D']+['D_'+v for v in variables]:
   xx=X[[c for c in X if c!=term]+[term]].values
   hh=np.linalg.pinv(xx)[-1]
   h=M.T@hh
   if (panel,term) in [('recorded','D_low'),('min5_rare','D_rare5'),('joint_traits','D')]:
    h0=100*incidence(south,ids,idx).T@hh
    wt=h0-(np.bincount(ii0,weights=h0)/np.bincount(ii0))[ii0]
    known=wt@np.nan_to_num(a);unknown=wt[np.isnan(a)]
    limits.append([scope,panel,term,known+unknown[unknown<0].sum(),known+unknown[unknown>0].sum()])
   val,se,p=regression(xx,gid,M@(y-mu))
   assert abs(val-h@(y-mu))<1e-8
   vif=(hh@hh)*((xx[:,-1]-xx[:,-1].mean())**2).sum()
   mats.append(100*h)
   info.append([scope,panel,term,len(ids),gid.max()+1,100*se,p,vif])
 assert x.records.notna().all()
 x['unrecorded']=(x.records==0).astype(float)
 fit('base',x,[])
 fit('no_records_base',x[x.records==0],[])
 fit('record_selection',x,['unrecorded'])
 fit('record_selection_adjusted',x,['unrecorded','missing','few'])
 fit('coverage',x,['missing'])
 fit('denominator',x,['few'])
 fit('joint_traits',x,['missing','few'])
 fit('climate_proxy',x.dropna(subset=['poorFit']),['poorFit','missing','few'])
 for label,threshold,ratio in [('recorded',1,0),('geometry90',1,.9),('geometry95',1,.95),('min5',5,0),('min10',10,0)]:
  b=x[(x.records>=threshold)&(x.iou>=ratio)]
  fit(label+'_base',b,[])
  fit(label,b,['low','effort','missing','few'])
  if threshold>=5:
   fit(label+'_rare',b,['rare'+str(threshold),'missing','few'])
 cnt.append([scope,len(x),x.records.notna().sum(),(x.records==0).sum(),(x.records>0).sum(),(x.records>=5).sum(),(x.records>=10).sum(),x.records.sum(),x.iou.min(),x['missing'].median()])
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
  if (row[1],row[2]) in [('recorded','D_low'),('joint_traits','D_missing'),('joint_traits','D_few'),('min5_rare','D_rare5'),('record_selection','D_unrecorded')]:
   replay['|'.join(row[:3])]=np.sort(abs(null[:,j]))
  out.append(row+[obs[j],exp[j],ex[j],null[:,j].std(),pv(null[:,j],ex[j])])

visitors=pd.read_csv('private_visitors.csv',index_col='island_id')
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
for rows,labels,file in [(out,'scope panel term islands blocks spatial_se spatial_p vif observed expected excess null_sd perm_p','southern'),(cnt,'scope islands queries zero positive min5 min10 records min_iou median_missing','support'),(diagnostics,'scope roster islands sc_records scored_records lower upper','bounds')]:
 pd.DataFrame(rows,columns=labels.split()).to_csv(file+'.csv',index=False,float_format='%.9g')

pd.DataFrame(limits,columns='scope panel term lower upper'.split()).to_csv('sensitivity.csv',index=False)
# Quantiles and exact tail counts for the main comparisons.
summary=[]
for key,values in replay.items():
 observed=next(abs(row[10]) for row in out if '|'.join(row[:3])==key)
 count=np.sum(values>=observed-1e-10)
 summary.append([*key.split('|'),B,count,*np.quantile(values,[.5,.95,.975])])
pd.DataFrame(summary,columns='scope panel term draws tail median_abs q95_abs q975_abs'.split()).to_csv('tails.csv',index=False)
