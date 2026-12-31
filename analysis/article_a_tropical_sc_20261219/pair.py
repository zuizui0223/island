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
 from guilds import guilds,insects
 v=guilds().reindex(names.str.lower());v.index=names
 bees=v.bee.eq(True);mix=bees&v.other.eq(True);strict=bees&v.other.eq(False)&v.uncertain.eq(False)
 observed=insects()
 assert len(observed)==188
 observed['total']=observed.bees+observed.flies
 observed['balance']=np.log((observed.flies+.5)/(observed.bees+.5))
 observed['effort']=np.log1p(observed.other_records)
 observed['abundance']=np.log1p(observed.total)
 observed['scarce']=-np.log1p(observed.bees)
 observed['fly']=np.log1p(observed.flies)
 agg=south.groupby('island_id').aut.agg(['count','size'])
 observed['missing']=1-agg['count']/agg['size']
 observed['few']=-np.log(agg['count'].replace(0,np.nan))
 south=south.dropna(subset=['aut'])
 assert len(observed)==len(agg[agg['count']>0]) or scope=='direct'
 if scope=='all':
  assert sorted(observed.total)==sorted(pd.read_csv('insect_counts.csv').focal)
  observed[['bees','flies','other_records']].sort_values(['bees','flies','other_records']).to_csv('guild_counts.csv',index=False)
 def get(k):return south[south.accepted_species.isin(names[k])]
 for label,k in [('matched',v.visitors.notna()),('bee_only',strict),('mixed',mix),('bee_hover',bees&v.hover.eq(True)),('bee_only_ge2',strict&v.known.ge(2))]:
  z=get(k)
  diagnostics.append([scope,label,z.accepted_species.nunique(),z.island_id.nunique(),len(z),z[z.aut==1].accepted_species.nunique()])
 ii0=strata(names)
 for comparison in ['exclusive','exclusive_hover','majority3','majority2','majority5','majority3_hover','majority3_resolved','majority3_equal','majority3_repeat']:
  if comparison.startswith('exclusive'):
   left=strict;right=mix
  else:
   eligible=bees & (v.known>=int(comparison[8]))
   if comparison.endswith('resolved'):eligible=eligible&v.uncertain.eq(False)
   frac=v.network_fraction if comparison.endswith(('equal','repeat')) else v.bee_fraction
   if comparison.endswith('repeat'):eligible=eligible&v.networks.ge(2)
   left=eligible & frac.ge(.5)
   right=eligible & frac.lt(.5)
  if comparison.endswith('hover'):right=right&v.hover.eq(True)
  assert not (left&right).any()
  L,R=get(left),get(right)
  shared=observed.loc[sorted(set(L.island_id)&set(R.island_id))]
  for panel,b,terms in [
    ('isolation',shared,['D']),
    ('ratio',shared[shared.total>=1],['balance','abundance','effort','D']),
    ('traits',shared[shared.total>=1],['balance','abundance','effort','D','missing','few']),
    ('min5',shared[shared.total>=5],['balance','abundance','effort','D']),
    ('both',shared[(shared.bees>0)&(shared.flies>0)],['balance','abundance','effort','D']),
    ('bee_count',shared[shared.other_records>=10],['scarce','fly','effort','D']),
    ('interaction_adjusted',shared[shared.total>=1],['interaction','balance','abundance','effort','D','missing','few','D_missing','D_few']),
    ('interaction',shared[shared.total>=1],['interaction','balance','abundance','effort','D'])]:
   ids=b.index
   def mat(q):
    z=q[q.island_id.isin(ids)];i=ids.get_indexer(z.island_id)
    return csr_matrix((1/np.bincount(i)[i],(i,names.get_indexer(z.accepted_species))),shape=(len(ids),len(names)))
   A1=mat(L);A2=mat(R);M=A1-A2
   lc=A1.getnnz(axis=0);rc=A2.getnnz(axis=0)
   gid=pd.factorize(cov.loc[ids,'spatial_block'])[0]
   cnt.append([scope,comparison,panel,len(ids),len(set(gid)),sum(lc>0),sum(rc>0),lc.max()/len(ids) if len(ids) else np.nan])
   if len(ids)<20 or min(sum(lc>0),sum(rc>0))<3 or len(set(gid))<8:continue
   D=cov.loc[ids,cols];X=(D-D.mean())/D.std(ddof=0)
   X.columns=[*cols[:-1],'D'];X['D']=(D.iloc[:,-1]-D.iloc[:,-1].mean())/common
   X.insert(0,'const',1)
   for name in terms:
    if name in ['D_missing','D_few']: X[name]=X.D*X[name[2:]]
    elif name not in ['D','interaction']:X[name]=(b[name]-b[name].mean())/b[name].std(ddof=0)
   if 'interaction' in terms:X['interaction']=X.D*X.balance
   term=terms[0]
   X=X[[j for j in X if j!=term]+[term]].values
   if not np.isfinite(X).all() or np.linalg.matrix_rank(X)<X.shape[1]:continue
   h=np.linalg.pinv(X)[-1];w=100*M.T@h
   for nulltype in ['SC','guild']:
    ii=ii0 if nulltype=='SC' else pd.factorize(pd.MultiIndex.from_arrays([ii0,left.astype(int)-right.astype(int)]))[0]
    mu=(np.bincount(ii,weights=y)/np.bincount(ii))[ii]
    target=w@(y-mu)
    val,se,p=regression(X,gid,M@(y-mu))
    assert abs(val*100-target)<1e-7
    rng=np.random.default_rng(20261220)
    null=np.zeros(B);active=0
    for k in np.unique(ii[w!=0]):
     idx=np.where(ii==k)[0]
     if np.ptp(y[idx])==0:continue
     active+=1
     null+=(y[idx]-mu[idx])[rng.random((B,len(idx))).argsort(1)]@w[idx]
    if not active:continue
    pp=(1+(abs(null)>=abs(target)-1e-10).sum())/(B+1)
    loo=[]
    for mat0 in [A1,A2]:
     n=mat0.getnnz(axis=1);a=mat0@(y-mu)
     for j in np.where(mat0.getnnz(axis=0)>0)[0]:
      present=mat0[:,j].toarray().ravel()>0
      valid=n>present.astype(int)
      adj=(n*a-present*(y[j]-mu[j]))/np.maximum(n-present,1)
      resp=adj-A2@(y-mu) if mat0 is A1 else A1@(y-mu)-adj
      if valid.sum()>X.shape[1] and np.linalg.matrix_rank(X[valid])==X.shape[1]:
       loo.append(100*np.linalg.pinv(X[valid])[-1]@resp[valid])
    out.append([scope,comparison,panel,nulltype,term,len(ids),len(set(gid)),active,w@y,w@mu,target,pp,100*se,p,min(loo),max(loo)])
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
for a,file,cols0 in [(diagnostics,'guild_flow','scope group species islands records positive_species'),(cnt,'guild_support','scope comparison panel islands blocks left_species right_species max_left_presence'),(out,'guild_results','scope comparison panel reference term islands blocks active_strata observed expected excess perm_p spatial_se spatial_p delete_min delete_max')]:
 pd.DataFrame(a,columns=cols0.split()).to_csv(file+'.csv',index=False,float_format='%.8g')
