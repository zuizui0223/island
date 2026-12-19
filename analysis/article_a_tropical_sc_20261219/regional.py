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
def analyze(scope,tabs):
 C,A=tabs.values()
 d=m[m.accepted_species.isin(C.index)&m.accepted_species.str.lower().isin(tips)].copy()
 d['compat']=d.accepted_species.map(C)
 d['aut']=d.accepted_species.map(A)
 regions=['northern_midlatitude','tropical','southern_extratropical']
 common=cov.loc[cov.analysis_regime.isin(regions),cols[-1]].std(ddof=0)
 for target in ['SC','known','SC_coverage','exclude_flagged']:
  f=d[d.compat.eq(1)].copy() if target.startswith('SC') else d.copy()
  if target=='exclude_flagged':
   f=f[~(f.compat.eq(0)&f.aut.eq(1))].copy()
  f['y']=f.aut.notna().astype(float) if target=='SC_coverage' else f.aut
  f=f.dropna(subset=['y'])
  pool=f.drop_duplicates('accepted_species').sort_values('accepted_species')
  names=pd.Index(pool.accepted_species)
  y=pool.y.to_numpy(float)
  ancestors=[ancestry(tips[sp.lower()],par) for sp in names]
  for depth in ([20,10,40] if target=='SC' else [20]):
   groups=[(max((k for k in v if v[k]<=depth),key=v.get),c) for v,c in zip(ancestors,pool.compat)]
   ii=pd.factorize(pd.MultiIndex.from_tuples(groups))[0]
   mu=(np.bincount(ii,weights=y)/np.bincount(ii))[ii]
   rng=np.random.default_rng(20261219)
   mats=[]; info=[]
   for origin,q in [('noIntro',f[f.source!='introduced']),('broad',f),
                    ('range',f[f.source.isin(['native','compatible'])]),('native',f[f.source=='native'])]:
    for minimum in ([1,5,10] if origin=='noIntro' else [1]):
     index=q.groupby('island_id').size().loc[lambda a:a>=minimum].index
     for region,short in zip(regions+['northern_high_latitude'],'NTSH'):
      ids=index[cov.loc[index,'analysis_regime']==region]
      if len(ids)<30:continue
      sub=q[q.island_id.isin(ids)]
      i=ids.get_indexer(sub.island_id)
      M=csr_matrix((1/np.bincount(i)[i],(i,names.get_indexer(sub.accepted_species))),shape=(len(ids),len(names)))
      D=cov.loc[ids,cols];sd=D.iloc[:,-1].std(ddof=0)
      X=np.column_stack([np.ones(len(ids)),(D-D.mean())/D.std(ddof=0)])
      assert np.linalg.matrix_rank(X)==X.shape[1]
      gid=pd.factorize(cov.loc[ids,'spatial_block'])[0]
      h=M.T@np.linalg.pinv(X)[-1]
      value,se,p=regression(X,gid,M@(y-mu))
      assert abs(value-h@(y-mu))<1e-9
      mats.append(100*h*common/sd)
      info.append([scope,target,depth,origin,minimum,short,len(ids),sub.accepted_species.nunique(),gid.max()+1,sd,common,100*value,100*se,p])
      if target=='SC' and depth==20 and short=='S' and origin=='noIntro' and minimum==1:
       # Delete one block or species, retaining the full reference and distance scale.
       scores=M@(y-mu)
       def estimate(mask,response):
        return 100*common/sd*(np.linalg.pinv(X[mask])[-1]@response[mask])
       leave=[estimate(gid!=g,scores) for g in np.unique(gid)]
       counts=np.bincount(i)
       for typ in ['block','species','clade']:
        values=leave if typ=='block' else []
        if typ!='block':
         lookup=names.get_indexer(sub.accepted_species)
         lab=lookup if typ=='species' else ii[lookup]
         for g in np.unique(lab):
          keep=lab!=g
          den=np.bincount(i[keep],minlength=len(ids))
          num=np.bincount(i[keep],weights=(y-mu)[lookup[keep]],minlength=len(ids))
          values.append(estimate(den>0,num/np.maximum(den,1)))
        diagnostics.append([scope,typ,len(values),min(values),np.median(values),max(values)])
       small=counts<5
       X2=np.column_stack([X,small,X[:,-1]*small])
       assert np.linalg.matrix_rank(X2)==X2.shape[1]
       h2=M.T@np.linalg.pinv(X2)[-1]
       mats.append(100*h2*common/sd)
       v2,se2,p2=regression(X2,gid,scores)
       info.append([scope,target,depth,'sparse_minus_dense',minimum,short,len(ids),sub.accepted_species.nunique(),gid.max()+1,sd,common,100*v2,100*se2,p2])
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
   panels={}
   for j,row in enumerate(info):
    panels.setdefault(tuple(row[:5]),{})[row[5]]=j
    out.append(row+[obs[j],exp[j],ex[j],null[:,j].std(),pv(null[:,j],ex[j])])
   for key,idx in panels.items():
    if not all(x in idx for x in 'NTS'):continue
    pairs=['NT','NS','ST']
    L=np.array([idx[k[0]] for k in pairs]);R=np.array([idx[k[1]] for k in pairs])
    delta=ex[L]-ex[R]; draws=null[:,L]-null[:,R]
    scale=draws.std(axis=0)
    assert min(scale)>0
    maxima=np.max(np.abs(draws/scale),axis=1)
    omnibus=pv(maxima,np.abs(delta/scale).max())
    for k,pair in enumerate(pairs):
     cnt.append([*key,pair,obs[L[k]]-obs[R[k]],exp[L[k]]-exp[R[k]],delta[k],scale[k],
                 pv(draws[:,k],delta[k]),pv(maxima,delta[k]/scale[k]),omnibus])
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
keys='scope target depth origin minimum '
pd.DataFrame(out,columns=(keys+'region islands species blocks local_sd common_sd local_excess local_se spatial_p obs expected excess null_sd perm_p').split()).to_csv('regions.csv',index=False,float_format='%.10g')
pd.DataFrame(cnt,columns=(keys+'pair observed_diff expected_diff excess_diff null_sd perm_p maxT_p omnibus_p').split()).to_csv('contrasts.csv',index=False,float_format='%.10g')
pd.DataFrame(diagnostics,columns='scope deleted runs min median max'.split()).to_csv('deletion.csv',index=False)
