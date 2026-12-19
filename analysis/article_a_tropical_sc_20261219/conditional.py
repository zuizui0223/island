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
def analyze(scope,tabs):
 C,A=tabs.values()
 d=m[m.accepted_species.isin(C.index)&m.accepted_species.str.lower().isin(tips)].copy()
 d['compat']=d.accepted_species.map(C)
 d['aut']=d.accepted_species.map(A)
 tropical=cov.index[cov.analysis_regime=='tropical']
 for target in ['known','SC','SI','SC_coverage','exclude_flagged']:
  if target=='SI' and scope=='direct':
   flagged=d.loc[d.island_id.isin(tropical)&d.compat.eq(0)&d.aut.eq(1),'accepted_species'].unique()
   ledger=pd.read_csv(base/'snapshot/chapter1_trait_ledger_direct_only.csv.gz')
   ledger=ledger[ledger.accepted_species.isin(flagged)&ledger.trait_name.isin(['self_incompatibility','autonomous_selfing_capacity'])]
   ledger.groupby(['trait_name','normalized_value','source_groups']).accepted_species.nunique().rename('species').to_csv('flags.csv')
  f=d if target in ('known','exclude_flagged') else d[d.compat.eq(float(target!='SI'))]
  if target=='exclude_flagged':
   f=f[~(f.compat.eq(0)&f.aut.eq(1))]
  f=f.copy()
  f['y']=f.aut.notna().astype(float) if target=='SC_coverage' else f.aut
  f=f.dropna(subset=['y'])
  z=f[f.island_id.isin(tropical)]
  cnt.append([scope,target,len(z),z.island_id.nunique(),z.accepted_species.nunique(),z.loc[z.y==1,'accepted_species'].nunique(),(z.source=='introduced').sum(),(z.source=='unknown').sum()])
  for ref,depth in [('world',20),('tropics',20),('world',10),('world',40)]:
   rng=np.random.default_rng(20261219)
   pool=(f if ref=='world' else z).drop_duplicates('accepted_species').sort_values('accepted_species')
   names=pd.Index(pool.accepted_species)
   y=pool.y.to_numpy(float)
   groups=[]
   for sp,c in zip(names,pool.compat):
    v=ancestry(tips[sp.lower()],par)
    groups.append((max((k for k in v if v[k]<=depth),key=v.get),c))
   ii=pd.factorize(pd.MultiIndex.from_tuples(groups))[0]
   mu=(np.bincount(ii,weights=y)/np.bincount(ii))[ii]
   mats=[];info=[]
   for origin,q in [('noIntro',z[z.source!='introduced']),('range',z[z.source.isin(['native','compatible'])]),('native',z[z.source=='native'])]:
    for minimum in ([1,5,10] if origin=='noIntro' else [1]):
     index=q.groupby('island_id').size().loc[lambda a:a>=minimum].index
     if len(index)<30:continue
     D=cov.loc[index,cols];X=np.column_stack([np.ones(len(index)),(D-D.mean())/D.std(ddof=0)])
     gid=pd.factorize(cov.loc[index,'spatial_block'])[0]
     w=np.linalg.pinv(X)[-1]
     def matrix(b):
      b=b[b.island_id.isin(index)]
      i=index.get_indexer(b.island_id)
      return csr_matrix((1/np.bincount(i)[i],(i,names.get_indexer(b.accepted_species))),shape=(len(index),len(names)))
     M=matrix(q);F=matrix(z)
     for label,T in [('filtered',M),('broad',F),('change',M-F)]:
      h=T.T@w;value,se,p=regression(X,gid,T@(y-mu))
      contrib=h*(y-mu)
      mats.append(h)
      info.append([scope,target,ref,depth,origin,minimum,label,len(index),gid.max()+1,T.getnnz(axis=0).astype(bool).sum(),100*h@y,100*h@mu,100*value,100*se,p,100*abs(contrib).max(),np.unique(ii[contrib!=0]).size])
   if not info:continue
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
   for j,row in enumerate(info):
    assert abs(row[10]-row[11]-row[12])<1e-8
    out.append(row+[(1+(abs(100*null[:,j])>=abs(row[12])-1e-10).sum())/(B+1),100*null[:,j].std()])
for scope in ['all','direct']:
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 audit=audit[audit.resolved_for_primary.eq(True)]
 tabs={}
 for trait in ['self_compatibility','autonomous_selfing']:
  s=cfg['broad_outcomes'][trait]
  tab=audit[audit.trait_name==s['trait_name']].drop_duplicates('accepted_species').set_index('accepted_species').canonical_signature.map(lambda v:code(v,s)).dropna()
  tabs[trait]=tab
 analyze(scope,tabs)
pd.DataFrame(cnt,columns='scope target records islands species positive_species introduced unknown'.split()).to_csv('sample.csv',index=False)
pd.DataFrame(out,columns='scope target ref depth origin minimum contrast islands blocks species obs expected excess se spatial_p max_abs_species_pp active_clades perm_p null_sd'.split()).to_csv('conditional.csv',index=False,float_format='%.8g')
