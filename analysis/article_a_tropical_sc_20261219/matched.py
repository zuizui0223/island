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
from effort_report import miss
from guilds import insects,keys
import json
u=insects()
u['focal']=u.bees+u.flies
u['total']=u.focal+u.other_records
u['logTotal']=np.log1p(u.total)
u['logOther']=np.log1p(u.other_records)
u['poor']=-np.log1p(u.focal)
u['balance']=np.log((u.flies+.5)/(u.bees+.5))
u['fit']=-cov.bombus_channel_state
for n in [10,50,100]:
 u['miss'+str(n)]=[miss(i,j,n) for i,j in zip(u.total,u.focal)]
for k in u.index:
 fam={int(t['name']):t['count'] for t in json.loads(Path('effort',k+'.json').read_text())['counts'].get('FAMILY_KEY',[])}
 if u.at[k,'focal']>=5:
  u.at[k,'poor_families']=-sum(1-miss(int(u.at[k,'focal']),fam.get(j,0),5) for j in keys|{6920})
assert sorted(zip(u.focal,u.other_records))==sorted(map(tuple,pd.read_csv('insect_counts.csv')[['focal','other']].values))
out=[];flow=[];support=[];tail=[]
traits=['self_compatibility','autonomous_selfing','actinomorphic_symmetry','shallow_open_tube']
regions=['northern_midlatitude','tropical','southern_extratropical']
common=cov.loc[cov.analysis_regime.isin(regions),cols[-1]].std(ddof=0)
labels=['A','R','T','RT','R-A','T-A','RT-A','R-T']
def analyze(scope,definition,depth):
 audit=pd.read_csv(base/('snapshot/chapter1_trait_state_audit_'+scope+'.csv.gz'))
 d=audit[audit.resolved_for_primary].pivot(index='accepted_species',columns='trait_name',values='canonical_signature')
 tab=pd.DataFrame(index=d.index)
 for key,trait in zip('CART',traits):
  spec=cfg['broad_outcomes'][trait]
  tab[key]=d[spec['trait_name']].map(lambda v:code(v,spec))
 rawT=d.tube_depth_class
 tab=tab.loc[tab.index.str.lower().isin(tips)&tab.index.isin(m.accepted_species.unique())]
 baseline=m[(m.source!='introduced')&m.island_id.isin(u.index)].merge(tab,left_on='accepted_species',right_index=True)
 baseline=baseline[baseline.C.eq(1)] if definition!='allCompatibility' else baseline.dropna(subset=['C'])
 if definition in ['ordinal','binary','nondeep','noSC_binary']:
  tab.loc[rawT.reindex(tab.index).eq('intermediate'),'T']={'ordinal':.5,'nondeep':1}.get(definition,0)
 if definition.startswith('noSC'):
  tab['C']=1
  baseline=m[(m.source!='introduced')&m.island_id.isin(u.index)].merge(tab.dropna(subset=['A']),left_on='accepted_species',right_index=True)
 elif definition!='allCompatibility':tab=tab[tab.C.eq(1)]
 tab=tab.dropna().sort_index()
 names=tab.index
 y=tab[['A','R','T']].values
 y=np.column_stack((y,y[:,1]*y[:,2]))
 y=np.column_stack((y,y[:,1:]-y[:,[0]],y[:,1]-y[:,2]))
 groups=[]
 for sp,c in zip(names,tab.C):
  v=ancestry(tips[sp.lower()],par)
  groups.append((max((k for k in v if v[k]<=depth),key=v.get),c))
 ix=pd.factorize(pd.MultiIndex.from_tuples(groups))[0]
 mu=np.column_stack([(np.bincount(ix,weights=a)/np.bincount(ix))[ix] for a in y.T])
 z=baseline[baseline.accepted_species.isin(names)]
 x=u.join(z.groupby('island_id').size().rename('n')).dropna(subset=['n'])
 x['few']=-np.log(x.n)
 x['gap']=1-x.n/baseline.groupby('island_id').size()
 key=[scope,definition,depth]
 flow.append(key+[len(names),len(x),z.accepted_species.nunique(),len(z),int((x.n==1).sum())])
 mats=[];info=[]
 def fit(panel,b,proxy,controls,inter=False):
  ids=b.index
  a=z[z.island_id.isin(ids)]
  gid=pd.factorize(cov.loc[ids,'spatial_block'])[0]
  support.append(key+[panel,len(ids),len(set(gid)),a.accepted_species.nunique(),len(a),int((b.n==1).sum())])
  if len(ids)<20 or len(set(gid))<8:return
  i=ids.get_indexer(a.island_id);j=names.get_indexer(a.accepted_species)
  M=csr_matrix((1/np.bincount(i)[i],(i,j)),shape=(len(ids),len(names)))
  assert np.allclose(M.sum(1),1)
  D=cov.loc[ids,cols];X=(D-D.mean())/D.std(ddof=0)
  X.columns=[*cols[:-1],'D'];X['D']=(D.iloc[:,-1]-D.iloc[:,-1].mean())/common
  X.insert(0,'const',1)
  for v in controls+[proxy]:
   X[v]=(b[v]-b[v].mean())/b[v].std(ddof=0)
  if inter:
   for v in controls+[proxy]:X['D_'+v]=X.D*X[v]
  X=X.values
  if not np.isfinite(X).all() or np.linalg.matrix_rank(X)<X.shape[1] or len(ids)<=X.shape[1]+3:return
  h=np.linalg.pinv(X)[-1]
  w=100*M.T@h;mats.append(w)
  resp=M@(y-mu);se=[];ps=[]
  for col in resp.T:
   v,s,p=regression(X,gid,col);se.append(100*s);ps.append(p)
  loo=[]
  for g in np.unique(gid):
   mask=gid!=g
   if np.linalg.matrix_rank(X[mask])==X.shape[1]:
    loo.append(100*np.linalg.pinv(X[mask])[-1]@resp[mask])
  info.append((panel,len(ids),len(set(gid)),a.accepted_species.nunique(),se,ps,np.min(loo,axis=0),np.max(loo,axis=0)))
 controls=['logTotal','few','gap']
 b=x[x.total>=10]
 fit('ten',b,'miss10',controls)
 fit('ten_unadjusted_traits',b,'miss10',['logTotal'])
 fit('ten_interaction',b,'miss10',controls,True)
 fit('ten_min3',b[b.n>=3],'miss10',controls)
 fit('ten_geo95',b[b.iou>=.95],'miss10',controls)
 for n in [10,50,100]:
  fit('fixed100_'+str(n),x[x.total>=100],'miss'+str(n),controls)
 for n in [50,100]:fit('draw'+str(n),x[x.total>=n],'miss'+str(n),controls)
 fit('count',x[x.other_records>=10],'poor',['logOther','few','gap'])
 fit('bee_balance',x[x.focal>0],'balance',['logOther','poor','few','gap'])
 fit('family5',x[x.focal>=5],'poor_families',['logOther','few','gap'])
 fit('climate',x,'fit',['few','gap'])
 W=np.array(mats).T
 rng=np.random.default_rng(20261220)
 null=np.zeros((B,len(info),len(labels)))
 active=np.zeros((len(info),len(labels)),int)
 for k in np.unique(ix[W.any(axis=1)]):
  ind=np.flatnonzero(ix==k);Y=(y-mu)[ind];w=W[ind]
  if not np.ptp(Y,axis=0).any():continue
  active+=np.outer(np.ptp(w,axis=0)>1e-10,np.ptp(Y,axis=0)>0)
  order=rng.random((B,len(ind))).argsort(axis=1)
  null+=np.einsum('bsk,sp->bpk',Y[order],w)
 obs=W.T@y;exp=W.T@mu;ex=obs-exp
 if key==['all','binary',20]:
  # Anonymous contrasts and multiplicities for a public randomization replay.
  from collections import Counter
  import json
  zdraws=Counter(tuple(round(float(x),8) for x in row) for row in null[:,0,[4,5,6]])
  Path('paired_null.json').write_text(json.dumps([[*z,n] for z,n in zdraws.items()],separators=(',',':'))+'\n')
 for j,(panel,N,G,S,se,ps,lo,hi) in enumerate(info):
  sd=null[:,j].std(0)
  valid=sd>1e-10
  idx=[k for k in [4,5,6] if valid[k]]
  maxstat=np.max(abs(null[:,j,idx]/sd[idx]),axis=1) if idx else None
  for l,label in enumerate(labels):
   count=(abs(null[:,j,l])>=abs(ex[j,l])-1e-9).sum()
   p=(1+count)/(1+B) if valid[l] else np.nan
   adj=(1+(maxstat>=abs(ex[j,l])/sd[l]-1e-9).sum())/(B+1) if l in idx else np.nan
   out.append(key+[panel,label,N,G,S,active[j,l],obs[j,l],exp[j,l],ex[j,l],sd[l],p,adj,se[l],ps[l],lo[l],hi[l]])
   if key==['all','binary',20] and panel=='ten':
    tail.append([label,int(count),B,np.quantile(abs(null[:,j,l]),.95)])
for scope in ['all','direct']:
 for definition,depth in [('strict',20),('ordinal',20),('strict',10),('strict',40),('allCompatibility',20),('binary',20),('nondeep',20),('binary',40),('binary',10),('strict',80),('noSC_binary',20),('noSC',20)]:analyze(scope,definition,depth)
for data,file,header in [(out,'matched','scope definition depth panel outcome islands blocks species variable_strata observed expected excess null_sd perm_p maxT_p se spatial_p block_min block_max'),(support,'matched_support','scope definition depth panel islands blocks species occurrences singletons'),(flow,'matched_flow','scope definition depth reference_species islands species occurrences singletons'),(tail,'matched_tails','outcome tail draws q95_abs')]:
 pd.DataFrame(data,columns=header.split()).to_csv(file+'.csv',index=False,float_format='%.10g')
