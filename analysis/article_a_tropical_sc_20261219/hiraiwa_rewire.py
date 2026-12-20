"""Same plant × season comparison using open Hiraiwa & Ushimaru 2024 pollen data."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,sys
from scipy.stats import t
P=Path(sys.argv[1] if len(sys.argv)>1 else 'hiraiwa')
for f,md5 in {'data_main.csv':'63415103b856323ff4d9c8ce4d3ab835','data_pollen.csv':'308d29e434afd392924300da7aa9db42','data_sp_plant.csv':'66eaacdc0af918fb181ebdfaf3dfec42','data_sp_pollinator.csv':'a044cffeb31b128c96d7f88dfd72c852','code.R':'de20726bd7899b2c1a0bcc66f1543a71'}.items():
 assert hashlib.md5((P/f).read_bytes()).hexdigest()==md5
m=pd.read_csv(P/'data_main.csv');p=pd.read_csv(P/'data_pollen.csv')
assert (len(m),len(p))==(40,572)
# Join source site-season community metrics using two independent reported z-scores.
p=p.merge(m[['site','season','TM_z','FG_Pla_z','dist','FRic','richness','FDQ','D','FEve']],left_on=['season','TM_z','FG_pla_z'],right_on=['season','TM_z','FG_Pla_z'],suffixes=('_p',''),how='left',validate='many_to_one')
assert len(p)==572 and p.site.notna().all()
key=p[['site_p','site']].drop_duplicates()
assert key.site_p.nunique()==key.site.nunique()==8 and len(key)==8
p['island']=p.dist.gt(0).astype(int)
assert p.groupby('site').island.nunique().eq(1).all()
cols=['pollen','pollen_z','tube','visit_z','TM_sp','FG_Pla_sp','TM_z','FG_pla_z','dist','FRic','richness','FDQ','D','FEve']
# Community predictors are repeated over flowers; sample count is retained, each species × site × season receives equal weight.
cell=p.groupby(['site','season','plant','island'],as_index=False)[cols].mean()
cell['n']=p.groupby(['site','season','plant','island']).size().values.copy()
cell['log_pollen']=np.log1p(cell.pollen)
cell['group']=cell.plant+'|'+cell.season.astype(str)
# Freeze mean tube depth independently of which outcomes complete.
dep=cell.groupby('plant').tube.mean()
cell['depth10']=(cell.plant.map(dep)-dep.mean())/10.
cell['ixdepth']=cell.island*cell.depth10
cell['logFRic']=np.log1p(cell.FRic)
for c in ['FDQ','FRic','richness','TM_sp','FG_Pla_sp','visit_z']:
 cell['z_'+c]=(cell[c]-cell[c].mean())/cell[c].std()
cell['TM_D']=cell.z_TM_sp*cell.depth10;cell['FG_D']=cell.z_FG_Pla_sp*cell.depth10;cell['visit_D']=cell.z_visit_z*cell.depth10
cell['FDQ_D']=cell.z_FDQ*cell.depth10;cell['rich_D']=cell.z_richness*cell.depth10
def roster(fields):
 d=cell.dropna(subset=fields).copy();return d[d.groupby('group').island.transform('nunique').eq(2)].copy()
all0=roster(['pollen_z','log_pollen'])
common=roster(['pollen_z','log_pollen','z_visit_z','z_TM_sp','z_FG_Pla_sp'])
print('matched',len(all0),all0.plant.nunique(),all0.group.nunique(),'complete',len(common),common.plant.nunique(),common.group.nunique())
out=[];supp=[]
def estimate(d,y,x,fe):
 a=d[[y,*x]].to_numpy(float,copy=True)
 # remove group intercept exactly; optional site fixed effects.
 g=pd.factorize(d.group)[0]
 a-=pd.DataFrame(a).groupby(g).transform('mean').values.copy()
 if fe=='group_site':
  z=pd.get_dummies(d.site,dtype=float).values.copy()
  z-=pd.DataFrame(z).groupby(g).transform('mean').values.copy()
  a-=z@np.linalg.pinv(z)@a
 Y=a[:,0];X=a[:,1:]
 if np.linalg.matrix_rank(X)!=len(x):return None
 H=np.linalg.pinv(X);b=H@Y
 e=Y-X@b;hj=1-np.einsum('ij,ji->i',X,H)
 # residualized HC3 leverage (within-stratum fixed effects are not assigned extra degrees of freedom).
 # Inference uses finite site-cluster, conservative cluster score sum; use CR1 scores without HC3 to avoid leverage singularity.
 score=H.T*e[:,None]
 Vs=[]
 for c in ['site','plant']:
  q=pd.DataFrame(score).groupby(d[c].to_numpy()).sum().values.copy()
  G=len(q);Vs.append(q.T@q*G/(G-1))
 return b,sum(Vs),np.linalg.cond(X),np.sqrt(np.mean(e**2))
def fit(tag,d,y,x,fe='group'):
 n=len(d);ret=estimate(d,y,x,fe);assert ret is not None,tag
 b,V,cond,rmse=ret;G=d.site.nunique();df=min(G,d.plant.nunique())-1
 se=np.sqrt(np.diag(V));crit=t.ppf(.975,df)
 # Drop each site or plant, reapply paired support rule. Report influence range, not independent tests.
 dels={'site':[],'plant':[]}
 for c in dels:
  for k in d[c].unique():
   a=d[d[c]!=k].copy();a=a[a.groupby('group').island.transform('nunique').eq(2)]
   if a.site.nunique()<4:continue
   f=estimate(a,y,x,fe)
   if f is not None:dels[c].append(f[0])
 for j,k in enumerate(x):
  out.append(dict(tag=tag,endpoint=y,term=k,estimate=b[j],lo=b[j]-crit*se[j],hi=b[j]+crit*se[j],p=2*t.sf(abs(b[j]/se[j]),df),drop_site_min=min(v[j] for v in dels['site']),drop_site_max=max(v[j] for v in dels['site']),drop_plant_min=min(v[j] for v in dels['plant']),drop_plant_max=max(v[j] for v in dels['plant'])))
 supp.append(dict(tag=tag,cells=n,flowers=int(d.n.sum()),plants=d.plant.nunique(),groups=d.group.nunique(),sites=G,island_sites=d[d.island.eq(1)].site.nunique(),mainland_sites=d[d.island.eq(0)].site.nunique(),fe=fe,df=df,condition=cond,rmse=rmse))
# Predeclare a paired primary pollen model and compare on common complete support.
base=['island','ixdepth']
fit('all_pollen',all0,'pollen_z',base)
fit('all_log_pollen',all0,'log_pollen',base)
for y in ['pollen_z','log_pollen','visit_z','TM_sp','FG_Pla_sp']:
 fit('common_'+y,common,y,base)
# Standardize both endpoints on identical complete cells before testing a direct slope contrast.
# This compares association strengths, not pollen per visit or causal mediation.
for endpoint in ['pollen_z','log_pollen']:
 common['pollen_minus_visit_'+endpoint]=(common[endpoint]-common[endpoint].mean())/common[endpoint].std()-(common.visit_z-common.visit_z.mean())/common.visit_z.std()
 fit('paired_'+endpoint+'_minus_visit',common,'pollen_minus_visit_'+endpoint,base)
# Actual pollen receipt association after accounting for visits, matching, and functional visitor breadth.
adj=['z_visit_z','z_TM_sp','z_FG_Pla_sp']
fit('common_pollen_visit',common,'pollen_z',base+['z_visit_z'])
fit('common_pollen_joint',common,'pollen_z',base+adj)
fit('common_pollen_depth_interactions',common,'pollen_z',base+adj+['visit_D','TM_D','FG_D'])
# Compare within-site/season changes in functional versus taxonomic diversity, conditional on same plant × season.
for y in ['pollen_z','visit_z','TM_sp','FG_Pla_sp']:
 fit('within_site_'+y,common,y,['z_FDQ','z_richness','FDQ_D','rich_D'],'group_site')
pd.DataFrame(supp).to_csv('hiraiwa_rewire_support.csv',index=False)
pd.DataFrame(out).to_csv('hiraiwa_rewire_results.csv',index=False)
print(pd.DataFrame(out).query("term in ['island','ixdepth','z_TM_sp','z_FG_Pla_sp','z_visit_z','FG_D','TM_D','FDQ_D','rich_D']")[['tag','term','estimate','lo','hi','p','drop_site_min','drop_site_max']].to_string(index=False))
