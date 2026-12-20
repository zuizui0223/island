"""Paired source losses and source-Bombus moderator, spatial + source overlap HC3."""
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import t
from pathlib import Path
REPLAY={}

def model(z,Y,Q,W,labels,terms,tag):
 X=np.column_stack([np.ones(len(z)),W,Q]); keep=np.std(X,axis=0)>1e-10;keep[0]=True
 X=X[:,keep];q=Q.shape[1]
 if len(z)<25 or z.block.nunique()<8 or not keep[-q:].all() or np.linalg.matrix_rank(X)<X.shape[1] or len(z)<=X.shape[1]+10:return []
 H=np.linalg.pinv(X);b=H@Y;lev=1-np.einsum('ij,ji->i',X,H)
 if lev.min()<1e-7:return []
 d=np.clip(cdist(z[['x','y','z']],z[['x','y','z']])*6371.0088/2000,0,1)
 K=(np.equal.outer(z.block.to_numpy(),z.block.to_numpy())+(np.arccos(d)-d*np.sqrt(1-d*d))*2/np.pi)/2
 e=(Y-X@b)/lev[:,None];df=z.block.nunique()-1;out=[]
 REPLAY[tag]=dict(A=(X.T@X).tolist(),B=(X.T@Y).tolist(),V=[((X.T*e[:,j])@K@(X.T*e[:,j]).T).tolist() for j in range(Y.shape[1])],labels=labels,terms=terms,n=len(z),df=df)
 for j,l in enumerate(labels):
  V=(H[-q:]*e[:,j])@K@(H[-q:]*e[:,j]).T
  for i,k in enumerate(terms):
   beta=b[-q+i,j];se=np.sqrt(max(V[i,i],0));cv=t.ppf(.975,df)
   out.append(dict(tag=tag,endpoint=l,term=k,n=len(z),blocks=df+1,beta=beta,se=se,lo=beta-cv*se,hi=beta+cv*se,p=2*t.sf(abs(beta)/se,df) if se>0 else np.nan))
 return out
def scale(x):
 x=np.asarray(x,float);return (x-x.mean(0))/np.where(x.std(0)>1e-10,x.std(0),1)
def covars(z):
 return scale(z[['log_area','climate_pc1','climate_pc2','climate_pc3','climate_pc4']])
def local():
 from scipy.sparse import csr_matrix
 from wp import tree,ancestry
 p=pd.read_csv('private_h4_bombus_panel.csv');cv=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
 p=p.join(cv[['log_distance_to_continent_km','log_island_area_km2','spatial_block','climate_pc1','climate_pc2','climate_pc3','climate_pc4']],on='id').rename(columns={'log_island_area_km2':'log_area','spatial_block':'block','log_distance_to_continent_km':'log_dist'})
 raw=pd.read_csv('work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz');raw=raw[raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
 a=pd.read_csv('work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');a=a[a.resolved_for_primary]
 tips,par=tree('WP')
 defs=[('shallow','tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('radial','floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('plain','flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'})]
 for l,trait,pos,neg in defs:
  def code(x):
   u=set(x.split('|'));return 1. if u<=pos else 0. if u<=neg else np.nan
  s=a[a.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(code).dropna();s=s[s.index.str.lower().isin(tips)&s.index.isin(raw.accepted_species)].sort_index()
  def clade(sp):
   an=ancestry(tips[sp.lower()],par);return max((j for j in an if an[j]<=20),key=an.get)
  group=pd.factorize(np.array([clade(sp) for sp in s.index]))[0]
  res=s-(np.bincount(group,weights=s)/np.bincount(group))[group]
  h=raw[raw.accepted_species.isin(s.index)].copy();h['res']=h.accepted_species.map(res)
  stats=h.groupby('island_id').res.agg(['mean','size']);p[l]=p.id.map(stats['mean'])*100;p[l+'_n']=p.id.map(stats['size'])
 p['source_share']=p.mainland_bombus/p.mainland_apidae
 p['B_loss']=np.log2(1+p.mainland_bombus)-np.log2(1+p.island_bombus)
 p['O_loss']=np.log2(1+p.mainland_apidae-p.mainland_bombus)-np.log2(1+p.island_apidae-p.island_bombus)
 p['other_main']=p.mainland_apidae-p.mainland_bombus
 out=[];support=[]
 for reg,z in p.groupby('region'):
  support.append(dict(region=reg,n=len(z),source_present=int(z.source_bombus.sum()),island_recorded=int(z.island_recorded.sum()),source_mean=z.mainland_bombus.mean(),island_mean=z.island_bombus.mean()))
 for group in ['N','T','NT']:
  z=p[p.region.isin({'N':['northern_midlatitude'],'T':['tropical'],'NT':['northern_midlatitude','tropical']}[group])].dropna(subset=['block','log_dist','log_area','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
  u=z[(z.mainland_bombus>=1)&(z.other_main>=1)]
  Q=scale(u[['log_dist']]);W=np.column_stack([covars(u),scale(np.log1p(u[['mainland_bombus','other_main','draw','main_rec','isl_rec']]))])
  if group=='NT':W=np.column_stack([W,u.region.eq('tropical')])
  out+=model(u,np.column_stack([u.B_loss,u.O_loss,u.B_loss-u.O_loss]),Q,W,['Bombus_loss','other_Apidae_loss','difference'],['isolation'],'paired_'+group)
  u=z.dropna(subset=[l for l,_,_,_ in defs]);u=u[(u[[l+'_n' for l,_,_,_ in defs]]>=3).all(axis=1)]
  D=scale(u.log_dist);B=scale(u.source_share);Q=(D*B)[:,None]
  W=np.column_stack([covars(u),D,B,scale(np.log1p(u[['mainland_apidae','draw','main_rec','isl_rec']+[l+'_n' for l,_,_,_ in defs]]))])
  if group=='NT':
   T=u.region.eq('tropical').to_numpy(float);W=np.column_stack([W,T,T*D,T*B])
  out+=model(u,u[[l for l,_,_,_ in defs]].to_numpy(),Q,W,[l for l,_,_,_ in defs],['isolation_x_source_Bombus_share'],'moderator_'+group)
 pd.DataFrame(support).to_csv('h4_bombus_support.csv',index=False);pd.DataFrame(out).to_csv('h4_bombus_results.csv',index=False)
 import json
 Path('h4_bombus_aggregate.json').write_text(json.dumps(REPLAY,separators=(',',':')))
 print(pd.DataFrame(support).to_string(index=False));print(pd.DataFrame(out).to_string(index=False))
if __name__=='__main__':local()
