"""Trait-specific potential visitor-channel replacement, empirical mainland interaction partners.
No observed island flora used to build predictors; direct visitor evidence, not pollen effectiveness.
"""
import pandas as pd,numpy as np,json,sys,hashlib
from pathlib import Path
from wp import tree,ancestry
from h4_guild_retention import rare
from h4_dispersal_fit import scale
from scipy.spatial.distance import cdist
from scipy.stats import t
FAC=Path('/tmp/h4_retention/h4_guild_retention_facets.json')
g=['Bombus','butterfly','nectar_bird']
p=pd.read_csv('h4_guild_retention_polygons.csv.gz')
rec=json.loads(FAC.read_text())['rows'];lookup={(r['id'],r['side'],r['guild']):r for r in rec}
rows=[]
for a in p.itertuples():
 ss=[[lookup[a.id,s,k] for k in g] for s in ['mainland','island']]
 if not all(r['ok'] for s in ss for r in s):continue
 M,I=[sum(sum(r['species'].values()) for r in s) for s in ss];n=min(M,I)
 if n<10:continue
 d={'id':a.id,'effort':n}
 for j,k in enumerate(g):
  S,J=[s[j]['species'] for s in ss];s,i,sh,ga=rare(S,J,M,I,n)
  d[k+'_source']=s;d[k+'_retained']=sh
 rows.append(d)
z=p.drop(columns=['island','mainland']).merge(pd.DataFrame(rows),on='id');z=z[z.region.isin(['northern_midlatitude','tropical'])].copy()
r=pd.read_csv('private_functional_network_all.csv.gz');r=r[(r.land=='mainland')&r.resolved&((r.dataset=='WOL')|r.broad)].copy()
r['guild']=np.select([r.visitor.str.startswith('bombus ',na=False),r.family.isin(['hesperiidae','papilionidae','pieridae','lycaenidae','riodinidae','nymphalidae']),r.family.isin(['trochilidae','nectariniidae','meliphagidae'])],g,'other')
nm=pd.read_csv('private_mainland_name_map.csv.gz').set_index('name').accepted
r['species']=r.plant.map(nm)
r=r.dropna(subset=['species'])
r=r[['species','study','site','visitor','guild']].drop_duplicates()
counts=r.groupby(['species','study','site','guild']).visitor.nunique().unstack(fill_value=0).reindex(columns=g+['other'],fill_value=0)
counts['coverage']=counts[g].sum(axis=1)/counts.sum(axis=1)
# Seven joint guild masks, use observed site-specific sets, not union across studies.
for j,k in enumerate(g):counts[k+'_present']=counts[k].gt(0)
counts['mask']=sum((2**j)*counts[k+'_present'].astype(int) for j,k in enumerate(g))
regions=pd.read_csv('private_backup_regions.csv.gz').query('radius==1000')
check=pd.read_csv('private_mainland_checklist.csv.gz')
by={k:set(v.species) for k,v in check.groupby('area_code_l3')}
pools={k:set.union(*(by[c] for c in v.tdwg if c in by)) for k,v in regions.groupby('id') if any(c in by for c in v.tdwg)}
raw=pd.read_csv('work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz')
raw=raw[raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
traits=pd.read_csv('work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');traits=traits[traits.resolved_for_primary]
tips,par=tree('WP')
defs=[('shallow','tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('radial','floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('plain','flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'})]
states={};outcomes={}
for l,trait,pos,neg in defs:
 def code(x):
  u=set(x.split('|'));return 1. if u<=pos else 0. if u<=neg else np.nan
 v=traits[traits.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(code).dropna();v=v[v.index.str.lower().isin(tips)].sort_index()
 states[l]=pd.Series(v.values,index=v.index.str.lower())
 vv=v[v.index.isin(raw.accepted_species)]
 def clade(sp):
  an=ancestry(tips[sp.lower()],par);return max((j for j in an if an[j]<=20),key=an.get)
 group=pd.factorize(np.array([clade(sp) for sp in vv.index]))[0]
 residual=vv-(np.bincount(group,weights=vv)/np.bincount(group))[group]
 h=raw[raw.accepted_species.isin(residual.index)].copy();h['res']=h.accepted_species.map(residual)
 st=h.groupby('island_id').res.agg(['mean','size']);z[l]=z.id.map(st['mean'])*100;z[l+'_n']=z.id.map(st['size'])
# profiles are weighted equally across sites then studies, separately for each plant;
# include bird-only / butterfly-only plants and do not require observed Bombus.
masks=np.array([[(m>>j)&1 for j in range(3)] for m in range(1,8)])
def profiles(cut):
 h=counts[(counts['mask']>0)&(counts.coverage>=cut)].copy()
 for m in range(1,8):h[str(m)]=h['mask'].eq(m).astype(float)
 h=h.reset_index().groupby(['species','study'])[[str(m) for m in range(1,8)]].mean().groupby('species').mean()
 return h
def makepanel(cut,minstate,eff):
 h=profiles(cut);out=[]
 for a in z[z.effort>=eff].itertuples():
  pool=pools.get(a.id,set());v=h.loc[h.index.isin(pool)]
  if len(v)<2*minstate:continue
  S=np.array([getattr(a,k+'_source') for k in g]);J=np.array([getattr(a,k+'_retained') for k in g]);A=np.minimum(1,S);R=np.divide(A*J,S,out=np.zeros(3),where=S>0);R=np.clip(R,0,A)
  # Independence of guild opportunities is a stated scenario, not a measured probability.
  avail=1-np.prod(1-masks*A,axis=1);ret=1-np.prod(1-masks*R,axis=1)
  # Single-guild opportunity for uniformly selected observed guild. Compare to any-guild opportunity.
  av1=(masks@A)/masks.sum(1);re1=(masks@R)/masks.sum(1)
  D=v.to_numpy();loss=D@(avail-ret);single=D@(av1-re1);gain=D@(ret-re1);bnd=D@(np.max(masks*A,axis=1)-np.max(masks*R,axis=1))
  for l,s in states.items():
   y=s.reindex(v.index);P=y.eq(1).to_numpy();N=y.eq(0).to_numpy()
   if min(P.sum(),N.sum())<minstate:continue
   if not np.isfinite(getattr(a,l)) or getattr(a,l+'_n')<3:continue
   # positive value = greater expected loss of negative trait state than positive
   avg=lambda w:float(w[N].mean()-w[P].mean())
   out.append(dict(id=a.id,trait=l,loss_adv=avg(loss),single_adv=avg(single),backup_adv=avg(loss)-avg(single),retained_extra_adv=-avg(gain),lower_adv=avg(bnd),n_pos=int(P.sum()),n_neg=int(N.sum()),pool_n=len(pool),assessed=len(v),coverage=len(v)/len(pool),source_total=S.sum(),source_bombus=S[0]/max(S.sum(),1e-8),source_bird=S[2]/max(S.sum(),1e-8)))
 return pd.DataFrame(out).merge(z,on='id') if out else pd.DataFrame()
def mat(u,which):
 y=np.array(u[which])[:,None];d=scale(np.log1p(u.distance));T=u.region.eq('tropical').to_numpy(float)
 W=scale(np.column_stack([np.log1p(u.area),u[['climate_pc1','climate_pc2','climate_pc3','climate_pc4']],np.log1p(u[['effort',which+'_n','n_pos','n_neg','pool_n','source_total']]),u[['source_bombus','source_bird']]]))
 B=np.column_stack([np.ones(len(u)),d,T,d*T,W])
 names=['intercept','isolation','tropical','isolation_x_tropical']+[f'control{i}' for i in range(W.shape[1])]
 xlist=[(np.column_stack([B,scale(u[['single_adv']])]),names+['single_adv']),(np.column_stack([B,scale(u[['single_adv','backup_adv']])]),names+['single_adv','backup_adv']),(np.column_stack([B,scale(u[['loss_adv']])]),names+['loss_adv']),(np.column_stack([B,scale(u[['lower_adv']])]),names+['lower_adv'])]
 dist=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1);K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi)/2
 out=[]
 for X,ns in xlist:
  if len(u)<=X.shape[1]+10 or np.linalg.matrix_rank(X)<X.shape[1]:return None
  H=np.linalg.pinv(X);b=H@y;res=y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
  if lev.min()<1e-7:return None
  score=X.T*(res[:,0]/lev);V=score@K@score.T
  out.append(dict(names=ns,A=(X.T@X).tolist(),B=(X.T@y).tolist(),V=V.tolist(),YTY=float((y.T@y)[0,0])))
 return dict(n=len(u),north=int((T==0).sum()),tropical=int(T.sum()),blocks=u.block.nunique(),models=out)
runs={};supp=[]
for cut,minstate,eff in [(0,3,30),(.5,3,30),(0,5,30),(0,3,10),(0,3,60)]:
 panel=makepanel(cut,minstate,eff);tag=f'coverage{cut}_state{minstate}_effort{eff}'
 if panel.empty:continue
 for l in states:
  u=panel[panel.trait==l].dropna(subset=['block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
  for reg,w in u.groupby('region'):
   supp.append(dict(tag=tag,trait=l,region=reg,n=len(w),median_pos=w.n_pos.median(),median_neg=w.n_neg.median(),median_pool_coverage=w.coverage.median(),loss_adv=w.loss_adv.mean(),backup_adv=w.backup_adv.mean()))
  if len(u)<35 or u.block.nunique()<8 or u.region.nunique()!=2 or u.region.value_counts().min()<8:continue
  m=mat(u,l)
  if m:runs[tag+'_'+l]=m
 print(tag,len(panel),panel.groupby(['trait','region']).size().to_dict(),flush=True)
pd.DataFrame(supp).to_csv('h4_functional_substitution_support.csv',index=False)
Path('h4_functional_substitution_aggregate.json').write_text(json.dumps(dict(facet_sha256=hashlib.sha256(FAC.read_bytes()).hexdigest(),runs=runs),separators=(',',':')))
print('models',list(runs),flush=True)
