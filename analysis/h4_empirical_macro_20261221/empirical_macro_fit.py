"""Exact-species macroecological bridge using independent pollinator-exclusion measurements.
Exports only aggregate effects, never private flora or species-level joined rows."""
import argparse, json
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import t as student_t
p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--panel',default='h4_sixguild_panel.csv');p.add_argument('--mapping',default='source_codes.csv');p.add_argument('--rodger',required=True);p.add_argument('--out',required=True);a=p.parse_args()
root=Path(a.archive); path=root/'work/traitwise'
def norm(s):return s.str.replace('_',' ',regex=False).str.strip().str.lower()
r=pd.read_csv(a.rodger,encoding='latin1');r=r[r.alien.eq('native')].copy();r['sp']=norm(r['genus.species'])
r['dep']=pd.to_numeric(r['pc.comb.r'],errors='coerce');r['breadth']=pd.to_numeric(r['number.poll.groups.8.cats'],errors='coerce')
r.loc[~r.breadth.between(1,8),'breadth']=np.nan
r['specialized']=r['flower.specialised'].map({'s':1.,'g':0.})
r['high_dep']=r.dep.ge(.8).where(r.dep.notna()).astype(float)
f=pd.read_csv(path/'source/fixed/canonical/input/chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status']);f=f[f.origin_status.eq('native')].copy();f['sp']=norm(f.accepted_species)
f=f[['island_id','sp']].drop_duplicates()
native=pd.read_csv(path/'wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz',usecols=['accepted_species','native_l3_codes']).dropna();native['sp']=norm(native.accepted_species);native['code']=native.native_l3_codes.str.split('|');native=native.explode('code');by={k:set(x.sp) for k,x in native.groupby('code')}
z=pd.read_csv(a.panel).merge(pd.read_csv(a.mapping),on='id',validate='one_to_one');z=z[z.region.isin(['northern_midlatitude','tropical'])]
flora={k:set(g.sp) for k,g in f.groupby('island_id')}; results=[]; coverage=[]
def scale(v):return (v-v.mean())/v.std(ddof=0)
for name,measurement in [('all',r),('no_glopl',r[r['source.dataset'].ne('glopl')])]:
 # balance by study before species; no pooling of repeated field rows as independent
 s=measurement.groupby(['sp','study'])[['dep','breadth','specialized','high_dep']].mean().groupby('sp').mean()
 for metric in s.columns:
  t=s[metric].dropna(); vals=[]
  for row in z.itertuples():
   obs=flora.get(row.id,set()); source=set().union(*(by.get(k,set()) for k in row.codes.split('|')))
   src=t[t.index.isin(source)]; seen=t[t.index.isin(obs)]
   vals.append(dict(id=row.id,n=len(seen),source_n=len(src),response=seen.mean(),source=src.mean()))
  d=z.merge(pd.DataFrame(vals),on='id')
  coverage.append(dict(dataset=name,metric=metric,matched_species=int(t.index.isin(f.sp.unique()).sum()),species=int(len(t)),islands_5=int((d.n>=5).sum()),islands_10=int((d.n>=10).sum()),islands_20=int((d.n>=20).sum())))
  for cut in [5,10,20]:
   u=d[(d.n>=cut)&(d.source_n>=cut)&(d.effort>=30)].dropna(subset=['response','source','climate_pc1','climate_pc2','climate_pc3','climate_pc4']).copy()
   N=len(u)
   if N<30 or u.region.value_counts().size<2 or u.region.value_counts().min()<8: continue
   x=pd.DataFrame({'isolation':scale(u.log_dist),'tropical':u.region.eq('tropical').astype(float),'source':scale(u.source),'area':scale(u.log_area),'effort':scale(np.log1p(u.effort)),'matched_n':scale(np.log1p(u.n)),'source_n':scale(np.log1p(u.source_n))})
   x['isolation_x_tropical']=x.isolation*x.tropical
   for j in range(1,5):x[f'climate{j}']=scale(u[f'climate_pc{j}'])
   x.insert(0,"const",1.)
   if np.linalg.matrix_rank(x)!=x.shape[1]:continue
   y=u.response
   X=x.to_numpy();Y=y.to_numpy();B=np.linalg.pinv(X);b=B@Y;e=Y-X@b
   groups=u.block.to_numpy();G=len(set(groups));k=X.shape[1]
   if G<6:continue
   scores=np.stack([X[groups==g].T@e[groups==g] for g in set(groups)])
   cov=np.linalg.pinv(X.T@X)@scores.T@scores@np.linalg.pinv(X.T@X)*(G/(G-1))*((N-1)/(N-k));se=np.sqrt(np.maximum(0,np.diag(cov)));q=student_t.ppf(.975,G-1)
   for term in ['isolation','isolation_x_tropical']:
    j=x.columns.get_loc(term)
    results.append(dict(dataset=name,metric=metric,cut=cut,n=N,trop=int(u.region.eq('tropical').sum()),blocks=G,term=term,beta=float(b[j]),low=float(b[j]-q*se[j]),high=float(b[j]+q*se[j]),p=float(2*student_t.sf(abs(b[j]/se[j]),G-1))))
out=Path(a.out);out.mkdir(exist_ok=True)
pd.DataFrame(coverage).to_csv(out/'coverage.csv',index=False);pd.DataFrame(results).to_csv(out/'effects.csv',index=False)
print(pd.DataFrame(coverage).to_string(index=False)); print(pd.DataFrame(results).to_string(index=False))
