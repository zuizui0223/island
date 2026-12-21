"""Global descriptive test: island composition of experimentally measured pollinator
dependence and observed functional group breadth. Within-family species-label null
preserves shared-species structure across islands. Not a guild-removal test."""
import argparse
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t as student_t
p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--rodger',required=True);p.add_argument('--out',required=True);a=p.parse_args()
root=Path(a.archive);q=root/'work/traitwise/source';out=Path(a.out);out.mkdir(exist_ok=True)
r=pd.read_csv(a.rodger,encoding='latin1');r=r[r.alien.eq('native')].copy();r['sp']=r['genus.species'].str.replace('_',' ').str.strip().str.lower();r['dep']=r['pc.comb.r'];r['breadth']=r['number.poll.groups.8.cats'].where(r['number.poll.groups.8.cats'].between(1,8))
f=pd.read_csv(q/'fixed/canonical/input/chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status']);f['sp']=f.accepted_species.str.lower()
c=pd.read_csv(q/'fixed/isolation/covariates/full_analysis_covariates.csv').merge(pd.read_csv(root/'results/geography_20260924/gshhg_spherical_distances_all.csv'),on='island_id')
excluded=pd.read_csv(root/'results/geography_20260924/corrected_universe_exclusion.csv');c=c[~c.island_id.isin(excluded.island_id)]
c=c[c.area_km2.ge(20)&c.spherical_coast_distance_km.ge(0)].dropna(subset=['climate_pc1','climate_pc2','climate_pc3','climate_pc4','spatial_block']);c['region']=np.select([c.island_latitude.abs()<=23.5,c.island_latitude.between(23.5,66.5)],['tropical','north'],'other');c=c[c.region.ne('other')]
c['logdist']=np.log1p(c.spherical_coast_distance_km)
rng=np.random.default_rng(20261221)
def scale(v):return (v-v.mean())/v.std(ddof=0)
rows=[];coverage=[]
for dataset,rr in [('all',r),('no_glopl',r[r['source.dataset'].ne('glopl')])]:
 for metric in ['dep','breadth']:
  t=rr.groupby(['sp','study'])[metric].mean().groupby('sp').mean().dropna();family=rr.groupby('sp')['TPL.family'].first().reindex(t.index).fillna('UNKNOWN')
  for status in ['native','nonintroduced']:
   ff=f[f.origin_status.eq('native') if status=='native' else f.origin_status.ne('introduced')][['island_id','sp']].drop_duplicates()
   ff=ff[ff.sp.isin(t.index)&ff.island_id.isin(c.island_id)];nn=ff.groupby('island_id').size()
   for cut in [5,10,20]:
    u=c[c.island_id.isin(nn[nn>=cut].index)].copy();u['n']=u.island_id.map(nn)
    N=len(u);T=int(u.region.eq('tropical').sum());G=u.spatial_block.nunique();coverage.append(dict(dataset=dataset,metric=metric,status=status,cut=cut,n=N,tropical=T,blocks=G))
    if N<30 or min(T,N-T)<8 or G<8:continue
    x=pd.DataFrame({'const':np.ones(N),'isolation':scale(u.logdist).to_numpy(),'tropical':u.region.eq('tropical').astype(float).to_numpy(),'area':scale(u.log_island_area_km2).to_numpy(),'n':scale(np.log1p(u.n)).to_numpy()});x['interaction']=x.isolation*x.tropical
    for i in range(1,5):x[f'climate{i}']=scale(u[f'climate_pc{i}']).to_numpy()
    X=x.to_numpy();k=X.shape[1]
    if np.linalg.matrix_rank(X)!=k:continue
    # Fixed observed incidence and trait coverage; permute measured values within family.
    names=sorted(set(ff[ff.island_id.isin(u.island_id)].sp));tt=t.loc[names];families=family.loc[names];m=ff[ff.island_id.isin(u.island_id)]
    ii=u.island_id.reset_index(drop=True); im={v:i for i,v in enumerate(ii)};jm={v:j for j,v in enumerate(names)}
    W=np.zeros((N,len(names)));W[m.island_id.map(im),m.sp.map(jm)]=1;W/=W.sum(axis=1,keepdims=True)
    B=np.linalg.pinv(X);y=W@tt.to_numpy();b=B@y;e=y-X@b;gr=u.spatial_block.to_numpy();scores=np.stack([X[gr==g].T@e[gr==g] for g in set(gr)]);Q=np.linalg.pinv(X.T@X);V=Q@scores.T@scores@Q*(G/(G-1))*((N-1)/(N-k));se=np.sqrt(np.maximum(0,np.diag(V)));crit=student_t.ppf(.975,G-1)
    C=B@W; vv=tt.to_numpy();P=np.repeat(vv[:,None],999,axis=1)
    for fam in sorted(set(families)):
     ix=np.flatnonzero(families.to_numpy()==fam)
     if len(ix)>1:
      P[ix]=vv[ix][np.argsort(rng.random((len(ix),999)),axis=0)]
    bp=C@P
    for term in ['isolation','interaction']:
     j=x.columns.get_loc(term);pv=(1+np.sum(np.abs(bp[j]-bp[j].mean())>=abs(b[j]-bp[j].mean())))/1000
     rows.append(dict(dataset=dataset,metric=metric,status=status,cut=cut,n=N,tropical=T,blocks=G,species=len(names),term=term,beta=b[j],low=b[j]-crit*se[j],high=b[j]+crit*se[j],p_family_null=pv))
pd.DataFrame(coverage).to_csv(out/'global_coverage.csv',index=False);pd.DataFrame(rows).to_csv(out/'global_effects.csv',index=False)
print(pd.DataFrame(rows).query("status=='native' and cut==5").to_string(index=False))
