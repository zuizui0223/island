"""Construct measured, endpoint-specific source modifiers; never score unobserved taxa zero."""
import pandas as pd,numpy as np,re,zipfile
from pathlib import Path
rng=np.random.default_rng(20261220)
N=500
names=pd.read_csv('private_mainland_name_map.csv.gz').set_index('name').accepted
r=pd.read_csv('private_mainland_checklist.csv.gz')
regions=pd.read_csv('private_mainland_regions.csv')
ids=np.load('private_detect.npz')['ids']
by={k:set(g.species) for k,g in r.groupby('area_code_l3')}
pools={i:set.union(*(by[j] for j in regions.loc[regions.id.eq(i),'tdwg'] if j in by)) for i in ids}
totals=np.array([len(pools[i]) for i in ids])
species_rows=[];coverage=[];features={}
def pack(tag,data):
    matched={}
    for species,arr in data.items():
        name=names.get(species.lower())
        species_rows.append(dict(score=tag,species=species,accepted=name,mean=arr.mean(),lo=np.quantile(arr,.025),hi=np.quantile(arr,.975)))
        if pd.notna(name):matched.setdefault(name,[]).append(arr)
    sp=list(matched); values=np.column_stack([np.mean(matched[s],axis=0) for s in sp])
    W=np.array([[s in pools[i] for s in sp] for i in ids],float)
    n=W.sum(1); score=np.full((N,len(ids)),np.nan)
    score[:,n>0]=values@(W[n>0]/n[n>0,None]).T
    features[tag]=(score,n,totals)
    for j in range(len(ids)):
        coverage.append((tag,j,int(n[j]),int(totals[j]),n[j]/totals[j],float(score[:,j].mean()) if n[j] else np.nan))
    print(tag,'matched species in pools',int((W.sum(0)>0).sum()),'islands',int((n>0).sum()),'>=3',int((n>=3).sum()),'>=5',int((n>=5).sum()),'max',int(n.max()),'distinct composition',len(np.unique(W[n>0],axis=0)))
# author-assigned tongue-length group 5 >10 mm; group-mean deposition only, not fitness.
z=zipfile.ZipFile('direct_ball2017_corr.zip')
d=pd.read_excel(z.open('41598_2020_78538_MOESM1_ESM.xlsx'),header=None)
for focal in [False,True]:
 data={}
 for c in range(4,d.shape[1]):
    arr=[[],[]]
    for row in range(4,33):
        grp=d.iloc[row,0]
        if focal and grp not in ['Anthophora','Apis','Bombus','Ceratina','Eucera','Synhalonia','Trachusa','Xylocopa','syrphid']:continue
        s=str(d.iloc[row,c]).strip()
        m=re.fullmatch(r'([\d.\-]+)(?:±([\d.]+))?\s*\((\d+)\)',s)
        if not m or int(m[3])<2 or m[2] is None:continue
        mean,se=float(m[1]),float(m[2])
        arr[int(d.iloc[row,2]==5)].append(np.maximum(0,rng.normal(mean,se,N)))
    if all(arr):
        short,long=[np.mean(a,axis=0) for a in arr]
        denom=short+long
        # all-zero draws do not identify the ratio; replace from the supported draws
        good=denom>0
        if good.any():
            v=long[good]/denom[good]
            x=np.empty(N);x[good]=v;x[~good]=rng.choice(v,(~good).sum())
            data[d.iloc[2,c]]=x
 pack('svd_focal10' if focal else 'svd_all10',data)
# Plant-level resampling of open vs day fruit set; populations with recorded hawkmoth and no other recorded nighttime group.
f=pd.read_csv('direct_Cast_pollExclData_submission20240310.csv')
v=pd.read_csv('direct_Cast_pollExclVisitationDataL_submission20240310.csv')
v=v.pivot_table(index=['pop','year'],columns='pollFxGrp2',values='pgVisit',aggfunc='sum',fill_value=0)
sites=[]
for (p,yr),a in f.groupby(['pop','year']):
 if v.loc[(p,yr),'hawkmoth']<=0 or v.loc[(p,yr),'otherN']>0:continue
 a=a[a.trt_Open.isin(['day','open'])]
 # preserve paired individual resampling for treatments on the same plant
 wide=a.groupby(['plantID','trt_Open']).frtSet.mean().unstack()
 if yr<2019:
    w=wide.dropna(subset=['open','day'])
    if len(w)<2:continue
    ix=rng.integers(len(w),size=(N,len(w)))
    o=w.open.values[ix].mean(1); dy=w.day.values[ix].mean(1)
 else:
    o,dy=[rng.choice(wide[k].dropna().values,(N,wide[k].count()),replace=True).mean(1) for k in ['open','day']]
 sites.append(o-dy)
 print('fruit',p,yr,'plants',len(wide),'open-day',np.mean(o-dy))
pack('hawkmoth_fruit',{'Castilleja sessiliflora':np.mean(sites,axis=0)})
# Independent seed-set exclusion study; hawkmoth at dusk, bees by day. SE uncertainty,
# unknown arm covariance; independence approximation (not strictly guild-selective exclusion).
d=pd.read_csv('direct_diel.csv')
a=d[d.study_ID.eq('Wang_2023')].set_index('treatment_condition')
o,dy=[np.clip(rng.normal(a.loc[k,'effectiveness_value'],a.loc[k,'effect_error'],N),0,1) for k in ['open pollination','day pollination']]
pack('hawkmoth_seed',{'Luculia pinceana':o-dy})
pd.DataFrame(species_rows).to_csv('direct_species_scores.csv',index=False)
pd.DataFrame(coverage,columns=['score','island_index','assessed','pool','fraction','modifier']).to_csv('direct_coverage.csv',index=False)
np.savez_compressed('direct_features.npz',**{k:v[0] for k,v in features.items()})
# Anonymous panel-level coverage summaries: only aggregate source-pool support is publishable here.
c=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
d=pd.DataFrame(coverage,columns=['score','island_index','assessed','pool','fraction','modifier'])
s=pd.DataFrame(species_rows)
out=[]
for tag,a in d.groupby('score'):
    b=a[a.assessed>0]
    out.append(dict(score=tag,islands=len(a),assessed_islands=len(b),unassessed_islands=len(a)-len(b),
        blocks=c.loc[ids[b.island_index],'spatial_block'].nunique(),
        species=s.loc[s.score.eq(tag),'accepted'].nunique(),median_assessed=float(b.assessed.median()),
        median_pool_fraction=float(b.fraction.median()),max_pool_fraction=float(b.fraction.max()),
        mean_score=float(b.modifier.mean()),between_island_sd=float(b.modifier.std(ddof=0)),
        islands_ge3=int((b.assessed>=3).sum()),islands_ge5=int((b.assessed>=5).sum())))
pd.DataFrame(out).to_csv('direct_coverage_summary.csv',index=False)
