"""Paired direct test: observed visitor shares vs pollen delivery shares.
Page/Nicholson strict native noncrop conspecific pollen data, study means.
Morinda royoc Table 2 (PMC13714995), external tropical case, not pooled
with Page or treated as mainland. Text says Spindalis unquantified contrary
to 0 in table; code conservatively as missing.
"""
import numpy as np,pandas as pd
from h4eff_prepare import prep,G
from pathlib import Path
p,z,_=prep('h4eff_data/PageNicholson2021_SVE-visit-regression_data.csv')
g=G+['other_or_unresolved']
def metrics(v,e):
    return {'v_eff_n':1/(v@v),'pi_eff_n':1/(e@e),'delta_eff_n':1/(e@e)-1/(v@v),'v_dominant':max(v),'pi_dominant':max(e),'delta_dominant':max(e)-max(v),'pi_for_v_dominant':e[np.argmax(v)],'same_dominant':int(np.argmax(v)==np.argmax(e))}
a=[]
for _,r in z[z['mode'].eq('strict')].iterrows():
    if pd.isna(r.lat):continue
    reg='tropical' if abs(r.lat)<23.436 else 'north' if r.lat>=23.436 else 'south'
    v=r[['v_'+k for k in g]].to_numpy(float);e=r[['pi_'+k for k in g]].to_numpy(float)
    # Focus on contexts with multiple named focal guilds, unresolved share
    # <=20% on both denominators; residual grouping is a sensitivity limit.
    if (v[:-1]>0).sum()<2 or max(v[-1],e[-1])>.2:continue
    a.append(dict(study=r.study,plant=r.plant,region=reg,**metrics(v,e)))
a=pd.DataFrame(a)
m=a.groupby(['region','study']).mean(numeric_only=True).reset_index()
print('contexts',a.groupby('region').agg(contexts=('plant','size'),plants=('plant','nunique'),studies=('study','nunique')).to_string())
print(m.groupby('region').mean(numeric_only=True).to_string())
m.to_csv('h4eff_redundancy_study.csv',index=False)
rng=np.random.default_rng(614)
out=[]
for k in ['delta_eff_n','delta_dominant']:
    n=m.loc[m.region.eq('north'),k].to_numpy();t=m.loc[m.region.eq('tropical'),k].to_numpy()
    if min(len(n),len(t))<2:continue
    draws=rng.choice(t,(20000,len(t)),replace=True).mean(1)-rng.choice(n,(20000,len(n)),replace=True).mean(1)
    out.append(dict(metric=k,north_studies=len(n),tropical_studies=len(t),north=n.mean(),tropical=t.mean(),difference=t.mean()-n.mean(),lo=np.quantile(draws,.025),hi=np.quantile(draws,.975)))
pd.DataFrame(out,columns=['metric','north_studies','tropical_studies','north','tropical','difference','lo','hi']).to_csv('h4eff_redundancy_contrast.csv',index=False)
print(pd.DataFrame(out).to_string(index=False))
r=pd.read_csv('h4eff_morinda.csv');matched=r.dropna()
print('Morinda matched visit coverage',matched.visits.sum()/r.visits.sum())
cases=[]
for mode in ['matched','missing_zero','missing_observed_max']:
    q=matched.copy() if mode=='matched' else r.assign(mean_pollen=r.mean_pollen.fillna(0 if mode=='missing_zero' else r.mean_pollen.max()))
    q['contribution']=q.visits*q.mean_pollen
    b=q.groupby('guild')[['visits','contribution']].sum().reindex(g,fill_value=0);b=b/b.sum()
    cases.append(dict(mode=mode,**metrics(b.visits.to_numpy(),b.contribution.to_numpy()),**{'v_'+k:b.visits[k] for k in g},**{'pi_'+k:b.contribution[k] for k in g}))
pd.DataFrame(cases).to_csv('h4eff_morinda_results.csv',index=False)
print(pd.DataFrame(cases).to_string(index=False))
