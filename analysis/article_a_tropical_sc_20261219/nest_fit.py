"""Directional containment, effort matching and species-level mask permutations."""
import numpy as np
import pandas as pd
from scipy.special import gammaln

def absent(n,k,m):
    # C(n-k,m) / C(n,m)
    logp=(gammaln(n-k+1)-gammaln(n-k-m+1))+(gammaln(n-m+1)-gammaln(n+1))
    return np.where(k==0,1.,np.where(n-k<m,0.,np.exp(np.minimum(logp,0))))

def prep(df):
    g=df.groupby(['id','family'])
    n=g.island.transform('sum')
    b=g.main.transform('sum')
    m=np.minimum(n,b)
    i=1-absent(n,df.island,m)
    q=1-absent(b,df.main,m)
    a=absent(n+b,df.main+df.island,m)
    both=absent(n+b,df.main+df.island,2*m)
    return df.assign(I=df.island.gt(0).astype(int),M=df.main.gt(0).astype(int),
        S=((df.island>0)&(df.main>0)).astype(int),ei=i,em=q,es=i*q,
        null_only=a-both,null_i=1-a,rep=(df.years>=2).astype(int),
        rep_only=((df.years>=2)&(df.main==0)).astype(int))

results=[]
def report(km,panel,label,d):
    t=d.groupby('id')[['I','M','S','ei','em','es','null_only','null_i','rep','rep_only']].sum()
    t=t[t.I>0]
    if t.empty:return
    a=t.I-t.S
    f=t.S/t.I
    # Pairwise Sorensen dissimilarity split into Simpson turnover and nestedness-resultant
    small=np.minimum(t.I,t.M)
    sim=1-t.S/small.replace(0,np.nan)
    sor=1-2*t.S/(t.I+t.M)
    e=t.ei-t.es
    diff=e/t.ei-t.null_only/t.null_i
    block=d.groupby('id').block.first().loc[t.index]
    drops=[diff[block!=b].mean() for b in block.unique()]
    results.append(dict(km=km,panel=panel,subset=label,n=len(t),blocks=block.nunique(),
        incidences=t.I.sum(),shared=t.S.sum(),island_only=a.sum(),
        only_by_key=((d.I==1)&~d.key_shared).sum(),nested=(a==0).sum(),
        repeated_n=(t.rep>0).sum(),repeated=t.rep.sum(),repeated_only=t.rep_only.sum(),
        repeated_nested=((t.rep_only==0)&(t.rep>0)).sum(),mean_contained=f.mean(),
        median_contained=f.median(),both_present=sim.count(),turnover=sim.mean(),
        nested_component=(sor-sim).mean(),matched_contained=(t.es/t.ei).mean(),
        null_contained=1-(t.null_only/t.null_i).mean(),delta=diff.mean(),
        drop_min=min(drops),drop_max=max(drops)))

tests=[]
def permute(km,panel,d):
    x=d[d.I>0].copy()
    x['only']=x.I-x.S
    x['rareonly']=x.ei-x.es
    z=x.groupby(['family','species']).agg(occ=('I','sum'),recs=('island','sum'),
        only=('only','sum'),exp=('ei','sum'),rareonly=('rareonly','sum'),
        known=('known','max'),long=('long','max')).reset_index()
    rng=np.random.default_rng(70221)
    B=9999
    for strat in ['family','frequency']:
        strata=[z.family]
        if strat=='frequency':
            strata += [np.floor(np.log2(z.occ)),np.floor(np.log2(z.recs/z.occ))]
        for mask in ['known','long']:
            # Same permuted species mask in all islands. No conditioning on mainland presence.
            data=z[['only','occ','rareonly','exp']].values
            observed=data[z[mask]].sum(0)
            sim=np.zeros((B,4))
            movable=0
            for _,v in z.groupby(strata):
                n=int(v[mask].sum())
                if n==0:continue
                if n==len(v):
                    sim+=data[v.index].sum(0)
                    continue
                movable+=n
                idx=np.argpartition(rng.random((B,len(v))),n-1,axis=1)[:,:n]
                sim+=data[v.index][idx].sum(1)
            for j,mode in [(0,'raw'),(2,'matched')]:
                obs=observed[j]/observed[j+1]
                null=sim[:,j]/sim[:,j+1]
                tests.append(dict(km=km,panel=panel,mask=mask,strata=strat,mode=mode,
                    species=len(z),selected=z[mask].sum(),
                    mean_occ_selected=z.loc[z[mask],'occ'].mean(),mean_occ_rest=z.loc[~z[mask],'occ'].mean(),movable=movable,observed_only=obs,
                    null_mean=null.mean(),lo=np.quantile(null,.025),hi=np.quantile(null,.975),
                    lower_p=(1+sum(null<=obs+1e-10))/(B+1)))

v=pd.read_csv('private_nest.csv')
b=pd.read_csv('private_supply.csv')
z=pd.read_csv('private_trio_known.csv',index_col=0)
for km,t in v.groupby('km'):
    assert not t.duplicated(['id','family','species']).any()
    ids=t.groupby(['id','family']).main.sum().unstack()
    ids=ids.index[(ids>0).all(axis=1)]
    w=prep(t[t.id.isin(ids)])
    g=b[b.radius==km].groupby('id')
    rich=(g.size()==3)&(g.main_long.min()>=1)&(g.main_long.sum()>=5)&(g.main_rec.sum()>=50)
    for label,keep in [('north56',rich[rich].index.intersection(z.index[z.perGroup>=2])),
                       ('expanded',rich[rich].index),('no_trait_filter',ids)]:
        d=w[w.id.isin(keep)]
        for name,sub in [('all',d),('known',d[d.known]),('unknown',d[~d.known]),
                         ('long',d[d.long]),*d.groupby('family')]:
            report(km,label,name,sub)
        permute(km,label,d)
pd.DataFrame(results).to_csv('nest_results.csv',index=False,float_format='%.9g')
pd.DataFrame(tests).to_csv('nest_masks.csv',index=False,float_format='%.9g')
