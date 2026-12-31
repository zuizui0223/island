"""Check nonlinear beta diversity components on realized equal-sized draws."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import t
B=999
rng=np.random.default_rng(35691)
df=pd.read_csv('private_nest.csv')
b=pd.read_csv('private_supply.csv')
z=pd.read_csv('private_trio_known.csv',index_col=0)
rows=[]
def sample(c,n):
    if c.sum()==n:return c>0
    v=np.zeros((B,len(c)),bool)
    v[:,c>0]=rng.multivariate_hypergeometric(c[c>0],int(n),size=B,method='marginals')>0
    return v

for km,data in df.groupby('km'):
    g=b[b.radius==km].groupby('id')
    rich=(g.size()==3)&(g.main_long.min()>=1)&(g.main_long.sum()>=5)&(g.main_rec.sum()>=50)
    rich=rich[rich].index
    saved=[]
    for k,v in data.groupby('id'):
        I,M,S=np.zeros((3,B))
        for _,h in v.groupby('family'):
            a=h.island.to_numpy()
            q=h.main.to_numpy()
            n=min(a.sum(),q.sum())
            if not n:break
            i=sample(a,n)
            m=sample(q,n)
            I+=i.sum(axis=-1)
            M+=m.sum(axis=-1)
            S+=(i&m).sum(axis=-1)
        else:
            sim=1-S/np.minimum(I,M)
            sor=1-2*S/(I+M)
            saved.append([k,v.block.iloc[0],(I==S).mean(),(S/I).mean(),sim.mean(),(sor-sim).mean(),(sor-2*sim).mean(),(I<M).mean()])
    full=pd.DataFrame(saved,columns='id block complete containment turnover nestedness difference island_poorer'.split()).set_index('id')
    for panel,ids in [('north56',rich.intersection(z.index[z.perGroup>=2])),('expanded',rich),('no_trait_filter',full.index)]:
        d=full.loc[full.index.intersection(ids)]
        v=d.difference
        G=d.block.nunique()
        scores=(v-v.mean())/len(v)
        se=np.sqrt(G/(G-1)*np.sum(scores.groupby(d.block).sum()**2))
        width=t.ppf(.975,G-1)*se
        row=dict(km=km,panel=panel,n=len(d),blocks=G,**d.drop(columns='block').mean().to_dict(),
                 block_lo=v.mean()-width,block_hi=v.mean()+width,
                 drop_min=min(v[d.block!=j].mean() for j in d.block.unique()),
                 drop_max=max(v[d.block!=j].mean() for j in d.block.unique()))
        if panel!='no_trait_filter':
            xyz=g[['x','y','z']].first().loc[d.index].values
            r=np.minimum(cdist(xyz,xyz)*6371.0088/(2*km),1)
            K=2*(np.arccos(r)-r*np.sqrt(1-r*r))/np.pi
            C=(K+np.equal.outer(d.block.values,d.block.values))/2
            se2=np.sqrt(scores@C@scores)*len(v)/(len(v)-1)
            row.update(mix_se=se2,mix_p=2*t.sf(abs(v.mean()/se2),G-1))
        rows.append(row)
pd.DataFrame(rows).to_csv('nest_draws.csv',index=False,float_format='%.9g')
