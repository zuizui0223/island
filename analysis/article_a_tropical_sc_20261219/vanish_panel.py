import pandas as pd,numpy as np
a=np.load('private_reach_expanded.npz')
v=pd.read_csv('private_nest.csv')
rng=np.random.default_rng(2382)
B=500
out={}
for km,h in v.groupby('km'):
 ids=[];records=[]
 for key,pair in h.groupby('id'):
    count=np.zeros((3,2,B));rich=np.zeros((2,B))
    for family,d in pair.groupby('family'):
        m=min(d.main.sum(),d.island.sum())
        if not m:break
        keep=~d.species.str.split().str[0].isin(['Acherontia','Laothoe','Mimas','Smerinthus','Marumba']).values
        ix=pd.Index(a['names_'+family]).get_indexer(d.species)
        assert ix.min()>=0
        length=a['primary_'+family][:,ix]
        for side,c in enumerate([d.main.values,d.island.values]):
            seen=(c>0) if c.sum()==m else rng.multivariate_hypergeometric(c,int(m),size=B,method='marginals')>0
            seen=seen&keep
            rich[side]+=seen.sum(axis=-1)
            for j,mm in enumerate([10,20,30]):count[j,side]+=(seen&(length>=np.log(mm))).sum(1)
    else:
        if pair.family.nunique()==3:
            ids.append(key);records.append(np.vstack([rich,count.reshape(6,B)]))
 out['ids'+str(km)]=np.array(ids)
 out[str(km)]=np.array(records)
np.savez('private_vanish.npz',**out)
