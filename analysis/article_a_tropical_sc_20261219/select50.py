import pandas as pd,numpy as np
b=pd.read_csv('private_supply.csv')
g=b[b.radius==500].groupby('id')
z=pd.read_csv('private_trio_known.csv',index_col=0)
rich=(g.size()==3)&(g.main_long.min()>=1)&(g.main_long.sum()>=5)&(g.main_rec.sum()>=50)
ids=rich[rich].index.intersection(z.index[z.perGroup>=2]).sort_values()
v=pd.read_csv('private_nest.csv')
v=v[v.id.isin(ids)]
u=v[v.km==500]
sp=u[u.island>0].drop_duplicates(['family','species'])
assert len(ids)==50 and len(sp)==556 and sp.known.sum()==52
