import pandas as pd,numpy as np
c=pd.read_csv('results/coefficients.csv');p=pd.read_csv('results/prediction.csv');d=pd.read_csv('results/paired_changes.csv')
assert c.key.nunique()==45 and len(p)==225 and len(d)==450
v=c[c.model.eq(3)&c.term.eq('selective_loss')];assert len(v)==45 and (v.p>.05).all()
w=c[c.model.eq(4)&c.term.eq('selective_x_tropical')];assert len(w)==45 and (w.p>.05).all()
u=p[p.model.eq(3)];assert len(u)==45 and (u.cv_delta_rmse>0).all() and (u.cv_n==u.n).all()
for key,beta in [('all_taxon_plain_30',.4605),('all_taxon_radial_30',-.0097),('all_taxon_shallow_30',-1.0838)]:
    assert np.isclose(v[v.key.eq(key)].beta.iloc[0],beta,atol=.0001)
print('Verified all 45 nested comparisons and full common-block CV coverage')
