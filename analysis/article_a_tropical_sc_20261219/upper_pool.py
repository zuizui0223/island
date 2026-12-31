"""Recover two slopes and their joint Wald test from anonymized model sums."""
import numpy as np
from scipy.stats import t,f
def recover(row):
    a,b,c,d,e,g,h,i=row
    inv=np.linalg.inv([[a,b],[b,c]])
    return inv@[d,e],inv@np.array([[g,h],[h,i]])@inv
def pool(rows):
    betas,V=map(np.array,zip(*(recover(r) for r in rows)))
    b=betas.mean(0)
    cov=V.mean(0)+(1+1/len(rows))*np.cov(betas.T)
    se=np.sqrt(cov.diagonal())
    w=t.ppf(.975,13)*se
    p=2*t.sf(abs(b/se),13)
    return np.r_[b[0],b[0]-w[0],b[0]+w[0],p[0],b[1],b[1]-w[1],b[1]+w[1],p[1],f.sf(b@np.linalg.solve(cov,b)/2,2,13)]
