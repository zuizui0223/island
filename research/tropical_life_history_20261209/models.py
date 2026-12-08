"""Fixed equal-island OLS with finite spatial-cluster t inference."""
import numpy as np
from scipy.stats import t

def holm(ps):
    p=np.asarray(ps,float);idx=np.argsort(p);out=np.empty(len(p));out[idx]=np.minimum(1,np.maximum.accumulate(p[idx]*(len(p)-np.arange(len(p)))));return out.tolist()

def add_holm(d):
    for r,p in zip(d.values(),holm([v['p'] for v in d.values()])):r['holm_p']=p
    return d

def fit(X,y,blocks):
    y=np.asarray(y,float);y=y[:,None] if y.ndim==1 else y
    n,k=X.shape;g=len(set(blocks));assert n>=50 and g>=10 and g>k and n>k and np.linalg.matrix_rank(X)==k and np.isfinite(y).all()
    B=np.linalg.lstsq(X,y,rcond=None)[0];E=y-X@B;W=X@np.linalg.inv(X.T@X);S=np.stack([W[blocks==z].T@E[blocks==z] for z in sorted(set(blocks))])*np.sqrt(g/(g-1)*(n-1)/(n-k))
    return B,S

def stat(beta,s,g):
    se=float(np.linalg.norm(s));c=t.ppf(.975,g-1)
    return dict(beta=float(beta),se=se,ci=[float(beta-c*se),float(beta+c*se)],p=float(2*t.sf(abs(beta/se),g-1)) if se>1e-14 else 1.)

def scaled(z):
    z=np.asarray(z,float);sd=z.std(0);assert np.isfinite(z).all() and np.all(sd>1e-12);return (z-z.mean(0))/sd

def contrast(c):return c[:,0]/c[:,:2].sum(1)-c[:,2]/c[:,2:].sum(1)

def compare_models(base,adj,y,blocks,labels):
    g=len(set(blocks));b,s=fit(base,y,blocks);a,u=fit(adj,y,blocks)
    r={'baseline':stat(b[1,0],s[:,1,0],g),'adjusted':stat(a[1,0],u[:,1,0],g),'tests':{name:stat(a[-len(labels)+i,0],u[:,-len(labels)+i,0],g) for i,name in enumerate(labels)},'condition_numbers':[float(np.linalg.cond(base)),float(np.linalg.cond(adj))]}
    r['tests']['distance_change']=stat(a[1,0]-b[1,0],u[:,1,0]-s[:,1,0],g);add_holm(r['tests']);return r

def self_test():
    x=np.column_stack([np.ones(120),np.linspace(-1,1,120)]);blocks=np.repeat(np.arange(12),10);y=np.sin(x[:,1]);b,s=fit(x,y,blocks);b2,s2=fit(x,y/2,blocks);assert np.allclose(b2,b/2) and np.allclose(s2,s/2)
    assert np.allclose(holm([.01,.03,1]),[.03,.06,1])
