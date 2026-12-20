"""Pooled annual occupancy model conditional on a candidate mainland species list."""
import pandas as pd,numpy as np
from scipy.special import expit,logit
from scipy.optimize import minimize
from scipy.stats import norm
from pathlib import Path
v=pd.read_csv('private_nest.csv').query('km==500')
ids=np.load('private_vanish.npz')['ids500']
a=np.load('private_reach_expanded.npz')
rng=np.random.default_rng(11183)
B=500
grid=np.arange(1,101)
logs=np.zeros((3,B,len(ids),len(grid)))
expected=np.zeros_like(logs,dtype=np.float32)
source=np.zeros((B,len(ids),len(grid)),dtype=np.int32)
support=[];validation=[]
for family,h in v[v.id.isin(ids)].groupby('family'):
    raw=pd.read_csv('private_'+family+'.csv').dropna(subset=['species','speciesKey'])
    raw=raw[raw.island_id.isin(ids)&raw.coordinateUncertaintyInMeters.between(0,1000)&raw.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+')]
    counts=raw.groupby(['island_id','year']).size().unstack(fill_value=0).reindex(index=ids,columns=range(2010,2022),fill_value=0)
    events=raw.groupby(['island_id','species','year']).size().unstack(fill_value=0).reindex(columns=range(2010,2022),fill_value=0)
    h=h[~h.species.str.split().str[0].isin(['Acherontia','Laothoe','Mimas','Smerinthus','Marumba'])].copy()
    h['i']=pd.Index(ids).get_indexer(h.id)
    ys=(events.reindex(pd.MultiIndex.from_frame(h[['id','species']])).fillna(0).values>0)
    assert np.array_equal(ys.any(1),h.island.gt(0))
    effort=counts.values[h.i]
    # family record count is a relative reporting effort proxy
    e=np.log1p(effort)
    x=np.log1p(h.main.values)
    x=(x-x.mean())/x.std()
    obs=ys.any(1)
    candidate=h.main.gt(0).values
    def components(theta):
        psi=expit(theta[0]+theta[1]*x)
        rate=np.exp(theta[2]+theta[3]*x)
        detect=-np.expm1(-rate[:,None]*e)
        logzero=-(rate[:,None]*e).sum(1)
        return psi,detect,logzero
    def objective(theta,years=slice(None)):
        psi,p,lz=components(theta)
        # positive-only island species outside source list contribute detection history conditional on presence
        Y=ys[:,years]; p=p[:,years]
        lp=(Y*np.log(np.maximum(p,1e-100))).sum(1)+((~Y)*np.log1p(-p.clip(max=1-1e-14))).sum(1)
        lz=-np.exp(theta[2]+theta[3]*x)*e[:,years].sum(1)
        ll=np.where(Y.any(1),np.log(psi)+lp,np.logaddexp(np.log1p(-psi),np.log(psi)+lz))
        return -ll[candidate].sum()+.5*np.sum((theta/4)**2)
    fit=minimize(objective,[-2,.5,-2,.25],method='L-BFGS-B',bounds=[(-12,8),(-5,5),(-12,2),(-4,4)])
    assert fit.success,fit.message
    early=minimize(lambda th:objective(th,slice(0,9)),fit.x,method='L-BFGS-B',bounds=[(-12,8),(-5,5),(-12,2),(-4,4)])
    assert early.success
    psi0,p0,_=components(early.x)
    p_early=expit(logit(psi0)-np.exp(early.x[2]+early.x[3]*x)*e[:,:9].sum(1))
    p_early[ys[:,:9].any(1)]=1
    pred=p_early*(1-np.prod(1-p0[:,9:],axis=1))
    later=ys[:,9:].any(1)
    for label,keep in [('all',candidate&(e[:,9:].sum(1)>0)),('not_seen_early',candidate&~ys[:,:9].any(1)&(e[:,9:].sum(1)>0))]:
        validation.append([family,label,keep.sum(),pred[keep].mean(),later[keep].mean(),np.mean((pred[keep]-later[keep])**2)])
    psi,p,lz=components(fit.x)
    ix=pd.Index(a['names_'+family]).get_indexer(h.species)
    assert min(ix)>=0
    lengths=np.exp(a['primary_'+family][:,ix])
    # finite difference observed information, conditional parametric draws
    from scipy.optimize._numdiff import approx_derivative
    Hess=approx_derivative(lambda th:approx_derivative(objective,th,method='3-point').ravel(),fit.x,method='3-point')
    H=(Hess+Hess.T)/2
    eig,U=np.linalg.eigh(H)
    cov=(U/np.maximum(eig,1e-4))@U.T
    theta=rng.multivariate_normal(fit.x,cov,size=B)
    for s,mult in enumerate([1,.5,2]):
        pp=expit(theta[:,0,None]+theta[:,1,None]*x)
        zz=-np.exp(theta[:,2,None]+theta[:,3,None]*x)*e.sum(1)
        post=expit(logit(pp.clip(1e-12,1-1e-12))+mult*zz)
        post[:,obs]=1
        for island,g in h.groupby('i'):
            ix2=h.index.get_indexer(g.index)
            # probability of no reaching species, independent occupancy conditional on model
            lens=lengths[:,ix2]
            prob=post[:,ix2]
            depth_bin=np.minimum(100,np.floor(lens)).astype(int)
            weight=np.where(prob>=1,-1e6,np.log1p(-prob.clip(max=1-1e-12)))
            index=depth_bin+101*np.arange(B)[:,None]
            bins=np.bincount(index.ravel(),weights=weight.ravel(),minlength=B*101).reshape(B,101)
            logs[s,:,island,:]+=np.cumsum(bins[:,::-1],axis=1)[:,::-1][:,1:]
            E=np.bincount(index.ravel(),weights=prob.ravel(),minlength=B*101).reshape(B,101)
            expected[s,:,island,:]+=np.cumsum(E[:,::-1],axis=1)[:,::-1][:,1:]
            if s==0:
                M=np.bincount(index.ravel(),weights=np.broadcast_to(g.main.gt(0).values,lens.shape).ravel(),minlength=B*101).reshape(B,101)
                source[:,island,:]+=np.cumsum(M[:,::-1],axis=1)[:,::-1][:,1:].astype(np.int32)

    support.append([family,len(h),candidate.sum(),obs.sum(),int((ys.sum(1)>=2).sum()),float((counts>0).sum(1).mean()),*fit.x,*np.sqrt(cov.diagonal())])
old=np.load('private_detect.npz')
assert np.array_equal(ids,old['ids'])
assert np.allclose(np.exp(logs),old['prob'],atol=1e-12)
np.savez('private_redundancy.npz',expected=expected,source=source,ids=ids)
