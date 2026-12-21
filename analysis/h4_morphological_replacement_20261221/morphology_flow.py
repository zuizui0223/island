"""Morphological opportunity scenario, not observed compensation.
For each plant, classify directed cross-guild pairs of documented visitors.
Only use exact binomial measurements. Unknown is distinct from incompatibility."""
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from h4_replacement import G,cross_guild_rescue
def pair_bounds(r,plants,visitors,sym,tol=1.,tight=1.5,wide=2.):
    """lo/hi pair fractions: strict known compatibility vs allow unknown.
    Plant symmetry controls hypothetical body ratio tolerance. Uses comparable
    body length when both measured, otherwise comparable ITD when both measured.
    The nectar-reach assumption does NOT establish pollen deposition."""
    out={}
    for p,h in r.groupby('plant'):
        tube=plants.tube.get(p,np.nan);s=sym.get(p,np.nan)
        lo=np.zeros((6,6));hi=np.ones((6,6));known=np.zeros((6,6));both=np.zeros((6,6))
        np.fill_diagonal(hi,0)
        v={}
        for g,hh in h.groupby('g'):
            if g in G:v[g]=visitors.reindex(hh.visitor.drop_duplicates())
        for i,g in enumerate(G):
            if g not in v:continue
            a=v[g]
            for j,hg in enumerate(G):
                if i==j or hg not in v:continue
                b=v[hg]
                reach=np.broadcast_to(b.mouth.to_numpy()[None,:],(len(a),len(b)))
                k_reach=np.isfinite(reach)&np.isfinite(tube)
                ok_reach=reach>=tol*tube
                ab=a.body.to_numpy()[:,None];bb=b.body.to_numpy()[None,:]
                ai=a.itd.to_numpy()[:,None];bi=b.itd.to_numpy()[None,:]
                have_bl=np.isfinite(ab)&np.isfinite(bb)
                have_it=np.isfinite(ai)&np.isfinite(bi)
                # choose only same type of body size metric
                with np.errstate(invalid='ignore',divide='ignore'):
                    ratio=np.where(have_bl,np.maximum(ab/bb,bb/ab),np.where(have_it,np.maximum(ai/bi,bi/ai),np.nan))
                k_size=np.isfinite(ratio)&np.isfinite(s)
                ok_size=ratio<=(tight if s==0 else wide)
                fail=(k_reach&~ok_reach)|(k_size&~ok_size)
                yes=k_reach&ok_reach&k_size&ok_size
                lo[i,j]=yes.mean();hi[i,j]=(~fail).mean();known[i,j]=(yes|fail).mean();both[i,j]=(k_reach&k_size).mean()
        out[p]=(lo,hi,known,both)
    return out
def rescue(d,c,e):
    # Flow from lost guild nodes to distinct surviving guild nodes. Fraction of
    # morph-compatible visitor pairs is a capacity multiplier, not probability
    # of actual replacement. Shared donor capacity cannot be counted twice.
    d=np.asarray(d);c=np.asarray(c);e=np.asarray(e)
    upper=cross_guild_rescue(d[None,:],c[None,:])[0]
    if upper<=1e-10 or not e.any():return 0.
    if np.all(e[~np.eye(6,dtype=bool)]==1):return upper
    f=np.zeros((14,14));f[0,1:7]=d;f[7:13,13]=c;f[1:7,7:13]=np.minimum(d[:,None],c[None,:])*e
    v=maximum_flow(csr_matrix(np.floor(f*1e7).astype(np.int64)),0,13).flow_value/1e7
    return min(upper,max(0.,v))
def evaluate(w,L,R,rho,mats):
    D=w*L;C=w*R*rho;un=cross_guild_rescue(D,C)
    lo=[];hi=[];cov=[];both=[]
    for d,c,(l,h,k,b) in zip(D,C,mats):
        lo.append(rescue(d,c,l));hi.append(rescue(d,c,h))
        q=d[:,None]*c;np.fill_diagonal(q,0)
        cov.append((q*k).sum()/q.sum() if q.sum()>0 else np.nan)
        both.append((q*b).sum()/q.sum() if q.sum()>0 else np.nan)
    lo=np.array(lo);hi=np.array(hi)
    assert (lo<=hi+1e-7).all() and (hi<=un+1e-7).all()
    return un,lo,hi,np.array(cov),np.array(both)
if __name__=='__main__':
 d=np.array([1.,0,0,0,0,0]);c=np.array([0.,.4,0,0,0,0]);e=np.ones((6,6))-np.eye(6)
 assert abs(rescue(d,c,e)-.4)<1e-7
 e[0,1]=0;assert rescue(d,c,e)==0
 print('flow tests pass')
