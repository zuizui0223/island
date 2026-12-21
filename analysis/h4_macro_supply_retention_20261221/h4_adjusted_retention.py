"""Regional guild retention on geographic/sampling common support.
No flora input, no causal inference. Refit overlap weights within block bootstrap.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from h4_supply_retention import G, REG, TERMS, validate, split

def overlap(x, t, m):
    # Weighted logistic MLE; overlap weights balance included first moments.
    b=np.zeros(x.shape[1])
    for _ in range(80):
        p=1/(1+np.exp(-np.clip(x@b,-35,35)))
        score=x.T@(m*(t-p))
        if np.max(np.abs(score))<1e-8: break
        h=x.T@((m*p*(1-p))[:,None]*x)
        try: step=np.linalg.solve(h,score)
        except np.linalg.LinAlgError: return None
        if not np.isfinite(step).all(): return None
        b+=step/max(1,np.max(np.abs(step))/3)
        if np.max(np.abs(b))>40: return None
    else: return None
    w=m*np.where(t==1,1-p,p)
    if min(w[t==0].sum(),w[t==1].sum())<=1e-8: return None
    return w,p

def estimate(x,t,m,a,c,blocks,gate=True):
    fit=overlap(x,t,m)
    if fit is None: return None
    w,p=fit
    z=np.stack([w*(t==k) for k in [0,1]])
    z=z/z.sum(axis=1,keepdims=True)
    # Bootstrap draws contain repeated blocks; ESS is assessed on point sample only.
    ess=1/(z*z).sum(axis=1)
    bmass=np.array([[z[k,blocks==b].sum() for b in np.unique(blocks)] for k in [0,1]])
    blockess=1/(bmass*bmass).sum(axis=1)
    balance=np.abs((z[1]-z[0])@x[:,1:])
    if gate and (min(ess)<8 or min(blockess)<4 or max(balance,default=0)>0.1):
        return None
    W=z@a; C=z@c
    try: e=split(W,C)
    except ValueError: return None
    return e,ess,blockess,max(balance,default=0),p,W,C

def run(panel,out,draws=1999):
    d=pd.read_csv(panel)
    if d.id.duplicated().any(): raise ValueError('duplicate island IDs')
    out.mkdir(parents=True,exist_ok=True)
    summary=[]; balance=[]; details=[]
    for cut in [30,10,60]:
        for name,gs in [('six',G),('without_Bombus',G[1:])]:
            u=d[d.effort.ge(cut)&d.region.isin(REG)].copy()
            u['log_effort']=np.log1p(u.effort)
            u['log_source']=np.log1p(u[[g+'_source' for g in gs]].sum(axis=1))
            for spec,cols in [('geography_effort',['log_area','log_dist','log_effort']),
                              ('plus_source',['log_area','log_dist','log_effort','log_source']),
                              ('plus_climate',['log_area','log_dist','log_effort','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])]:
                v=u.dropna(subset=cols+['block'])
                s,i,j=[v[[g+'_'+suffix for g in gs]].to_numpy(float) for suffix in ['source','island','shared']]
                validate(s,i,j)
                if not (s.sum(axis=1)>0).all(): raise ValueError('empty source')
                a=s/s.sum(axis=1,keepdims=True); c=j/s.sum(axis=1,keepdims=True)
                t=(v.region==REG[1]).to_numpy(int)
                bs,ix=np.unique(v.block,return_inverse=True)
                x0=v[cols].to_numpy(float)
                meta=dict(cut=cut,panel=name,spec=spec,north=int((t==0).sum()),tropical=int(t.sum()),blocks=len(bs))
                if min(np.bincount(t,minlength=2))<8 or min(x0.std(axis=0))<1e-10:
                    summary.append(dict(**meta,status='insufficient_covariate_support'));continue
                x=np.column_stack([np.ones(len(v)),(x0-x0.mean(axis=0))/x0.std(axis=0)])
                raw=np.stack([a[t==k].mean(axis=0) for k in [0,1]])
                rawc=np.stack([c[t==k].mean(axis=0) for k in [0,1]])
                try: raw_e=split(raw,rawc)
                except ValueError: raw_e=np.repeat(np.nan,3)
                fit=estimate(x,t,np.ones(len(t)),a,c,ix,gate=False)
                if fit is None:
                    summary.append(dict(**meta,status='no_overlap_fit'));continue
                e,ess,bess,smd,p,W,C=fit
                meta.update(ess_north=ess[0],ess_tropical=ess[1],block_ess_north=bess[0],block_ess_tropical=bess[1],max_abs_std_balance=smd)
                w=np.where(t==1,1-p,p)
                for k,col in enumerate(cols):
                    z=x[:,k+1]
                    balance.append(dict(cut=cut,panel=name,spec=spec,covariate=col,raw_diff=z[t==1].mean()-z[t==0].mean(),weighted_diff=np.average(z[t==1],weights=w[t==1])-np.average(z[t==0],weights=w[t==0])))
                if min(ess)<8 or min(bess)<4 or smd>0.1:
                    summary.append(dict(**meta,status='insufficient_overlap'));continue
                rng=np.random.default_rng(20261221)
                boots=[]
                for counts in rng.multinomial(len(bs),np.repeat(1/len(bs),len(bs)),size=draws):
                    f=estimate(x,t,counts[ix],a,c,ix,gate=False)
                    if f is not None: boots.append(f[0])
                ok=len(boots)>=.8*draws
                ci=np.quantile(boots,[.025,.975],axis=0) if ok else np.full((2,3),np.nan)
                for k,term in enumerate(TERMS):
                    summary.append(dict(**meta,status='estimated' if ok else 'unstable_bootstrap',term=term,raw_pp=100*raw_e[k],adjusted_pp=100*e[k],lo=100*ci[0,k],hi=100*ci[1,k],boot_n=len(boots),north_loss_pp=100*(1-C[0].sum()),tropical_loss_pp=100*(1-C[1].sum())))
                det=split(W,C,detail=True)
                for k,g in enumerate(gs):
                    details.append(dict(cut=cut,panel=name,spec=spec,guild=g,north_source=W[0,k],tropical_source=W[1,k],north_retention=C[0,k]/W[0,k],tropical_retention=C[1,k]/W[1,k],source_pp=100*det[1,k],retention_pp=100*det[2,k]))
    for f,rows in [('adjusted_summary',summary),('adjusted_balance',balance),('adjusted_guilds',details)]:
        pd.DataFrame(rows).to_csv(out/(f+'.csv'),index=False)
    print(pd.DataFrame(summary).round(3).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('panel',type=Path);p.add_argument('out',type=Path);p.add_argument('--draws',type=int,default=1999)
    args=p.parse_args();run(args.panel,args.out,args.draws)
