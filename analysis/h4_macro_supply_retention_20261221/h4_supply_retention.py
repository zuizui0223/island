"""Paired six-guild observed richness decomposition, on the fixed public panel."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

G=['Bombus','butterfly','nectar_bird','other_bee','hoverfly','hawkmoth']
REG=['northern_midlatitude','tropical']
TERMS=['loss_gap','source_composition','shared_retention']

def validate(s,i,j):
    if not all(np.isfinite(x).all() and (x>=-1e-9).all() for x in (s,i,j)):
        raise ValueError('missing, negative or non-finite richness')
    if not (j<=np.minimum(s,i)+1e-7).all():
        raise ValueError('shared richness exceeds source or island richness')

def split(w,c,detail=False):
    """Symmetric Oaxaca/Kitagawa decomposition; tropical minus north loss."""
    w,c=np.asarray(w),np.asarray(c)
    if not (w>1e-12).all():
        raise ValueError('no source support; retention not identified')
    r=c/w
    supply=-(w[1]-w[0])*r.mean(axis=0)
    keep=-(r[1]-r[0])*w.mean(axis=0)
    total=c[0]-c[1]
    if not np.allclose(total,supply+keep,atol=1e-12,rtol=0):
        raise ArithmeticError('decomposition does not add up')
    out=np.array([total,supply,keep])
    return out if detail else out.sum(axis=1)

def run(panel,out,draws=9999):
    d=pd.read_csv(panel)
    if d.id.duplicated().any(): raise ValueError('duplicate island ID')
    out.mkdir(parents=True,exist_ok=True)
    summary=[];guild=[];support=[]
    for cut in [30,10,60]:
        u=d[d.effort.ge(cut)].copy()
        if u.block.isna().any(): raise ValueError('missing block')
        counts=u.groupby('region').agg(islands=('id','size'),blocks=('block','nunique'))
        for label,row in counts.iterrows():
            support.append(dict(cut=cut,region=label,**row.to_dict()))
        u=u[u.region.isin(REG)]
        for name,gs in [('six',G),('without_Bombus',G[1:])]:
            s,i,j=[u[[g+'_'+suffix for g in gs]].to_numpy(float) for suffix in ('source','island','shared')]
            validate(s,i,j)
            ss=s.sum(axis=1,keepdims=True)
            if not (ss>0).all(): raise ValueError('empty mainland source pool')
            a=s/ss; b=j/ss
            labels=u.region.to_numpy()
            blocks,ix=np.unique(u.block,return_inverse=True)
            m=np.stack([labels==r for r in REG])
            if min(len(set(u.block[labels==r])) for r in REG)<8:
                raise ValueError('fewer than eight blocks in a fitted region')
            # One spatial block multiplier shared across any regions represented
            # in that block; islands get equal point weight within region.
            rng=np.random.default_rng(20261221)
            counts=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),size=draws)[:,ix]
            def means(weights,x):
                return (weights@x)/weights.sum(axis=-1,keepdims=True)
            w=means(m,a); c=means(m,b); e=split(w,c)
            with np.errstate(invalid='ignore'):
                v=np.stack([means(counts*m[k],a) for k in range(2)],axis=1)
                vv=np.stack([means(counts*m[k],b) for k in range(2)],axis=1)
            good=np.isfinite(v).all(axis=(1,2))&(v>1e-12).all(axis=(1,2))
            if good.sum()<.95*draws: raise ValueError('too many unsupported block resamples')
            boot=np.array([split(aa,bb) for aa,bb in zip(v[good],vv[good])])
            ci=np.quantile(boot,[.025,.975],axis=0)
            for k,term in enumerate(TERMS):
                summary.append(dict(cut=cut,panel=name,north=int(m[0].sum()),tropical=int(m[1].sum()),blocks=len(blocks),term=term,pp=100*e[k],lo=100*ci[0,k],hi=100*ci[1,k],boot_n=len(boot),north_loss_pp=100*(1-c[0].sum()),tropical_loss_pp=100*(1-c[1].sum())))
            det=split(w,c,detail=True)
            for k,g in enumerate(gs):
                guild.append(dict(cut=cut,panel=name,guild=g,north_source=w[0,k],tropical_source=w[1,k],north_retention=c[0,k]/w[0,k],tropical_retention=c[1,k]/w[1,k],source_pp=100*det[1,k],retention_pp=100*det[2,k]))
    for fn,x in [('summary',summary),('guilds',guild),('support',support)]:
        pd.DataFrame(x).to_csv(out/(fn+'.csv'),index=False,float_format='%.8f')
    print(pd.DataFrame(summary).round(3).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('panel',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    run(a.panel,a.out)
