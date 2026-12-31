"""Source plant pools and depth/visitor association proxies, indexed by fixed 276 islands."""
import pandas as pd,numpy as np
from pathlib import Path
from wp import tree,ancestry

def make_features(ids, depth, island_species):
    m=pd.read_csv('private_mainland_name_map.csv.gz').set_index('name').accepted
    assert m.index.is_unique
    r=pd.read_csv('private_mainland_checklist.csv.gz')
    regions=pd.read_csv('private_mainland_regions.csv')
    by={k:set(g.species) for k,g in r.groupby('area_code_l3')}
    # native source candidate pool = union across mainland botanical regions covering >=1% of mainland window
    pools={i:set.union(*(by[j] for j in regions.loc[regions.id.eq(i),'tdwg'] if j in by)) for i in ids}
    totals=np.array([len(pools[i]) for i in ids])
    assert totals.min()>0
    support=[];features={}
    def pack(tag,sp,values,source_phylo=False):
        sp=pd.Index(sp)
        W=np.array([sp.isin(pools[i]) for i in ids],dtype=float)
        eligible=W.sum(1); assert eligible.min()>0,(tag,eligible.min())
        score=values@((W/eligible[:,None]).T)
        assert score.shape==(500,len(ids))
        mean=score.mean(0);positive=(values.mean(0)>1e-8)&(W.sum(0)>0)
        features[tag]=(score,eligible,totals)
        support.append(dict(tag=tag,islands=len(ids),regional_species=len(set.union(*pools.values())),pool_min=int(totals.min()),pool_median=float(np.median(totals)),pool_max=int(totals.max()),assessed_min=int(eligible.min()),assessed_median=float(np.median(eligible)),assessed_max=int(eligible.max()),assessed_species=int((W.sum(0)>0).sum()),positive_species=int(positive.sum()),positive_islands=int((mean>1e-8).sum()),fraction_median=float(np.median(eligible/totals)),mean=float(mean.mean()),sd=float(mean.std()),min=float(mean.min()),max=float(mean.max())))
    def profile(minimum,field,tag):
        a=np.load('private_mainland_association'+str(minimum)+'.npz')
        sp=m.reindex(a['species']).values
        keep=pd.notna(sp);sp=sp[keep]
        val=a[field][:,keep]
        keys=pd.Index(sorted(set(sp)))
        X=np.array([sp==k for k in keys],float)
        return keys,val@(X/X.sum(1,keepdims=True)).T
    sp,v=profile(3,'long','network20')
    pack('network20',sp,v)
    sp10,v10=profile(3,'long10','network10')
    pack('network10',sp10,v10)
    sp1,v1=profile(1,'long','network20_relaxed')
    pack('network20_relaxed',sp1,v1)
    sp10r,v10r=profile(1,'long10','network10_relaxed')
    pack('network10_relaxed',sp10r,v10r)
    # Source phylogenetic correction: subtract the clade's mean long association across
    # matched mainland network species, retaining the same source region pool.
    tips,par=tree('WP')
    for tag,sp0,val0 in [('network20_source_centered',sp,v),('network10_source_centered',sp10,v10)]:
        good=np.array([k in tips for k in sp0]);k=sp0[good];v0=val0[:,good]
        groups=[]
        for s in k:
            a=ancestry(tips[s],par);groups.append(max((j for j in a if a[j]<=20),key=a.get))
        ix=pd.factorize(np.array(groups))[0]
        expected=np.zeros_like(v0)
        for j in np.unique(ix):
            hit=ix==j;expected[:,hit]=v0[:,hit].mean(1)[:,None]
        pack(tag,k,v0-expected)
    # Independent morphology proxy: numeric species absent from every island roster,
    # so the response species do not construct the source modifier, even under the null.
    depth=depth.copy();depth.index=m.reindex(depth.index.str.lower()).values
    depth=depth[depth.index.notna()].groupby(level=0).median()
    exclude=set(m.reindex(pd.Index(island_species).str.lower()).dropna())|set(pd.Index(island_species).str.lower())
    depth=depth[~depth.index.isin(exclude)]
    for mm in [20,10]:
        pack('depth'+str(mm)+'_disjoint',depth.index,np.broadcast_to((depth>=mm).values.astype(float),(500,len(depth))))
    pd.DataFrame(support).to_csv('mainland_modifier_support.csv',index=False)
    return features
