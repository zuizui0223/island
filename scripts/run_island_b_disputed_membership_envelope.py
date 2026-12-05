"""Post-result native membership sensitivity. No label adoption or source export."""
from __future__ import annotations
import argparse, itertools, math, traceback
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
import run_island_b_native_n15_selection_envelope as env

LIMIT=12
N=15
FRAME_SHA="7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90"
TRIAGE_SHA="286f8dc774948eb2c6f8b62b06c093757ee4d85c86136c515c9d4fcfc1433686"
COLS=env.ENDPOINTS

def score_vector(ref,coverage):
    # Coverage last axis 2*m, with radius 0 followed by radius 1.
    m=len(ref.rare["species"])
    e=coverage[...,:m]
    nei=coverage[...,m:]-e
    return np.stack([z[...,ref.rare[b]].mean(axis=-1)
                     for b in ("species","genera") for z in (e,nei)],axis=-1)

def rows_for_names(ref,names):
    ids=[ref.ids[s] for s in sorted(names)]
    return ref.adj[ids] if ids else np.zeros((0,ref.adj.shape[1]))

def ordinary(ref,names,n=N):
    g=env.groups(names)
    assert len(g)>=n
    hit=np.stack([rows_for_names(ref,g[k]).mean(axis=0) for k in sorted(g)])
    return score_vector(ref,env.ec(np.clip(1-hit,0,1),n))

def initial_dp(hit,n,width):
    dp=np.zeros((n+1,width),dtype=float)
    dp[0]=1
    for m,r in enumerate(hit,1):
        for k in range(min(m,n),0,-1):
            dp[k]=(1-k/m)*dp[k]+(k/m)*(1-r)*dp[k-1]
    return dp

def exact_memberships(ref,core,optional,n=N):
    assert not core&optional and len(env.groups(core))>=n
    opts=sorted(optional)
    cg=env.groups(core)
    og=env.groups(optional)
    fixed=sorted(set(cg)-set(og))
    width=ref.adj.shape[1]
    fixed_hits=[rows_for_names(ref,cg[k]).mean(axis=0) for k in fixed]
    base=initial_dp(fixed_hits,n,width)
    pos={s:i for i,s in enumerate(opts)}
    affected=[]
    for k in sorted(og):
        c=rows_for_names(ref,cg.get(k,[]))
        members=sorted(og[k])
        affected.append((c.sum(axis=0),len(c),[pos[s] for s in members],
                         rows_for_names(ref,members)))
    low=np.full(4,np.inf);high=np.full(4,-np.inf)
    all_scores=[]
    count=1<<len(opts)
    for start in range(0,count,128):
        masks=np.arange(start,min(start+128,count),dtype=np.uint64)
        bits=((masks[:,None] >> np.arange(len(opts),dtype=np.uint64)) & 1).astype(float)
        dp=np.broadcast_to(base,(len(masks),*base.shape)).copy()
        m=np.full(len(masks),len(fixed),dtype=int)
        for c,cn,indices,h in affected:
            z=bits[:,indices]
            denom=cn+z.sum(axis=1)
            active=denom>0
            hits=np.divide(c[None,:]+z@h,denom[:,None],
                           out=np.zeros((len(masks),width)),where=active[:,None])
            q=np.clip(1-hits,0,1)
            m=m+active.astype(int)
            for k in range(n,0,-1):
                w=np.divide(k,m,out=np.zeros(len(masks),dtype=float),where=active&(m>=k))
                dp[:,k]=(1-w[:,None])*dp[:,k]+w[:,None]*q*dp[:,k-1]
        assert (m>=n).all()
        sc=score_vector(ref,np.clip(1-dp[:,n],0,1))
        assert np.isfinite(sc).all() and (sc>=-1e-12).all()
        low=np.minimum(low,sc.min(axis=0));high=np.maximum(high,sc.max(axis=0))
        all_scores.append(sc)
    all_scores=np.concatenate(all_scores,axis=0)
    np.testing.assert_allclose(all_scores[0],ordinary(ref,core,n),atol=1e-12,rtol=0)
    np.testing.assert_allclose(all_scores[-1],ordinary(ref,core|optional,n),atol=1e-12,rtol=0)
    assert len(all_scores)==count
    return low,high,count

def outer_memberships(ref,core,optional,n=N):
    assert not core&optional and len(env.groups(core))>=n
    cg=env.groups(core);og=env.groups(optional)
    hmin=[];hmax=[]
    width=ref.adj.shape[1]
    for k in sorted(set(cg)|set(og)):
        c=rows_for_names(ref,cg.get(k,[]));o=rows_for_names(ref,og.get(k,[]))
        if not len(c):
            # Optional-only genera can be absent. Adding a zero-hit genus
            # weakly lowers coverage; adding a unit-hit genus raises it.
            hmin.append(np.zeros(width));hmax.append(np.ones(width));continue
        a=c.sum(axis=0);u=o.sum(axis=0);v=len(o)-u
        hmin.append(a/(len(c)+v))
        hmax.append((a+u)/(len(c)+u))
    lo=env.ec(np.clip(1-np.stack(hmin),0,1),n)
    hi=env.ec(np.clip(1-np.stack(hmax),0,1),n)
    assert (lo<=hi+1e-12).all()
    m=len(ref.rare["species"])
    e0,e1=lo[:m],hi[:m]
    nei0=np.maximum(0,lo[m:]-hi[:m])
    nei1=np.minimum(1,hi[m:]-lo[:m])
    low=np.array([z[ref.rare[b]].mean() for b in ("species","genera") for z in (e0,nei0)])
    high=np.array([z[ref.rare[b]].mean() for b in ("species","genera") for z in (e1,nei1)])
    return low,high

def fixtures():
    # Four profiles, core-present and optional-only genera, arbitrary n=2.
    ref=SimpleNamespace(ids={"A a":0,"A b":1,"B a":2,"C a":3,"C b":1,"D a":0,"D b":2},
        rare={"species":np.array([True,False,True,False]),"genera":np.array([True,True,False,True])})
    prof=np.array([[0,0],[0,1],[1,0],[1,1]])
    d=(prof[:,None,:]!=prof[None,:,:]).sum(axis=2)
    ref.adj=np.concatenate([d==0,d<=1],axis=1).astype(float)
    core={"A a","B a","C a"};opt={"A b","C b","D a","D b"}
    brute=np.array([ordinary(ref,core|set(z),2) for k in range(len(opt)+1)
                    for z in itertools.combinations(sorted(opt),k)])
    lo,hi,n=exact_memberships(ref,core,opt,2)
    np.testing.assert_allclose(lo,brute.min(axis=0),atol=1e-12,rtol=0)
    np.testing.assert_allclose(hi,brute.max(axis=0),atol=1e-12,rtol=0)
    assert n==16
    lo,hi=outer_memberships(ref,core,opt,2)
    assert (lo<=brute.min(axis=0)+1e-12).all() and (hi>=brute.max(axis=0)-1e-12).all()
    a,b,n=exact_memberships(ref,core,set(),2)
    np.testing.assert_allclose(a,b,atol=1e-12,rtol=0)
    assert n==1

def vector_deltas(ns,bs,ds):
    return np.r_[ns[:2]-ds[:2],ns[:2]-bs[:2],ns[2:]-ds[2:],ns[2:]-bs[2:]]

def values(q,g,cols):
    return q.groupby(g,sort=True)[cols].mean().mean().to_numpy()

def frame_dict(v):
    return {k:float(x) for k,x in zip(COLS,v)}

def interval_summary(lo,hi):
    assert lo.shape==hi.shape and (lo<=hi+1e-12).all()
    n=len(lo)
    return {k:dict(lower=float(lo[:,j].min()),upper=float(hi[:,j].max()),
        certified_negative=int((hi[:,j]<-1e-12).sum()),
        certified_positive=int((lo[:,j]>1e-12).sum()),
        not_sign_certified=int(n-(hi[:,j]<-1e-12).sum()-(lo[:,j]>1e-12).sum()))
        for j,k in enumerate(COLS)}

def run(a):
    import run_island_b_origin_dispute_provenance as prov
    from run_island_b_native_status_budget import load, INPUTS, TRAITS
    import island_b_status_frame_core as old
    fixtures()
    prev=prov.sens.read_verified(a.prior_glonaf,prov.sens.PREV_GLO)
    sr=prov.sens.read_verified(a.prior_sensitivity,prov.PREV_SENS)
    previous=prov.sens.read_verified(a.prior_workload,TRIAGE_SHA)
    prior=prov.sens.read_verified(a.prior_frame,FRAME_SHA)
    cand,conflicts,cf,review,detail=prov.review_details(a.root,a.folder,a.poly,a.pdf,prev)
    assert review==sr["source_review"] and len(conflicts)==len(cf)==100 and len(cand["broad_union"])==413
    receipt,removals,_,_=prov.source_triage(a.root,a.pdf,detail,conflicts,review)
    panels=prov.support_budget(a.root,detail,cand,removals)
    assert receipt==previous["source_triage"] and panels==previous["remaining_support_budget"]
    assert len(removals["strict"])==48

    d,f=load(a.root)
    led=pd.read_csv(a.root/next(iter(INPUTS)),usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    x=led[led.trait_name.isin(TRAITS)&led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.astype(str).str.contains("|",regex=False)]
    assert not x.duplicated(["accepted_species","trait_name"]).any()
    tr=x.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr)
    src=pd.read_csv(a.root/"fixed/source/result/island_source_assignments.csv.gz",usecols=["island_id","source_mode","source_rank","entity_ID"])
    src=src[src.island_id.isin(f.island_id)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    assert not src.duplicated(["island_id","source_rank"]).any()
    donors=src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    main=pd.read_csv(a.root/"fixed/source/source/gift_native_mainland_flora.csv.gz",usecols=["entity_ID","work_species"])
    donor_species=main[main.work_species.isin(tr.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    opts=defaultdict(set)
    for i,s in cf:opts[i].add(s)
    d=d.set_index("key")
    ro=[];re=[];sizes=[];methods=Counter();states=0
    for i,z in f.groupby("island_id",sort=True):
        m=d.loc[i]
        if m.region not in ("tropical","northern_midlatitude") or min(m.g,m.donor)<N:continue
        all_names=set(z.accepted_species)
        full=set(z.loc[z.origin_status.eq("native"),"accepted_species"])
        ds=donors[i]
        assert len(ds)==5 and len(set(ds))==5 and int(ds[0])==m.source
        donor=set().union(*(donor_species.get(j,set()) for j in ds))-all_names
        ns=ordinary(ref,full);bs=ordinary(ref,all_names);dd=ordinary(ref,donor)
        v=vector_deltas(ns,bs,dd)
        meta=dict(region=m.region,block=str(m.block),source=int(m.source),qualified=int(m.r)*2>=int(m.t))
        ro.append(dict(meta,**frame_dict(v)))
        if m.region!="tropical":continue
        optional=opts[i]
        assert optional<=full
        core=full-optional
        if len(env.groups(core))<N:continue
        withheld=ordinary(ref,core)
        sizes.append(len(optional))
        if len(optional)<=LIMIT:
            lo,hi,count=exact_memberships(ref,core,optional)
            methods["exact"]+=1;states+=count
        else:
            lo,hi=outer_memberships(ref,core,optional)
            methods["outer"]+=1
        for point in (ns,withheld):
            assert (lo<=point+1e-12).all() and (hi>=point-1e-12).all()
        assert (lo<=hi+1e-12).all()
        re.append(dict(region=m.region,block=str(m.block),source=int(m.source),
            qualified=int(m.r-len(optional))*2>=int(m.t),
            **{"lower_"+k:float(x) for k,x in zip(COLS,vector_deltas(lo,bs,dd))},
            **{"upper_"+k:float(x) for k,x in zip(COLS,vector_deltas(hi,bs,dd))},
            **{"original_"+k:float(x) for k,x in zip(COLS,v)},
            **{"withheld_"+k:float(x) for k,x in zip(COLS,vector_deltas(withheld,bs,dd))}))
    original=pd.DataFrame(ro);t=pd.DataFrame(re).reset_index(drop=True)
    checked=env.replay(original,prior)
    north=original[original.region.eq("northern_midlatitude")]
    n50=north[north.qualified]
    assert len(north)==82 and len(n50)==68 and len(t)==35
    assert old.support(t[t.qualified])=={"islands":15,"blocks":8,"sources":9}
    assert sum(methods.values())==35
    lower=t[["lower_"+k for k in COLS]].to_numpy()
    upper=t[["upper_"+k for k in COLS]].to_numpy()
    assert (lower<=upper+1e-12).all()

    groupings=("block","source")
    mats={g:pd.get_dummies(t[g],dtype=float).to_numpy() for g in groupings}
    optional_islands=np.flatnonzero(~t.qualified.to_numpy())
    assert len(optional_islands)==20
    fixed={};summary={g:{k:[] for k in ("lower","upper")} for g in groupings}
    counts=[]
    for g in groupings:
        l=values(t,g,["lower_"+k for k in COLS]);h=values(t,g,["upper_"+k for k in COLS])
        original_value=values(t,g,["original_"+k for k in COLS])
        withheld_value=values(t,g,["withheld_"+k for k in COLS])
        fixed[g]={}
        for name,comparison in (("tropical_only",np.zeros(len(COLS))),("vs_north_resolved50",env.means(n50,g)),("vs_north_all_eligible",env.means(north,g))):
            fixed[g][name]=dict(bounds=interval_summary((l-comparison)[None,:],(h-comparison)[None,:]),
                old_membership=frame_dict(original_value-comparison),all_disputed_withheld=frame_dict(withheld_value-comparison))
    for size in range(30,36):
        omit=35-size
        comb=list(itertools.combinations(optional_islands,omit))
        X=np.ones((len(comb),35),dtype=float)
        if omit:X[np.arange(len(comb))[:,None],np.array(comb,dtype=int)]=0
        G={g:X@m for g,m in mats.items()}
        ok=((G["block"]>0).sum(axis=1)>=10)&((G["source"]>0).sum(axis=1)>=10)
        counts.append(dict(islands=size,possible_subsets=len(X),feasible_subsets=int(ok.sum())))
        X=X[ok]
        for g,m in mats.items():
            cg=G[g][ok];present=cg>0
            inv=np.divide(1.,cg,out=np.zeros_like(cg),where=present)
            W=X*(inv@m.T)/present.sum(axis=1)[:,None]
            np.testing.assert_allclose(W.sum(axis=1),1,atol=1e-13,rtol=0)
            summary[g]["lower"].append(W@lower);summary[g]["upper"].append(W@upper)
    total=sum(z["possible_subsets"] for z in counts);feasible=sum(z["feasible_subsets"] for z in counts)
    assert total==sum(math.comb(20,k) for k in range(6)) and feasible>0
    outsummary={}
    for g in groupings:
        lo=np.concatenate(summary[g]["lower"],axis=0);hi=np.concatenate(summary[g]["upper"],axis=0)
        assert len(lo)==len(hi)==feasible
        outsummary[g]={name:interval_summary(lo-v,hi-v) for name,v in
            (("tropical_only",np.zeros(len(COLS))),("vs_north_resolved50",env.means(n50,g)),("vs_north_all_eligible",env.means(north,g)))}
    result=dict(status="disputed_native_membership_and_selection_envelope_not_inference",
        prior_triage_replayed=True,old_endpoint_replay=checked,original_parent=928,reference_species=2234,reference_profiles=100,
        original_disputed_records=100,disputed_records_in_fixed_eligible_cohort=sum(sizes),
        exact_enumeration_max_optional_species=LIMIT,islands_by_bound_method=dict(methods),exact_memberships_evaluated=states,
        fixed_tropical_support=old.support(t),actual_post_withholding_resolved50_support=old.support(t[t.qualified]),
        actual_post_withholding_gate_passed=False,north_resolved50_support=old.support(n50),north_all_support=old.support(north),
        fixed_eligible=fixed,possible_subsets=total,feasible_subsets=feasible,subset_counts=counts,summary=outsummary,
        no_new_origin_labels=True,no_new_traits=True,primary_unchanged=True,
        limits="Post-result deterministic bounds, not confidence intervals or adjudication. Membership varies only among audited tropical disputed old-native records on the fixed core-eligible cohort. If any island uses outer bounds, intervals may be wider than attainable endpoint values. Conditional subsets do not establish actual 50% status resolution; northern labels remain fixed.")
    prov.write_json(a.output,result)
    print("Disputed native membership and island selection envelope completed; no source labels adopted.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-sensitivity","prior-workload","prior-frame","output"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    if a.test_only:fixtures();print("Exact membership and analytical bound fixtures passed.")
    else:
        if any(v is None for k,v in vars(a).items() if k!="test_only"):p.error("all source and output paths required")
        try:run(a)
        except Exception as e:
            last=traceback.extract_tb(e.__traceback__)[-1]
            raise SystemExit("Membership audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
