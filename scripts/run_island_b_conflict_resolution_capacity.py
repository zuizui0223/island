"""Fixed-eligibility acquisition planning; never adjudicate any origin status."""
from __future__ import annotations
import argparse, json, traceback
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix
import run_island_b_origin_dispute_provenance as prov
import island_b_status_frame_core as old
from run_island_b_native_status_budget import load, genera
from run_island_b_source_available_support import choose

PRIOR_SHA="286f8dc774948eb2c6f8b62b06c093757ee4d85c86136c515c9d4fcfc1433686"

def select_optimal(q, opt):
    # Same feasibility as the original choose(); freeze both objective values.
    # Minimize / maximize the number of dispute slots across ALL optimal sets
    # using additive per-island lower/upper allocation bounds.
    B=sorted(q.block.unique());S=sorted(q.source.unique())
    n,b,s=len(q),len(B),len(S);dim=n+b+s
    A=lil_matrix((5+b+s,dim),dtype=float)
    lo=np.full(5+b+s,-np.inf);hi=np.full(5+b+s,np.inf)
    A[0,:n]=1;lo[0]=hi[0]=30
    A[1,n:n+b]=1;lo[1]=10
    A[2,n+b:]=1;lo[2]=10
    A[3,:n]=q.external.to_numpy();lo[3]=hi[3]=opt["minimum_external_labels"]
    A[4,:n]=q.required.to_numpy();lo[4]=hi[4]=opt["total_required_new_labels"]
    for j,g in enumerate(B):
        A[5+j,np.flatnonzero(q.block.to_numpy()==g)]=-1
        A[5+j,n+j]=1;hi[5+j]=0
    for j,g in enumerate(S):
        A[5+b+j,np.flatnonzero(q.source.to_numpy()==g)]=-1
        A[5+b+j,n+b+j]=1;hi[5+b+j]=0
    lower=np.zeros(dim);lower[np.flatnonzero(q.required.to_numpy()==0)]=1
    slots=q.required-q.external
    mn=np.maximum(slots-q.undisputed_available,0).to_numpy()
    mx=np.minimum(slots,q.dispute_available).to_numpy()
    assert np.all(mn<=mx) and np.all(mn>=0)
    extrema=[]
    for costs,sign in ((mn,1),(mx,-1)):
        fit=milp(np.r_[sign*costs,np.zeros(b+s)],integrality=np.ones(dim),
                 bounds=Bounds(lower,np.ones(dim)),
                 constraints=LinearConstraint(A.tocsr(),lo,hi),
                 options={"mip_rel_gap":0.0,"time_limit":30})
        if fit.status!=0:raise RuntimeError("dispute-slot bound optimum not certified")
        take=fit.x[:n]>.5;z=q.iloc[np.flatnonzero(take)]
        assert len(z)==30 and z.block.nunique()>=10 and z.source.nunique()>=10
        assert int(z.external.sum())==opt["minimum_external_labels"]
        assert int(z.required.sum())==opt["total_required_new_labels"]
        assert set(q.loc[q.required.eq(0),"key"])<=set(z.key)
        val=int(costs[take].sum());assert abs(fit.fun-sign*val)<1e-5
        extrema.append(val)
    assert 0<=extrema[0]<=extrema[1]<=opt["candidate_quota_capacity"]
    return dict(dispute_determinations_min_over_optima=extrema[0],
                dispute_determinations_max_over_optima=extrema[1],
                previously_unresolved_determinations_min=opt["total_required_new_labels"]-extrema[1],
                previously_unresolved_determinations_max=opt["total_required_new_labels"]-extrema[0],
                dispute_slot_bounds_certified=True)

def run(a):
    prior=prov.sens.read_verified(a.prior_workload,PRIOR_SHA)
    prev=prov.sens.read_verified(a.prior_glonaf,prov.sens.PREV_GLO)
    sr=prov.sens.read_verified(a.prior_sensitivity,prov.PREV_SENS)
    candidates,conflicts,cf,review,detail=prov.review_details(a.root,a.folder,a.poly,a.pdf,prev)
    assert review==sr["source_review"] and len(conflicts)==len(cf)==100
    receipt,removals,_,_=prov.source_triage(a.root,a.pdf,detail,conflicts,review)
    panels=prov.support_budget(a.root,detail,candidates,removals)
    assert receipt==prior["source_triage"] and panels==prior["remaining_support_budget"]
    workload=prov.review_workload(a.root,a.pdf,None,a.poly,detail,candidates,conflicts,panels)
    assert workload==prior["source_review_workload"]
    base=candidates["broad_union"]
    native_leads={k for k,v in detail["all_cat"].items() if v=="native" and detail["orig"][k]=="unresolved"}
    opposing=native_leads&detail["sets"]["broad"]
    natives=native_leads-opposing
    catalogue_disputes={k for k in conflicts if detail["all_cat"].get(k)=="introduced"}
    strongest=removals["strict"]
    assert len(base)==413 and len(native_leads)==17 and len(opposing)==4 and len(natives)==13
    assert len(catalogue_disputes)==18 and len(strongest)==48 and catalogue_disputes<=strongest<=conflicts
    assert not (base&natives or base&conflicts or natives&conflicts)
    d,f=load(a.root)
    d=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(d)==42
    nat=f[f.origin_status.eq("native")&f.island_id.isin(d.key)]
    keep=nat[~pd.MultiIndex.from_frame(nat[["island_id","accepted_species"]]).isin(conflicts)]
    ng=keep.groupby("island_id").accepted_species.agg(lambda x:len(genera(x))).to_dict()
    removed=Counter(i for i,_ in conflicts)
    d["new_g"]=d.key.map(ng).fillna(0).astype(int)
    d["new_r"]=d.r-d.key.map(removed).fillna(0).astype(int)
    assert d.new_g.le(d.g).all() and d.new_r.ge(0).all()
    frames={"introduced_only":(base,set()),"plus_catalogue_disputes":(base,catalogue_disputes),
            "plus_strongest_disputes":(base,strongest),"plus_all_disputes":(base,conflicts),
            "plus_native_leads":(base|natives,set()),"plus_all_disputes_and_native_leads":(base|natives,conflicts)}
    rows=[]
    for name,(u,dis) in frames.items():
        uc=Counter(i for i,_ in u);dc=Counter(i for i,_ in dis)
        for n in (10,15):
            eligible=d[(d.g>=n)&(d.donor>=n)&(d.new_g>=n)].copy()
            assert len(eligible)=={10:41,15:35}[n]
            for pct in (50,75):
                q=eligible.copy()
                q["required"]=np.maximum((pct*q.t+99)//100-q.new_r,0)
                q["undisputed_available"]=q.key.map(uc).fillna(0).astype(int)
                q["dispute_available"]=q.key.map(dc).fillna(0).astype(int)
                q["available"]=q.undisputed_available+q.dispute_available
                assert (q.new_r+q.available<=q.t).all()
                q["external"]=np.maximum(q.required-q.available,0)
                current=q[q.required.eq(0)];hyp=q[q.external.eq(0)]
                opt=choose(q)
                slots=select_optimal(q,opt)
                row=dict(frame=name,n=n,resolved_percent=pct,
                         previously_unresolved_leads=len(u),disputed_leads=len(dis),
                         eligible_support=old.support(q),actual_documented_support=old.support(current),
                         hypothetical_candidate_support=old.support(hyp),
                         hypothetical_gate=old.enough(hyp),optimization=opt,allocation_bounds=slots)
                if name=="introduced_only":
                    p=next(x for x in panels if x["scope"]=="all" and x["n"]==n and x["resolved_percent"]==pct)
                    assert row["hypothetical_candidate_support"]==p["hypothetical_candidate_support"]
                    assert row["actual_documented_support"]==p["current_documented_support"]
                    assert opt==p["optimization"]
                rows.append(row)
    for n in (10,15):
        for pct in (50,75):
            r={x["frame"]:x for x in rows if x["n"]==n and x["resolved_percent"]==pct}
            def ext(k):return r[k]["optimization"]["minimum_external_labels"]
            assert ext("introduced_only")>=ext("plus_catalogue_disputes")>=ext("plus_strongest_disputes")>=ext("plus_all_disputes")>=ext("plus_all_disputes_and_native_leads")
            assert ext("introduced_only")>=ext("plus_native_leads")>=ext("plus_all_disputes_and_native_leads")
            assert len({tuple(sorted(x["actual_documented_support"].items())) for x in r.values()})==1
    result=dict(status="conflict_resolution_capacity_only_not_adjudication",prior_non_gift_workload_replayed=True,
                original_parent=928,reference_species=2234,
                native_leads_initial=17,native_leads_conflicting_excluded=4,native_leads_retained=13,
                introduced_leads=413,disputes=100,slots=rows,monotonicity_checks_passed=True,
                new_literal_origin_labels=0,original_status_changed=0,new_effect_fit=False,primary_unchanged=True,
                limits="All determinations conditional on successful review. No new native-genus credit or inferred labels. Previously unresolved determination bounds include external acquisitions. Fixed cohort eligibility, no floral outcome used.")
    prov.write_json(a.output,result)
    print("Conflict-resolution opportunity audit completed; 24 optimum slots and allocation bounds, no origin adoption.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-sensitivity","prior-workload","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Capacity audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
