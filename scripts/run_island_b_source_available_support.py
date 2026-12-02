"""Outcome-blind source-available support optimization. Review-only, no promotion."""
import argparse, json, hashlib
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix
from shapely.geometry import Point
from run_island_b_native_status_budget import load
from run_island_b_priority_gift_source import priorities,support
from run_island_b_west_indies_catalogue import ANCHORS,read_pdf

def choose(q):
    # All original qualified islands remain. Candidate availability is
    # an optimistic constraint, not a verified origin or a random sample.
    B=sorted(q.block.unique());S=sorted(q.source.unique())
    n,b,s=len(q),len(B),len(S);dim=n+b+s
    assert n>=30 and b>=10 and s>=10
    A=lil_matrix((3+b+s,dim),dtype=float)
    lo=np.full(3+b+s,-np.inf);hi=np.full(3+b+s,np.inf)
    A[0,:n]=1;lo[0]=hi[0]=30
    A[1,n:n+b]=1;lo[1]=10
    A[2,n+b:]=1;lo[2]=10
    for j,g in enumerate(B):
        A[3+j,np.flatnonzero(q.block.to_numpy()==g)]=-1
        A[3+j,n+j]=1;hi[3+j]=0
    for j,g in enumerate(S):
        A[3+b+j,np.flatnonzero(q.source.to_numpy()==g)]=-1
        A[3+b+j,n+b+j]=1;hi[3+b+j]=0
    lower=np.zeros(dim);lower[np.flatnonzero(q.required.to_numpy()==0)]=1
    scale=int(q.required.sum())+1
    c=np.r_[q.external.to_numpy()*scale+q.required.to_numpy(),np.zeros(b+s)]
    fit=milp(c,integrality=np.ones(dim),bounds=Bounds(lower,np.ones(dim)),
            constraints=LinearConstraint(A.tocsr(),lo,hi),options={"mip_rel_gap":0.0,"time_limit":30})
    if fit.status!=0:raise RuntimeError("optimal solution not certified")
    z=q.iloc[np.flatnonzero(fit.x[:n]>.5)]
    sup=support(z);assert sup["islands"]==30 and sup["blocks"]>=10 and sup["sources"]>=10
    assert set(q.loc[q.required.eq(0),"key"])<=set(z.key)
    ext=int(z.external.sum());req=int(z.required.sum())
    assert abs(fit.fun-(ext*scale+req))<1e-5 and fit.mip_gap<1e-9
    return dict(selected_support=sup,minimum_external_labels=ext,total_required_new_labels=req,
                candidate_quota_capacity=req-ext,selected_additional_islands=int(z.required.gt(0).sum()),
                selected_islands_fully_covered_by_candidates=int((z.required.gt(0)&z.external.eq(0)).sum()),
                solver_optimal=True)

def summarize(d,scope,counts):
    out=[]
    for n,expected in ((10,42),(15,36)):
        eligible=d[(d.region=="tropical")&(d.g>=n)&(d.donor>=n)].copy()
        assert len(eligible)==expected
        for p in (50,75):
            q=eligible.copy()
            q["required"]=np.maximum((p*q.t+99)//100-q.r,0)
            q["available"]=q.key.map(counts).fillna(0).astype(int)
            q["external"]=np.maximum(q.required-q.available,0)
            current=q[q.required.eq(0)];hyp=q[q.external.eq(0)]
            if n==15 and p==50:assert support(current)=={"islands":17,"blocks":8,"sources":9}
            out.append(dict(scope=scope,n=n,resolved_percent=p,eligible_support=support(q),
                current_support=support(current),hypothetical_all_candidate_support=support(hyp),
                hypothetical_gate=bool(len(hyp)>=30 and hyp.block.nunique()>=10 and hyp.source.nunique()>=10),
                all_additional_islands_with_some_candidates=int((q.required.gt(0)&q.available.gt(0)).sum()),
                all_additional_islands_fully_covered=int((q.required.gt(0)&q.external.eq(0)).sum()),
                all_eligible_quota_capacity=int(q[["required","available"]].min(axis=1).sum()),
                optimization=choose(q)))
    return out

def run(root,pdf,poly,out):
    q,u,f,priority=priorities(root);d,ff=load(root)
    assert len(f)==81635 and len(ff)==81635
    geo=gpd.read_file(poly).to_crs(4326);assert len(geo)==8265 and geo.island_id.is_unique and set(f.island_id)<=set(geo.island_id)
    entries,rec=read_pdf(pdf);assert all(rec["public_example_checks"].values())
    mp={}
    for place,(lon,lat,area) in ANCHORS.items():
        hit=geo[geo.geometry.contains(Point(lon,lat))]
        if len(hit)==1 and .75<=float(hit.area_km2.iloc[0])/area<=1.25:mp[hit.island_id.iloc[0]]=place
    assert len(mp)==18
    elig=set(d.loc[(d.region=="tropical")&(d.g>=10)&(d.donor>=10),"key"])
    positive={};conflicts=0;known_same=known_diff=0
    for row in f[f.island_id.isin(elig)].itertuples():
        place=mp.get(row.island_id)
        if not place:continue
        vals={v for pl,v in entries.get(row.accepted_species,set()) if pl==place}
        if len(vals)>1:
            if row.origin_status=="unresolved":conflicts+=1
            continue
        if len(vals)!=1:continue
        v=next(iter(vals))
        if row.origin_status=="unresolved":positive[(row.island_id,row.accepted_species)]=v
        elif row.origin_status==v:known_same+=1
        else:known_diff+=1
    subset={k:v for k,v in positive.items() if k[0] in set(q.key)}
    counts=Counter(k[0] for k in subset)
    assert len(subset)==99 and sum(v=="introduced" for v in subset.values())==91
    assert sum(min(int(x.cost),counts[x.key]) for x in q.itertuples())==35
    a=Counter(k[0] for k in positive)
    r=summarize(d,"catalogue_all_nonconflicting_review_candidates",a)
    r+=summarize(d,"catalogue_introduced_only_review_candidates",Counter(k[0] for k,v in positive.items() if v=="introduced"))
    result=dict(status="source_available_support_review_only",reference_species=2234,original_parent=928,
       catalogue_public_example_checks=rec["public_example_checks"],catalogue_priority_candidates_replayed=99,
       catalogue_priority_quota_replayed=35,all_native_eligible_n10_review_candidates=len(positive),
       candidate_status_counts=dict(Counter(positive.values())),conflicting_unresolved_pairs=conflicts,
       all_n10_eligible_known_label_agreement=known_same,all_n10_eligible_known_label_disagreement=known_diff,
       results=r,no_new_labels=True,no_new_traits=True,no_new_effect_fit=True,
       limitations="Review candidates only, source availability selected rather than trait outcomes; no inference about full literal native flora or unbiased cohort.")
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")
    print("All eligible support and external label budget diagnostics complete")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","pdf","poly","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.root,a.pdf,a.poly,a.output)
    except Exception as e:raise SystemExit("Support audit stopped: "+type(e).__name__) from None
