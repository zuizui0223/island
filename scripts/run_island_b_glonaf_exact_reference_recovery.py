"""Recover only an identical reference metadata duplicate; original roster unchanged."""
from __future__ import annotations
import argparse,hashlib,json,traceback
from pathlib import Path
from collections import Counter
import pandas as pd
import numpy as np
import run_island_b_origin_dispute_provenance as prov
import run_island_b_source_assisted_sensitivity as sens
import run_island_b_glonaf_priority_status as gl
import island_b_status_frame_core as old
from run_island_b_native_status_budget import load,genera
from run_island_b_source_available_support import choose
TRIAGE_SHA="814cc9ef05f6623769d387d21f4deb5bf5d53279caa08cff8c8544007b050739"
REF_AUDIT_SHA="0272e8755f54e12846b7b3fb05710a640df6aea5d5fc8acf8e53ddd5bc9ce9c0"
def pairset(x):return set(zip(x.island_id,x.accepted_species))
def summarize_budget(root,candidates,removed,scope):
    d,f=load(root)
    d=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(d)==42
    nat=f[f.origin_status.eq("native")&f.island_id.isin(d.key)]
    nat=nat[~pd.MultiIndex.from_frame(nat[["island_id","accepted_species"]]).isin(removed)]
    ng=nat.groupby("island_id").accepted_species.agg(lambda a:len(genera(a))).to_dict()
    k=Counter(i for i,_ in removed);counts=Counter(i for i,_ in candidates)
    d["new_g"]=d.key.map(ng).fillna(0).astype(int)
    d["new_r"]=d.r-d.key.map(k).fillna(0).astype(int)
    assert d.new_g.le(d.g).all() and d.new_r.ge(0).all()
    panels=[]
    for n in (10,15):
        for pct in (50,75):
            q=d[(d.g>=n)&(d.donor>=n)&(d.new_g>=n)].copy()
            q["required"]=np.maximum((pct*q.t+99)//100-q.new_r,0)
            q["available"]=q.key.map(counts).fillna(0).astype(int)
            q["external"]=np.maximum(q.required-q.available,0)
            assert (q.new_r+q.available<=q.t).all()
            p=dict(scope=scope,n=n,resolved_percent=pct,removed_native_pairs=len(removed),
                eligible_support=old.support(q),actual_support=old.support(q[q.required.eq(0)]),
                hypothetical_support=old.support(q[q.external.eq(0)]),
                optimization_feasible=old.enough(q),minimum_external_labels=None)
            if p["optimization_feasible"]:
                p["optimization"]=choose(q)
                p["minimum_external_labels"]=p["optimization"]["minimum_external_labels"]
            panels.append(p)
    return panels

def main(a):
    prev=sens.read_verified(a.prior_glonaf,sens.PREV_GLO)
    sr=sens.read_verified(a.prior_sensitivity,prov.PREV_SENS)
    tr=sens.read_verified(a.prior_triage,TRIAGE_SHA)
    ra=sens.read_verified(a.prior_reference_audit,REF_AUDIT_SHA)
    assert ra["all_current_duplicate_groups_identical"] and not ra["protected_data_read"]
    ca,co,cf,review,detail=prov.review_details(a.root,a.folder,a.poly,a.pdf,prev)
    assert review==sr["source_review"] and len(co)==len(cf)==100 and len(ca["broad_union"])==413
    old_budget=summarize_budget(a.root,ca["broad_union"],cf,"old_all_disputed")
    for p in old_budget:
        ref=next(x for x in tr["remaining_support_budget"] if x["scope"]=="all" and x["n"]==p["n"] and x["resolved_percent"]==p["resolved_percent"])
        assert p["minimum_external_labels"]==ref["minimum_external_labels"]
        assert p["hypothetical_support"]==ref["hypothetical_candidate_support"]
        assert p["actual_support"]==ref["current_documented_support"]
    print("Original disputes and acquisition budgets replayed",flush=True)
    # Do not normalize non-key fields before testing identical duplicate rows.
    data={k:gl.table(a.folder,k) for k in ("flora2","taxon_wcvp","list","reference","region")}
    raw=data["reference"]
    normids=raw.id.map(gl.idstr)
    dup=raw[normids.duplicated(keep=False)].copy()
    assert len(dup)==2 and dup.id.map(gl.idstr).nunique()==1
    exact=bool(len(dup.drop_duplicates())==1)
    result=dict(status="reference_duplicate_integrity_diagnostic",old_support_replay=True,
        old_budget=old_budget,duplicate_metadata_exact=exact,original_status_changed=0,
        new_literal_origin_labels=0,new_effect_fit=False,primary_unchanged=True)
    if not exact:
        result["status"]="not_identical_raw_fields_original_exclusion_retained"
        prov.write_json(a.output,result);return
    key=gl.idstr(dup.id.iloc[0])
    data["reference"]=raw.drop_duplicates().copy()
    assert len(data["reference"])==371
    audit={}
    fl,ts=gl.public_join(data,audit,a.folder)
    recovered=fl[fl.ref_id.eq(key)].copy()
    assert len(fl)-len(recovered)==340759 and len(recovered)<=8512
    tx,ls,rf,reg=(ts[k] for k in ("taxon_wcvp","list","reference","region"))
    refs=gl.bibliography(rf)
    maps=detail["maps"]
    mp=maps[["entity_ID","island_id","strong"]].rename(columns={"entity_ID":"region_id"})
    mp["region_id"]=mp.region_id.map(gl.idstr)
    x=recovered[recovered.region_id.isin(mp.region_id)].merge(mp,on="region_id",validate="many_to_one")
    x=x.merge(ls[["id","region_id","ref_id","taxon_group_id","naturalized_explicit_id","casuals_listed","cultivated_listed"]].rename(columns={"id":"list_id","region_id":"list_region","ref_id":"list_ref"}),on="list_id",validate="many_to_one")
    assert x.region_id.eq(x.list_region).all() and x.ref_id.eq(x.list_ref).all()
    fields=["id","taxa_accepted","wcvp_taxon_status","wcvp_taxon_rank","accepted_plant_name_id","taxon_corrected","taxon_orig","taxa_and_authors_accepted"]
    x=x.merge(tx[fields].rename(columns={"id":"taxon_wcvp_id"}),on="taxon_wcvp_id",validate="many_to_one")
    before_taxon=len(x)
    good=x.wcvp_taxon_status.str.casefold().eq("accepted")&x.wcvp_taxon_rank.str.casefold().eq("species")&x.accepted_plant_name_id.ne("")&x.accepted_plant_name_id.ne("NA")&x.taxa_accepted.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+")
    x=x[good].copy();x["accepted_species"]=x.taxa_accepted
    x["exact_source_name"]=x.taxon_corrected.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_corrected.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["raw_name_exact"]=x.taxon_orig.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_orig.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["strict_list"]=x.naturalized_explicit_id.eq("1")&x.casuals_listed.eq("0")&x.cultivated_listed.eq("0")&x.taxon_group_id.isin(["1","2","3"])
    x["reference_class"]=x.ref_id.map(refs)
    y=x.merge(detail["all_f"][["island_id","accepted_species","origin_status"]],on=["island_id","accepted_species"],how="inner",validate="many_to_one")
    both=pd.concat([detail["y"],y],ignore_index=True)
    oldsets=detail["sets"]
    bs=pairset(both)
    assert oldsets["broad"]<=bs
    origin=detail["orig"];unknown={k for k,v in origin.items() if v=="unresolved"}
    cat=detail["all_cat"]
    cat_i={k for k,v in cat.items() if v=="introduced"}
    cat_n={k for k,v in cat.items() if v=="native"}
    conflict=cat_n&bs
    assert review["within_catalogue_conflicts_on_unknown"]==0
    revised_conflicts={k for k,v in origin.items() if v=="native" and k in (cat_i|bs)}
    assert co<=revised_conflicts
    scope_sets={"broad":bs,
        "strong_strict":pairset(both[both.strong&both.strict_list]),
        "strong_strict_exact":pairset(both[both.strong&both.strict_list&both.exact_source_name]),
        "strong_strict_verbatim":pairset(both[both.strong&both.strict_list&both.raw_name_exact&both.reference_class.ne("unknown")])}
    panels=[];scope_summary={}
    for label,pairs0 in scope_sets.items():
        new=((cat_i|pairs0)&unknown)-conflict
        scope_summary[label]=dict(candidate_pairs=len(new),added_vs_old_broad=len(new-ca["broad_union"]),lost_vs_old_broad=len(ca["broad_union"]-new))
        panels.extend(summarize_budget(a.root,new,revised_conflicts,label+"_all_revised_disputed"))
    revised=((cat_i|bs)&unknown)-conflict
    result.update(status="exact_duplicate_reference_recovery_review_only",
        public_flora_rows_before=340759,public_flora_rows_after=len(fl),
        restored_public_rows=len(recovered),restored_local_geometry_source_rows=before_taxon,
        restored_local_species_source_rows=len(x),restored_original_roster_source_rows=len(y),
        restored_original_roster_pairs=len(pairset(y)),restored_new_unknown_pairs=len((pairset(y)&unknown)-oldsets["broad"]),
        old_disputed_native_pairs=len(co),revised_disputed_native_pairs=len(revised_conflicts),
        additional_known_native_conflicts=len(revised_conflicts-co),
        old_broad_candidate_pairs=len(ca["broad_union"]),revised_broad_candidate_pairs=len(revised),
        additional_broad_candidate_pairs=len(revised-ca["broad_union"]),
        removed_prior_broad_candidate_pairs=len(ca["broad_union"]-revised),
        all_source_conflicting_unresolved_pairs=len(conflict&unknown),
        scope_summary=scope_summary,revised_budget=panels,
        limits="Exact duplicate metadata recovery only; no independent biological evidence or accepted origin labels. Candidate supply is hypothetical.")
    prov.write_json(a.output,result)
    print("Exact duplicate recovery and revised acquisition budgets complete",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-sensitivity","prior-triage","prior-reference-audit","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:main(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Duplicate recovery stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
