"""Target-aware source review feasibility, no labels adopted or identities exported."""
import argparse,json,math,traceback,os
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import run_island_b_atomic_sc_recovery as audit
import run_island_b_target_sc_acquisition as target
import run_island_b_native_n15_selection_envelope as env
from run_island_b_native_status_budget import INPUTS, TRAITS, load
from run_island_ab_common_carrier_bridge import GEO_SHA, COV
from island_v2.ferrer_2024_si_traits import download_source_workbook,_safe_source_rows

TARGET_SHA="3421ce7b80d96af0a3af2bb64b8b12e042910beb208527356c3e14e5e9acfeb8"
FERRER_SHA="8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"
N=15

def exact_source_union(a,atomic,universe,old,other):
    S=audit.STAGING
    tasks=[
        ("meyer_archived_candidates",S/"bulk/meyer_2026_reproductive_traits/trait_candidates.csv.gz",audit.packet),
        ("razanajatovo_archived_candidates",S/"bulk/razanajatovo_2016_reproductive_traits/trait_candidates.csv.gz",audit.packet),
        ("bsdb_full_previous_selection_audit",S/"open_web_pilot/bsdb_reproductive_checkpoint_20260811/bsdb_reproductive_selection_audit_20260811.csv.gz",audit.bsdb),
        ("curated_aug21_cumulative_packet",S/"open_web_pilot/ferrer_2024_powo_synonym_checkpoint_20260821/combined_curated_evidence_20260821.csv",audit.packet),
        ("orchid_2025_full_verified_workbook",a.orchid,lambda p:audit.orchid(p,True))]
    expected={r["source"]:r for r in atomic["source_receipts"]}
    assert len(expected)==5 and audit.digest(a.orchid)==audit.ORCHID_SHA
    union=defaultdict(set)
    for name,p,fn in tasks:
        assert audit.digest(p)==expected[name]["input_sha256"]
        m,total,usable,*rest=fn(p)
        assert total==expected[name]["source_rows"] and usable==expected[name]["rows_passing_state_and_reference_screen"]
        for s,v in m.items():
            if s in universe:union[s].update(v)
    leads=audit.conservative(union,universe,old,other)
    assert len(leads)==23 and sum(v=="SC" for v in leads.values())==16
    return union,leads

def source_plan(rows,old,missing,leads,both,gate=(30,10,10),n=N,limit=45):
    # Lexicographic objective: fewest non-source-backed successful species
    # determinations, then fewest selected source-backed reviews. No cost credit
    # is given to an existing lead unless selected in the feasible plan.
    current=target.qualifying(rows,old,n,both)
    maximum=target.qualifying(rows,old|missing,n,both)
    known=target.qualifying(rows,old|leads,n,both)
    z=dict(n=n,frame="both_SC" if both else "focal_SC_original_donor",
           current=target.support(current),all_source_leads_hypothetical=target.support(known),
           all_missing_hypothetical=target.support(maximum))
    if not target.passes(z["all_missing_hypothetical"],gate):
        z.update(status="infeasible_even_if_all_missing_measured");return z,None
    op=target.opportunity(maximum,old,missing,n,both)
    sets=sorted({g for r in op for _,gs in r["sides"] for g in gs})
    candidates=sorted({s for g in sets for s in g});candidate_set=set(candidates)
    m=target.Model();x={s:m.var() for s in candidates};y={g:m.var() for g in sets}
    zi=[m.var() for r in op]
    for g,j in y.items():m.row({j:1,**{x[s]:-1 for s in g}},hi=0)
    for r,j in zip(op,zi):
        for d,gs in r["sides"]:
            if d:m.row({**{y[g]:1 for g in gs},j:-d},lo=0)
    m.row({j:1 for j in zi},lo=gate[0])
    for key,k in (("block",gate[1]),("source",gate[2])):
        groups={g:m.var() for g in sorted({r[key] for r in op})}
        for g,j in groups.items():m.row({j:1,**{v:-1 for r,v in zip(op,zi) if r[key]==g}},hi=0)
        m.row({j:1 for j in groups.values()},lo=k)
    useful=leads&candidate_set
    weight=len(useful)+1
    obj={j:(1 if s in leads else weight) for s,j in x.items()}
    fit=m.fit(obj,limit)
    z.update(useful_missing_species=len(candidates),useful_source_leads=len(useful),solver_status=int(fit.status))
    if fit.x is None:
        z.update(status="no_feasible_plan_returned");return z,None
    take={s for s,j in x.items() if fit.x[j]>.5};external=take-leads;review=take&leads
    q=target.qualifying(rows,old|take,n,both)
    assert target.passes(target.support(q),gate) and take<=missing
    assert np.max(np.abs(fit.x-np.round(fit.x)))<1e-5
    assert abs(fit.fun-(weight*len(external)+len(review)))<1e-5
    z.update(status="lexicographic_optimum_certified" if fit.status==0 else "feasible_not_certified",
        certified=bool(fit.status==0),additional_external_species=len(external),
        selected_source_review_species=len(review),total_successful_species=len(take),
        plan_support=target.support(q),plan_distinct_genera=len(env.groups(take)))
    return z,(take,q)

def ferrer_review(a,universe,old,other,archived):
    # Only the already-reviewed adapter's original pinned workbook; no live
    # name requests, no new taxon reconciliation, no genus-transferred SI.
    info={"status":"not_retrieved_or_identity_failed"}
    if not a.ferrer.is_file():
        try:download_source_workbook(a.ferrer,config_path=audit.REPO/"config/ferrer_2024_si_traits.yml",timeout_seconds=35)
        except Exception as e:info["error_type"]=type(e).__name__
    if not a.ferrer.is_file() or audit.digest(a.ferrer)!=FERRER_SHA:
        return info,None
    safe,excluded=_safe_source_rows(a.ferrer)
    assert {"source_scientific_name","standardized_value","evidence_class","source_citation","source_genus"}<=set(safe)
    states=defaultdict(set);mixed=set();kept=0
    for r in safe.to_dict("records"):
        s=" ".join(str(r["source_scientific_name"]).split())
        if s not in universe or str(r["source_genus"]).strip()!=env.genus(s) or audit.absent(r["source_citation"]):continue
        v=r["standardized_value"]
        if v=="mixed_or_variable":mixed.add(s);continue
        if (v,r["evidence_class"]) not in {("SC","reference_supported_SC"),("SI","phenotype_confirmed_SI")}:continue
        states[s].add(v);kept+=1
    d=audit.conservative(states,universe,old,other|mixed)
    merged=defaultdict(set,{s:set(v) for s,v in archived.items()})
    for s,v in states.items():merged[s].update(v)
    combined=audit.conservative(merged,universe,old,other|mixed)
    info=dict(status="verified_workbook_screened",sha256=FERRER_SHA,
        safe_adapter_rows=len(safe),excluded_adapter_rows=len(excluded),matched_binary_rows=kept,
        matched_binary_species=len(states),matched_partial_state_species=len(mixed),
        missing_atomic_single_state_review_leads=len(d),
        known_state_opposition_or_conflict=sum(s in old and bool(v-{old[s]}) for s,v in states.items()),
        missing_atomic_conflicting_across_sources=sum(s not in old and s not in other and len(v)>1 for s,v in merged.items()),
        combined_review_leads=len(combined))
    return info,combined

def run(a):
    for p,h in INPUTS.items():assert audit.digest(a.root/p)==h
    for p,h in ((a.geo,GEO_SHA),(a.prior_bridge,audit.BRIDGE_SHA),(a.prior_atomic,target.ATOMIC_SHA),
                (a.prior_primary,target.PRIMARY_SHA),(a.prior_target,TARGET_SHA)):assert audit.digest(p)==h
    bridge=json.loads(a.prior_bridge.read_text());atomic=json.loads(a.prior_atomic.read_text())
    previous=json.loads(a.prior_target.read_text())
    assert previous["adopted_traits"]==0 and previous["prior_support_panels_replayed"]==32
    _,f=load(a.root);assert len(f)==81635
    led=pd.read_csv(a.root/next(iter(INPUTS)),dtype=str)
    strict=led[led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.astype(str).str.contains("|",regex=False)]
    t=strict[strict.trait_name.isin(TRAITS)]
    assert not t.duplicated(["accepted_species","trait_name"]).any()
    tr=t.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr);universe=set(tr.index)
    sc=strict[strict.accepted_species.isin(universe)&strict.trait_name.eq("self_incompatibility")&strict.normalized_value.isin(audit.STATES)]
    assert not sc.duplicated("accepted_species").any()
    old=sc.set_index("accepted_species").normalized_value.to_dict();assert len(old)==759
    raw=led[led.accepted_species.isin(universe)&led.trait_name.eq("self_incompatibility")]
    other=set(raw.loc[audit.nonempty(raw.normalized_value),"accepted_species"])-set(old);missing=universe-set(old)-other
    assert len(other)==12 and len(missing)==1463
    archived,leads=exact_source_union(a,atomic,universe,old,other)
    p=audit.coverage_frames(a,f,ref,set(old),set(old)|set(leads),bridge)
    assert p==atomic["support_panels"]
    ferrer,combined=ferrer_review(a,universe,old,other,archived)
    if combined is not None:
        ferrer["new_review_leads_vs_archived"]=len(set(combined)-set(leads))
        ferrer["previous_leads_held_by_new_conflict"]=len(set(leads)-set(combined))
    geo=pd.read_csv(a.geo,usecols=["island_id","analysis_regime","spatial_block",*COV]).set_index("island_id")
    s=pd.read_csv(a.root/list(INPUTS)[3],usecols=["island_id","source_mode","source_rank","entity_ID"])
    s=s[s.island_id.isin(f.island_id)&s.source_mode.eq("geo_k5")&s.source_rank.between(1,5)]
    donors=s.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    m=pd.read_csv(a.root/list(INPUTS)[4],usecols=["entity_ID","work_species"])
    gift=m[m.work_species.isin(universe)].groupby("entity_ID").work_species.agg(set).to_dict()
    rows=[]
    for i,q in f.groupby("island_id",sort=True):
        if i not in geo.index or geo.at[i,"analysis_regime"]!="tropical" or not np.isfinite(geo.loc[i,COV].to_numpy(float)).all():continue
        names=set(q.accepted_species);nat=set(q.loc[q.origin_status.eq("native"),"accepted_species"])
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        dn=set().union(*(gift.get(k,set()) for k in ds))-names
        if min(len(env.groups(nat)),len(env.groups(dn)))<N:continue
        rows.append(dict(key=i,focal=nat,donor=dn,block=str(geo.at[i,"spatial_block"]),source=int(ds[0])))
    assert len(rows)==36
    frames={"archived_23":leads}
    if combined is not None:frames["archived_plus_verified_ferrer"]=combined
    panels=[];plans={}
    for name,values in frames.items():
        for both in (False,True):
            z,plan=source_plan(rows,set(old),missing,set(values),both)
            orig=next(v for v in previous["panels"] if v["n"]==N and v["frame"]==z["frame"])
            assert z["current"]==orig["current"] and z["all_missing_hypothetical"]==orig["all_missing_hypothetical"]
            z["source_frame"]=name;z["source_leads"]=len(values);z["original_certified_minimum"]=orig["minimum_successful_species"]
            if plan is not None:
                take,q=plan
                z["plan_rare_centers"]=audit.center_count(ref,set(old)|take)
                plans[name+("_both" if both else "_focal")]=plan
            panels.append(z)
    if a.private_dir is not None:target.private_queue(a.private_dir,plans,ref,set(old),missing)
    out=dict(status="source_target_feasibility_no_adoption",prior_23_reconstructed=True,prior_32_panels_replayed=True,
        ferrer=ferrer,panels=panels,adopted_traits=0,origin_changes=0,new_effect_fits=0,
        protected_identifiers_exported=False,private_queue_generated=a.private_dir is not None,
        limitations="Lexicographic plan minimizes not-yet-source-backed successful species determinations then selected review leads. Sources are candidates pending original experimental and taxonomic adjudication; no probability of successful acquisition is estimated. No new origin or effect; fixed documented-native support gate only.")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("Target-aware source feasibility complete. No species names exported.")

def fixture():
    rows=[dict(key=1,focal={"A a","A b","B a"},donor={"X a"},block="b1",source=1),
          dict(key=2,focal={"A a","A b","C a"},donor={"X a"},block="b2",source=2)]
    z,p=source_plan(rows,{"B a","C a","X a"},{"A a","A b"},{"A b"},False,gate=(2,2,2),n=2,limit=5)
    assert z["certified"] and z["additional_external_species"]==0 and z["selected_source_review_species"]==1 and p[0]=={"A b"}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior-bridge","prior-atomic","prior-primary","prior-target","orchid","ferrer","output","private-dir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Source-priority optimization fixture passed")
        else:
            if a.private_dir is not None and (os.environ.get("CI") or os.environ.get("GITHUB_ACTIONS")):raise ValueError("private output forbidden in CI")
            run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Target source audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
