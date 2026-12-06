"""Target-led original-source pointer recovery, not automatic SC/SI adoption."""
import argparse,json,math,traceback,os,csv,io,hashlib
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
from island_b_private_origin_review import ensure_private_destination,write_private_text

TARGET_SHA="3421ce7b80d96af0a3af2bb64b8b12e042910beb208527356c3e14e5e9acfeb8"
FERRER_SHA="8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"
N=15
SOURCE_PLAN_SHA="928052df19d6d88b1962b2d62889482a3deadb4e4324cb7fc36490fd6dd21912"
MEYER_INPUT_SHA="d6f30a8ad728a3b1b3c8ac5a5143fb935ffc64a38ce06708f6f2df4331737647"
REVIEW_SHA="5f91ae2c17d7582e6901d3574fefc57127e29f6ca1615d65ced08340af0418ed"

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


def pointer(s,kind,state,locator,reference):
    return dict(species=s,source_kind=kind,literal_state=state,
                source_locator=locator,source_reference=reference,
                original_experiment_verified=False,decision="unreviewed")

def read_meyer(p,targets):
    assert audit.digest(p)==MEYER_INPUT_SHA
    rows=[];source_total=0;matched=set();nonbinary=set()
    book=pd.ExcelFile(p)
    for sheet in book.sheet_names:
        f=pd.read_excel(book,sheet_name=sheet,dtype=object).fillna("")
        k={audit.text(c).casefold():c for c in f}
        if not {"ref","genus_species","mating_system"}<=set(k):continue
        source_total+=len(f)
        for idx,r in f.iterrows():
            sp=audit.text(r[k["genus_species"]]).replace("_"," ")
            if sp not in targets:continue
            ref=audit.text(r[k["ref"]]);state=audit.text(r[k["mating_system"]]).upper()
            if audit.absent(ref):continue
            matched.add(sp)
            if state not in {"SC","SI"}:
                if state and not audit.absent(state):nonbinary.add(sp)
                continue
            cite=audit.text(r[k["citation"]]) if "citation" in k else ""
            rows.append(pointer(sp,"meyer_original_source_block",state,
                "Input_Data_MS.xlsx@3d57315fe77097fe582025b884917550139801e8:"+sheet+":"+str(idx+2),
                ref+(" | "+cite if cite else "")))
    return rows,dict(source_rows=source_total,exact_target_name_mentions=len(matched),
        nonbinary_target_mentions=len(nonbinary),binary_pointer_rows=len(rows),
        binary_pointer_species=len({r["species"] for r in rows}),
        limits="Literal raw SC/SI and source-block citation only; source-specific methods not adjudicated."),nonbinary

def read_review_frame(f,targets):
    required={"candidate_id","accepted_species","trait_name","normalized_value","review_decision","pmcid","doi","content_sha256","source_url"}
    assert required<=set(f)
    assert not f.candidate_id.duplicated().any()
    rows=[];target_rows=0
    # Explicit row predicates: an empty exact-target match is a valid result,
    # not a dtype-dependent bitwise boolean operation on an empty Series.
    import re
    for r in f.to_dict("records"):
        if r["accepted_species"] not in targets or r["trait_name"]!="self_incompatibility":continue
        target_rows+=1
        if r["review_decision"] not in {"accepted","corrected_and_accepted","corroborating_not_counted"}:continue
        if r["normalized_value"] not in {"SC","SI"}:continue
        if re.fullmatch(r"[a-f0-9]{64}",str(r["content_sha256"])) is None:continue
        if audit.absent(r["doi"]) and audit.absent(r["pmcid"]):continue
        ref=("https://doi.org/"+r["doi"]) if not audit.absent(r["doi"]) else r["source_url"]
        rows.append(pointer(r["accepted_species"],"historical_fulltext_review",r["normalized_value"],
                    r["candidate_id"]+" | "+r["content_sha256"],ref))
    return rows,dict(source_rows=len(f),target_rows=target_rows,retained_reviewed_rows=len(rows),
        retained_reviewed_species=len({r["species"] for r in rows}),other_target_rows=target_rows-len(rows),
        limits="Previously recorded review decisions, not new human or experimental verification.")

def read_review(p,targets):
    assert audit.digest(p)==REVIEW_SHA
    return read_review_frame(pd.read_csv(p,dtype=str).fillna(""),targets)

def archived_pointers(a,targets):
    # Reuse the exact screened source-side records. For traceability we include
    # only reference pointers, not copyrighted article excerpts.
    S=audit.STAGING
    tasks=[("meyer_archived_candidates",S/"bulk/meyer_2026_reproductive_traits/trait_candidates.csv.gz"),
           ("razanajatovo_archived_candidates",S/"bulk/razanajatovo_2016_reproductive_traits/trait_candidates.csv.gz"),
           ("curated_aug21_cumulative_packet",S/"open_web_pilot/ferrer_2024_powo_synonym_checkpoint_20260821/combined_curated_evidence_20260821.csv")]
    rows=[]
    for kind,p in tasks:
        f=audit.read(p);v="normalized_value" if "normalized_value" in f else "standardized_value"
        q=f[f.accepted_species.isin(targets)&f.trait_name.eq("self_incompatibility")&f[v].isin(audit.STATES)]
        for idx,r in q.iterrows():
            cite=r.get("source_citation","")
            if audit.absent(cite):continue
            rows.append(pointer(r.accepted_species,kind,r[v],str(r.get("source_record_id",idx+2)),str(cite)))
    f=audit.read(S/"open_web_pilot/bsdb_reproductive_checkpoint_20260811/bsdb_reproductive_selection_audit_20260811.csv.gz")
    q=f[f.tnrs_Sciname.isin(targets)&f.BreedingSys.isin(audit.STATES)]
    for idx,r in q.iterrows():
        if audit.absent(r["bs.Source"]):continue
        rows.append(pointer(r.tnrs_Sciname,"BSdb_original_source_key",r.BreedingSys,
            "selection_audit:"+str(idx+2),str(r["bs.Source"])))
    f=pd.read_excel(a.orchid,sheet_name="species",dtype=object).fillna("")
    names=(f.genus.map(audit.text).replace("",pd.NA).ffill().fillna("")+" "+f.species.map(audit.text)).str.strip()
    for idx,r in f[names.isin(targets)].iterrows():
        if audit.absent(r["references"]):continue
        for state in ("SC","SI"):
            if audit.orchid_flag(r[state],state) is True:
                rows.append(pointer(names.loc[idx],"Ackerman_2025_reference",state,
                    "Pollination List Thru 2025.xlsx:species:"+str(idx+2),audit.text(r["references"])))
    safe,_=_safe_source_rows(a.ferrer)
    for r in safe.itertuples(index=False):
        sp=audit.text(r.source_scientific_name)
        if sp in targets and not audit.absent(r.source_citation):
            rows.append(pointer(sp,"Ferrer_2024_reference",r.standardized_value,
               "mcae056 workbook:source_row:"+str(r.row_number),str(r.source_citation)))
    return rows

def merge_review_opportunity(targets,archived,combined,raw,review,mixed,nonbinary):
    # Old conflicting/partial-state species stay held. Raw source flags are
    # discovery pointers, never newly accepted evidence. A consistent literal
    # pointer is not the same as an experiment or obtainable determination.
    allstates=defaultdict(set,{s:set(v) for s,v in archived.items()})
    for r in raw+review:
        allstates[r["species"]].add(r["literal_state"])
    held=set(mixed)|{s for s,v in allstates.items() if len(v)>1}
    held|={s for s in nonbinary if s not in combined}
    raw_names={r["species"] for r in raw+review}
    added={s for s in targets&raw_names if s not in combined and s not in held and len(allstates[s])==1}
    retained=set(combined)-held
    return retained,added,held&targets

def write_queue(path,plans,pointers,ref,old,stable,discovery):
    # Use the stricter existing owner-local guard and exclusive private writes.
    path=ensure_private_destination(path,audit.REPO)
    files={}
    for tag,(names,q) in plans.items():
        records=[]
        for sp in sorted(names):
            g=env.genus(sp)
            records.append(dict(species=sp,genus=g,
                priority="previous_consistent_lead" if sp in stable else "new_pointer_only" if sp in discovery else "no_screened_pointer",
                focal_islands_helped=sum(sp in r["focal"] and g not in target.measured_genera(r["focal"],old) for r in q),
                donor_islands_helped=sum(sp in r["donor"] and g not in target.measured_genera(r["donor"],old) for r in q),
                rare_profile=bool(ref.rare["species"][ref.ids[sp]]),decision="unreviewed",SC_or_SI="",
                primary_reference="",species_identity_verified="",self_cross_experiment_verified="",opposing_evidence_reviewed="",reviewer="",review_date=""))
        records.sort(key=lambda r:(r["priority"]=="no_screened_pointer",-r["focal_islands_helped"],-r["donor_islands_helped"],r["species"]))
        files[tag+".csv"]=pd.DataFrame(records).to_csv(index=False)
        use=[r for r in pointers if r["species"] in names]
        files[tag+"_source_pointers.jsonl"]="".join(json.dumps(r,ensure_ascii=False,sort_keys=True,allow_nan=False)+"\n" for r in use)
    receipt=dict(status="owner_local_review_packet_unadjudicated",complete=True,decisions_prefilled=0,
      adopted_traits=0,files={k:hashlib.sha256(v.encode("utf-8")).hexdigest() for k,v in files.items()})
    path.mkdir(mode=0o700)
    for k,v in files.items():write_private_text(path/k,v)
    write_private_text(path/"MANIFEST.json",json.dumps(receipt,indent=2)+"\n")


def run(a):
    for p,h in INPUTS.items():assert audit.digest(a.root/p)==h
    for p,h in ((a.geo,GEO_SHA),(a.prior_bridge,audit.BRIDGE_SHA),(a.prior_atomic,target.ATOMIC_SHA),
                (a.prior_primary,target.PRIMARY_SHA),(a.prior_target,TARGET_SHA)):assert audit.digest(p)==h
    bridge=json.loads(a.prior_bridge.read_text());atomic=json.loads(a.prior_atomic.read_text())
    previous=json.loads(a.prior_target.read_text())
    assert audit.digest(a.prior_source)==SOURCE_PLAN_SHA
    source_prior=json.loads(a.prior_source.read_text())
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
    assert combined is not None and len(combined)==14 and ferrer["status"]=="verified_workbook_screened"
    # Preserve Ferrer partial states and contradictory binary states explicitly.
    fs,_=_safe_source_rows(a.ferrer);mixed=set();fu=defaultdict(set,{s:set(v) for s,v in archived.items()})
    for r in fs.itertuples(index=False):
        sp=audit.text(r.source_scientific_name)
        if sp not in universe or str(r.source_genus).strip()!=env.genus(sp) or audit.absent(r.source_citation):continue
        if r.standardized_value=="mixed_or_variable":mixed.add(sp)
        elif (r.standardized_value,r.evidence_class) in {("SC","reference_supported_SC"),("SI","phenotype_confirmed_SI")}:fu[sp].add(r.standardized_value)
    op=target.opportunity(rows,set(old),missing,N,True)
    targets={sp for r in op for _,gs in r["sides"] for g in gs for sp in g}
    assert len(targets)==333
    raw,raw_info,nonbinary=read_meyer(a.meyer,targets)
    review_path=audit.REPO/"data/v2/staging/traits/direct_llm_pilot/20260807_europe_pmc_reproduction_integrated/fulltext_candidate_review.csv.gz"
    reviewed,review_info=read_review(review_path,targets)
    stable,discovery,held=merge_review_opportunity(targets,fu,combined,raw,reviewed,mixed,nonbinary)
    frames={"archived_plus_verified_ferrer":set(combined),
            "consistent_pointer_opportunity":stable|discovery}
    panels=[];plans={}
    for name,values in frames.items():
        for both in (False,True):
            z,plan=source_plan(rows,set(old),missing,set(values),both)
            orig=next(v for v in previous["panels"] if v["n"]==N and v["frame"]==z["frame"])
            assert z["current"]==orig["current"] and z["all_missing_hypothetical"]==orig["all_missing_hypothetical"]
            z["source_frame"]=name;z["source_leads"]=len(values);z["original_certified_minimum"]=orig["minimum_successful_species"]
            if name=="archived_plus_verified_ferrer":
                oldp=next(p for p in source_prior["panels"] if p["source_frame"]==name and p["frame"]==z["frame"])
                for k in ("current","all_source_leads_hypothetical","additional_external_species","selected_source_review_species","total_successful_species"):
                    assert z[k]==oldp[k]
            if plan is not None:
                take,q=plan
                z["selected_previous_consistent_leads"]=len(take&stable)
                z["selected_new_pointer_only"]=len(take&discovery)
                z["plan_rare_centers"]=audit.center_count(ref,set(old)|take)
                plans[name+("_both" if both else "_focal")]=plan
            panels.append(z)
    # Owner-local packet includes original reference pointers and retains
    # discovery-only provenance separately; CI never writes these records.
    if a.private_dir is not None:
        selected=set().union(*(p[0] for p in plans.values()))
        pointers=archived_pointers(a,selected)+[r for r in raw+reviewed if r["species"] in selected]
        write_queue(a.private_dir,plans,pointers,ref,set(old),stable,discovery)
    out=dict(status="targeted_original_source_pointer_recovery_no_adoption",prior_23_reconstructed=True,prior_32_panels_replayed=True,
        fixed_useful_targets=len(targets),raw_meyer=raw_info,historical_fulltext=review_info,
        previous_consistent_leads=len(combined),retained_consistent_leads=len(stable),
        new_consistent_discovery_pointer_species=len(discovery),target_species_held=len(held),
        previous_useful_leads_held_by_new_screen=len((set(combined)&targets)-stable),
        ferrer=ferrer,panels=panels,adopted_traits=0,origin_changes=0,new_effect_fits=0,
        protected_identifiers_exported=False,private_queue_generated=a.private_dir is not None,
        limitations="Pointer opportunity assumes successful original-experiment review, not confirmed evidence or obtainable states. Raw Meyer labels require source-specific method review; previous fulltext review is historical not newly human verified. Nonbinary and contradictory flags held conservatively. No new origin or effect; no public source-linked identities.")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("Target-aware source feasibility complete. No species names exported.")

def fixture():
    rows=[dict(key=1,focal={"A a","A b","B a"},donor={"X a"},block="b1",source=1),
          dict(key=2,focal={"A a","A b","C a"},donor={"X a"},block="b2",source=2)]
    z,p=source_plan(rows,{"B a","C a","X a"},{"A a","A b"},{"A b"},False,gate=(2,2,2),n=2,limit=5)
    assert z["certified"] and z["additional_external_species"]==0 and z["selected_source_review_species"]==1 and p[0]=={"A b"}
    p=pointer("A a","test","SC","row","ref")
    stable,add,held=merge_review_opportunity({"A a","B a"},{"B a":{"SC","SI"}},{},[p,pointer("B a","test","SC","row","ref")],[],set(),set())
    assert stable==set() and add=={"A a"} and held=={"B a"}
    f=pd.DataFrame([dict(candidate_id="toy",accepted_species="A a",trait_name="self_incompatibility",normalized_value="SC",review_decision="accepted",pmcid="PMC1",doi="",content_sha256="a"*64,source_url="https://example.org")])
    x,z=read_review_frame(f,{"B a"});assert not x and z["target_rows"]==0
    x,z=read_review_frame(f,{"A a"});assert len(x)==1 and z["retained_reviewed_species"]==1
    f.loc[0,"review_decision"]="rejected"
    x,z=read_review_frame(f,{"A a"});assert not x and z["other_target_rows"]==1

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior-bridge","prior-atomic","prior-primary","prior-target","prior-source","orchid","ferrer","meyer","output","private-dir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Source-priority optimization fixture passed")
        else:
            if a.private_dir is not None and (os.environ.get("CI") or os.environ.get("GITHUB_ACTIONS")):raise ValueError("private output forbidden in CI")
            run(a)
    except Exception as e:
        frames=traceback.extract_tb(e.__traceback__)
        # File/function/line diagnostics only; never include exception data or rows.
        where=" -> ".join(Path(f.filename).name+":"+str(f.lineno)+":"+f.name for f in frames[-8:])
        raise SystemExit("Target source audit stopped: "+type(e).__name__+" at "+where) from None
