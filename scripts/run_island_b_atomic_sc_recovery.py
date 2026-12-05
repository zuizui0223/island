"""Bounded atomic compatibility source-recovery audit, no trait adoption.

All joins run inside source custody. Export only aggregate counts. Existing
source packets may include the same underlying publications. Even a consistent
candidate is a review lead, not an independently validated SC/SI observation.
"""
import argparse, hashlib, json, traceback
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_native_status_budget import INPUTS, TRAITS, load
import run_island_b_native_n15_selection_envelope as env
from run_island_ab_common_carrier_bridge import GEO_SHA, COV, REGIONS

BRIDGE_SHA="fd6c51384836f3a4aad0705c48767571a7c36d98c5ed3a31a16cbe2681959cc8"
GENUS_SHA="5d7c84f88b47ad995e95f6502ac74a94276fc1b25d962bdcfe45dd036fa6fa0a"
SIDE_SHA="66b59520c83b93a6547a5741fa623794b14165dc4148f0cfcf96c01154a1650a"
ORCHID_SHA="2d2baaf32eb9e2332117e67fbcc5f9d20a60f202b8bda7935b75df237b2d11a8"
BSDB_SHA="cc9448222c6034c44d44009680d91ac51a311af2bfdd25b0b894a079dc82971f"
CURATED_SHA="f0afb283120c8b1ba6ee3dcaac2c47f5c84cebeb686b5cdeaa825c6eba851663"
STATES={"SC","SI"}
MISSING={"","nan","none","null","na","n/a","unknown","unresolved","?"}
REPO=Path(__file__).resolve().parents[1]
STAGING=REPO/"data/v2/staging/traits"
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def text(v):return "" if pd.isna(v) else " ".join(str(v).strip().split())
def absent(v):return text(v).casefold() in MISSING
def nonempty(s):return ~s.map(absent)
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def pairs(q,sp="accepted_species",val="normalized_value"):
    d=defaultdict(set)
    for name,state in zip(q[sp],q[val]):
        if state in STATES:d[name].add(state)
    return dict(d)
def packet(p):
    f=read(p)
    # Previously curated sources are screened, never promoted from quality alone.
    value="normalized_value" if "normalized_value" in f else "standardized_value"
    quality=next((x for x in ("evidence_quality","quality","confidence") if x in f),None)
    required={"accepted_species","trait_name","evidence_scope","source_citation",value}
    assert required<=set(f) and quality is not None
    q=f[f.trait_name.eq("self_incompatibility") & f.evidence_scope.isin(["species_direct","synonym_direct"])
        & f[quality].str.casefold().isin(["high","medium"]) & f[value].isin(STATES) & nonempty(f.source_citation)]
    return pairs(q,val=value),len(f),len(q)
def bsdb(p):
    assert digest(p)==BSDB_SHA
    f=read(p)
    required={"selection_reason","tnrs_Sciname","BreedingSys","bs.Source","tnrs_infrasp","Infrasp"}
    assert required<=set(f)
    # These two original selection reasons both passed the previous rank,
    # accepted-name, family, and cited-source gates.
    q=f[f.selection_reason.isin(["selected","already_resolved_direct_pair"]) &
        f.BreedingSys.isin(STATES) & nonempty(f["bs.Source"]) &
        ~nonempty(f.tnrs_infrasp) & ~nonempty(f.Infrasp)]
    assert len(f)==3609
    return pairs(q,sp="tnrs_Sciname",val="BreedingSys"),len(f),len(q)
def orchid_flag(v,kind):
    x=text(v).casefold()
    if x in MISSING or x in {"0","0.0","false","no"}:return False
    if x in {"1","1.0","yes","true","x",kind.casefold()}:return True
    return None
def orchid(p,full):
    if full:
        assert digest(p)==ORCHID_SHA
        f=pd.read_excel(p,sheet_name="species",dtype=object).fillna("")
        assert {"genus","species","SI","SC","references"}<=set(f)
        f["accepted_species"]=(f.genus.map(text).replace("",pd.NA).ffill().fillna("")+" "+f.species.map(text)).str.strip()
        assert len(f)==3175
    else:
        f=read(p)
        assert {"accepted_species","SI","SC","references","source_record","source_sha256"}<=set(f)
        # Queue is a historical screened subset. Its labels are not used to
        # impute absent full-workbook records.
        assert len(f)>0
    a=defaultdict(set);ambiguous=0;dual=0;missing_refs=0;usable=0
    for row in f.to_dict("records"):
        sc=orchid_flag(row["SC"],"SC");si=orchid_flag(row["SI"],"SI")
        if sc is None or si is None:
            ambiguous+=1;continue
        if sc and si:
            dual+=1
            # preserve contradictory source flags as a blocker
            if not absent(row["references"]):a[text(row["accepted_species"])].update(STATES)
            continue
        if not(sc or si):continue
        if absent(row["references"]):missing_refs+=1;continue
        a[text(row["accepted_species"])].add("SC" if sc else "SI");usable+=1
    return dict(a),len(f),usable,dict(ambiguous_flag_rows=ambiguous,dual_flag_rows=dual,missing_reference_rows=missing_refs)
def support(rows):
    return {"islands":len(rows),"blocks":len({r[1] for r in rows}),"sources":len({r[2] for r in rows})}
def gate(x):return x["islands"]>=30 and x["blocks"]>=10 and x["sources"]>=10
def center_count(ref,names):
    x=np.bincount([ref.ids[s] for s in names],minlength=100)>0
    return {b:int((x&m).sum()) for b,m in ref.rare.items()}
def mixed(states):
    groups=env.groups(states)
    both=[g for g in groups.values() if {states[s] for s in g}==STATES]
    return {"measured_genera":len(groups),"mixed_state_genera":len(both),"species_in_mixed_state_genera":sum(map(len,both))}
def conservative(d,universe,old,other):
    return {s:next(iter(v)) for s,v in d.items() if s in universe and s not in old and s not in other and len(v)==1}
def coverage_frames(a,f,ref,old,expanded,prior):
    geo=pd.read_csv(a.geo,usecols=["island_id","analysis_regime","spatial_block",*COV]).set_index("island_id")
    assert len(geo)==8264 and geo.index.is_unique
    original=pd.read_csv(a.root/list(INPUTS)[2],usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates().set_index("island_id")
    common=sorted(set(f.island_id)&set(geo.index))
    assert set(f.island_id)-set(geo.index)<={"gshhg_2.3.7_h_8b13189234b949ee1ff6"}
    for c in ("analysis_regime","spatial_block"):
        assert geo.loc[common,c].astype(str).equals(original.loc[common,c].astype(str))
    s=pd.read_csv(a.root/list(INPUTS)[3],usecols=["island_id","source_mode","source_rank","entity_ID"])
    s=s[s.island_id.isin(f.island_id)&s.source_mode.eq("geo_k5")&s.source_rank.between(1,5)]
    assert not s.duplicated(["island_id","source_rank"]).any()
    donors=s.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    m=pd.read_csv(a.root/list(INPUTS)[4],usecols=["entity_ID","work_species"])
    gift=m[m.work_species.isin(ref.ids)].groupby("entity_ID").work_species.agg(set).to_dict()
    counts=defaultdict(lambda: {"original":[],"current":[],"hypothetical":[]})
    for i,q in f.groupby("island_id",sort=True):
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        names=set(q.accepted_species);native=set(q.loc[q.origin_status.eq("native"),"accepted_species"])
        donor=set().union(*(gift.get(j,set()) for j in ds))-names
        r=(original.at[i,"analysis_regime"],str(original.at[i,"spatial_block"]),int(ds[0]))
        complete=i in geo.index and np.isfinite(geo.loc[i,COV].to_numpy(float)).all()
        for scope,roster in (("B",names),("N",native)):
            for n in (10,15):
                if min(len(env.groups(roster)),len(env.groups(donor)))<n:continue
                for frame in ("focal_SC_original_donor","both_SC"):
                    v=counts[(r[0],scope,n,frame)];v["original"].append(r)
                    if not complete:continue
                    for label,measured in (("current",old),("hypothetical",expanded)):
                        if len(env.groups(roster & measured))<n:continue
                        if frame=="both_SC" and len(env.groups(donor & measured))<n:continue
                        v[label].append(r)
    result=[];oldpanels={(x["region"],x["scope"],x["n"],x["frame"]):x for x in prior["panels"]}
    for r in REGIONS:
      for scope in ("B","N"):
       for n in (10,15):
        for frame in ("focal_SC_original_donor","both_SC"):
         key=(r,scope,n,frame);p=counts[key]
         a0,a1,a2=[support(p[k]) for k in ("original","current","hypothetical")]
         assert a0==oldpanels[key]["original_support"] and a1==oldpanels[key]["matched_support"]
         assert set(p["current"])<=set(p["hypothetical"])
         result.append(dict(region=r,scope=scope,n=n,frame=frame,original=a0,current=a1,hypothetical=a2,
            current_gate=gate(a1),hypothetical_gate=gate(a2)))
    assert len(result)==32
    return result
def run(a):
    for p,h in INPUTS.items():assert digest(a.root/p)==h
    for p,h in ((a.geo,GEO_SHA),(a.prior_bridge,BRIDGE_SHA),(a.prior_genus,GENUS_SHA),(a.prior_side,SIDE_SHA)):
        assert digest(p)==h
    prior=json.loads(a.prior_bridge.read_text());genus=json.loads(a.prior_genus.read_text())
    d,f=load(a.root);assert len(d)==928 and len(f)==81635
    led=pd.read_csv(a.root/next(iter(INPUTS)),dtype=str)
    strict=led[led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.str.contains("|",regex=False)].copy()
    x=strict[strict.trait_name.isin(TRAITS)]
    assert not x.duplicated(["accepted_species","trait_name"]).any()
    tr=x.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr);universe=set(tr.index)
    sc=strict[strict.accepted_species.isin(universe)&strict.trait_name.eq("self_incompatibility")&strict.normalized_value.isin(STATES)]
    assert not sc.duplicated("accepted_species").any()
    old=sc.set_index("accepted_species").normalized_value.to_dict()
    assert len(old)==759 and list(old.values()).count("SC")==529
    assert center_count(ref,old)=={b:v["centers_with_any_measured_carrier"] for b,v in genus["rare_center_measured_carrier_counts"].items()}
    # A nonblank excluded atomic state is not a missing measurement we can
    # fill silently. Other reproductive states are not SC substitutes.
    raw=led[led.accepted_species.isin(universe)&led.trait_name.eq("self_incompatibility")]
    other=set(raw.loc[nonempty(raw.normalized_value),"accepted_species"])-set(old)
    tasks=[
     ("meyer_archived_candidates",STAGING/"bulk/meyer_2026_reproductive_traits/trait_candidates.csv.gz",packet),
     ("razanajatovo_archived_candidates",STAGING/"bulk/razanajatovo_2016_reproductive_traits/trait_candidates.csv.gz",packet),
     ("bsdb_full_previous_selection_audit",STAGING/"open_web_pilot/bsdb_reproductive_checkpoint_20260811/bsdb_reproductive_selection_audit_20260811.csv.gz",bsdb),
     ("curated_aug21_cumulative_packet",STAGING/"open_web_pilot/ferrer_2024_powo_synonym_checkpoint_20260821/combined_curated_evidence_20260821.csv",packet)]
    for sid,p,fn in tasks:
        assert p.is_file()
    assert digest(tasks[3][1])==CURATED_SHA
    receipts=[];union=defaultdict(set)
    def record(sid,p,data):
        m,total,usable,*extra=data
        within={s:v for s,v in m.items() if s in universe}
        for s,v in within.items():union[s].update(v)
        missing=conservative(within,universe,old,other)
        receipts.append(dict(source=sid,status="screened_review_leads_only",input_sha256=digest(p),source_rows=total,
            rows_passing_state_and_reference_screen=usable,matched_reference_species=len(within),
            single_state_new_atomic_review_leads=len(missing),
            existing_known_agreement_only=sum(s in old and v=={old[s]} for s,v in within.items()),
            existing_known_opposition_or_conflict=sum(s in old and bool(v-{old[s]}) for s,v in within.items()),
            existing_other_atomic_state=sum(s in other for s in within),
            within_source_multiple_states=sum(len(v)>1 for v in within.values()),
            rare_centers_after_hypothetical_source_addition=center_count(ref,set(old)|set(missing)),
            extra=extra[0] if extra else {}))
    for sid,p,fn in tasks:record(sid,p,fn(p))
    # Full workbook preferred. Queue fallback is explicitly partial; never
    # report an unavailable workbook as zero overlap.
    if a.orchid.is_file() and digest(a.orchid)==ORCHID_SHA:
        record("orchid_2025_full_verified_workbook",a.orchid,orchid(a.orchid,True))
    else:
        receipts.append(dict(source="orchid_2025_full_verified_workbook",status="unavailable_or_hash_mismatch_no_overlap_inferred"))
        p=STAGING/"restart_orchid_pending_20260907.csv"
        record("orchid_2025_archived_partial_queue",p,orchid(p,False))
    leads=conservative(union,universe,old,other)
    expanded={**old,**leads}
    out=dict(status="atomic_SC_recovery_review_leads_not_adopted",original_five_hashes_verified=True,
      prior_bridge_genus_side_authenticated=True,reference_species=2234,reference_profiles=100,
      measured_SC_SI=len(old),nonblank_excluded_atomic_species=len(other),missing_atomic_species=len(universe)-len(old)-len(other),
      source_receipts=receipts,union_matched_species=len(union),
      missing_atomic_conflict_species=sum(s not in old and s not in other and len(v)>1 for s,v in union.items()),
      conservative_single_state_review_leads=len(leads),lead_states={v:sum(t==v for t in leads.values()) for v in sorted(STATES)},
      hypothetical_SC_SI=len(expanded),current_rare_centers=center_count(ref,old),
      hypothetical_rare_centers=center_count(ref,expanded),current_genus_support=mixed(old),hypothetical_genus_support=mixed(expanded),
      support_panels=coverage_frames(a,f,ref,set(old),set(expanded),prior),
      adopted_traits=0,origin_changes=0,new_effect_fits=0,source_linked_identities_exported=False,
      limits="Archived source packets are not independent studies; accepted-name matches and nonempty citations are leads only. Nonblank incompatible/mixed original states are not overridden. Full-workbook access may fail. Hypothetical support assumes all conservative review leads validate; missing sources not zero. No permissions granted.")
    assert out["current_genus_support"]==dict(measured_genera=405,mixed_state_genera=47,species_in_mixed_state_genera=220)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,sort_keys=True,indent=2,allow_nan=False)+"\n")
    print("Atomic SC source audit completed; all 32 prior supports replayed. Anonymous counts only.")
def fixture():
    assert orchid_flag("1.0","SC") is True and orchid_flag("0","SI") is False
    assert orchid_flag("uncertain","SC") is None
    assert conservative({"a":{"SC"},"b":{"SC","SI"},"c":{"SC"},"d":{"SI"}},set("abcd"),{"c":"SC"},{"d"})=={"a":"SC"}
    env.check_dp()
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior-bridge","prior-genus","prior-side","orchid","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Atomic SC recovery fixtures passed")
        else:run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Atomic SC audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
