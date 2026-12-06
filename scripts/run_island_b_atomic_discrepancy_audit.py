"""Account for nonmatching atomic trait values and quality using historical resolver semantics.

This is a diagnostic, not original-evidence verification. No species, source
tokens, values, or protected keys are exported.
"""
import argparse,json,traceback
from pathlib import Path
import pandas as pd
from run_island_b_native_status_budget import INPUTS,TRAITS,load
from run_island_b_upstream_metadata_audit import read,sha,nonempty,single_state

def state_list(s):
    try:
        v=json.loads(s)
        return v if isinstance(v,list) and all(isinstance(t,str) for t in v) else []
    except (TypeError,ValueError):
        return []

def diagnostic(b,u):
    key=["accepted_species","trait_name"]
    if b.duplicated(key).any() or u.duplicated(key).any():
        raise ValueError("duplicate atomic key")
    assert {"normalized_value","state_set","quality","resolution_status","source_lineages"}<=set(u)
    u=u.copy()
    selected_field="selected_quality" if "selected_quality" in u else "quality"
    u["historic_selected_quality"]=u[selected_field]
    u=u[key+["normalized_value","state_set","quality","historic_selected_quality","resolution_status","source_lineages"]].rename(columns={"normalized_value":"later_value"})
    j=b.merge(u,on=key,how="left",indicator=True,validate="one_to_one")
    present=j._merge.eq("both")
    state=j.state_set.map(single_state)
    state_match=present&j.normalized_value.eq(state)
    norm_match=present&j.normalized_value.eq(j.later_value)
    resolved=j.resolution_status.str.casefold().eq("resolved")
    selected_match=state_match&j.evidence_quality.eq(j.historic_selected_quality)
    raw_quality_match=state_match&j.evidence_quality.eq(j.quality)
    includes=j.apply(lambda r:r.normalized_value in state_list(r.state_set),axis=1)
    line=j.source_lineages.map(lambda s:nonempty(s) and any(nonempty(t) for t in s.split("|")))
    cat=pd.Series("unclassified",index=j.index)
    cat[~present]="missing_key"
    cat[present&state_match]="exact_single_state"
    cat[present&~state_match&includes]="multistate_contains_original"
    cat[present&~state_match&~includes&state.notna()]="different_single_state"
    cat[present&~state_match&~includes&state.isna()]="other_or_no_single_state"
    assert not cat.eq("unclassified").any()
    j["category"]=cat
    j["state_match"]=state_match
    j["normalized_literal_match"]=norm_match
    j["resolved_normalized_literal_match"]=norm_match&resolved
    j["raw_quality_match_on_exact_state"]=raw_quality_match
    j["historical_selected_quality_match_on_exact_state"]=selected_match
    j["resolved_exact_state_with_candidate_lineage"]=state_match&resolved&line
    j["resolved_normalized_literal_with_candidate_lineage"]=norm_match&resolved&line
    j["exact_state_but_quality_fields_differ"]=state_match&~j.quality.eq(j.historic_selected_quality)
    j["normalized_only_match"]=norm_match&~state_match
    j["state_only_match"]=state_match&~norm_match
    cols=["state_match","normalized_literal_match","resolved_normalized_literal_match",
          "raw_quality_match_on_exact_state","historical_selected_quality_match_on_exact_state",
          "resolved_exact_state_with_candidate_lineage","resolved_normalized_literal_with_candidate_lineage",
          "exact_state_but_quality_fields_differ","normalized_only_match","state_only_match"]
    def agg(x):
        return {"values":len(x),"state_categories":{str(k):int(v) for k,v in x.category.value_counts().items()},
                **{c:int(x[c].sum()) for c in cols}}
    return {"historical_quality_field_used":selected_field,
            "all":agg(j),"by_trait":{t:agg(x) for t,x in j.groupby("trait_name")}}

def run(root,v1):
    d,f=load(root);assert len(d)==928 and len(f)==81635
    z=read(root/next(iter(INPUTS)))
    z=z[z.trait_name.isin(TRAITS)&z.evidence_scope.eq("species_direct")&
        z.evidence_quality.isin(["high","medium"])&z.normalized_value.ne("")&
        ~z.normalized_value.str.contains("|",regex=False)].copy()
    assert not z.duplicated(["accepted_species","trait_name"]).any()
    p=z.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    assert len(p)==2234
    b=z[z.accepted_species.isin(p.index)][["accepted_species","trait_name","normalized_value","evidence_quality"]]
    assert len(b)==6702
    vp=v1/"direct_species_trait_ledger.csv.gz"
    assert sha(vp)=="7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577"
    u=read(vp)
    result=diagnostic(b,u[u.trait_name.isin(TRAITS)])
    assert result["all"]["state_match"]==6463
    assert result["all"]["raw_quality_match_on_exact_state"]==6003
    # Count only fixed-name original precursor candidates; no arbitrary path names.
    ancestor_names={"direct_species_trait_ledger.csv.gz","resolved_direct_species_trait.csv.gz"}
    ancestor_count=sum(1 for q in root.rglob("*.csv.gz") if q.name in ancestor_names)
    candidates=[q for q in root.rglob("*.csv.gz") if q.name in ancestor_names]
    precursor={"candidates":len(candidates)}
    if len(candidates)==1:
        cp=candidates[0]
        precursor["candidate_sha256"]=sha(cp)
        precursor["equals_later_v1_atomic_ledger"]=sha(cp)==sha(vp)
        # Fixed directory-role boolean; no arbitrary private paths or identities.
        precursor["under_progressive_trait_source"]=cp.relative_to(root).parts[0]=="trait-source"
        old=read(root/next(iter(INPUTS)))
        raw=read(cp)
        key=["accepted_species","trait_name"]
        needed=set(key+["resolution_status","normalized_value"])
        if needed<=set(raw):
            x=raw[raw.resolution_status.str.casefold().eq("resolved")].copy()
            for k in key+["normalized_value"]:
                x[k]=x[k].str.strip()
            x=x[x.accepted_species.ne("")&x.trait_name.ne("")&x.normalized_value.ne("")].drop_duplicates(key,keep="first")
            x["evidence_quality"]=x["selected_quality"] if "selected_quality" in x else x["quality"]
            x["evidence_quality"]=x.evidence_quality.replace("", "medium")
            fields=key+["normalized_value","evidence_quality"]
            m=old[fields].merge(x[fields],on=key,how="outer",indicator=True,suffixes=("_old","_candidate"),validate="one_to_one")
            both=m._merge.eq("both")
            eq=both&m.normalized_value_old.eq(m.normalized_value_candidate)&m.evidence_quality_old.eq(m.evidence_quality_candidate)
            precursor.update(full_compact_rows=len(old),candidate_resolved_rows=len(x),shared_keys=int(both.sum()),
                full_compact_exact_state_and_quality=int(eq.sum()),
                exact_full_key_state_quality_reconstruction=bool(len(old)==len(x)==int(eq.sum())),
                has_source_lineage_field="source_lineages" in raw)
            # Same candidate on B scope; preserve the earlier comparison when identical.
            precursor["b_scope"]=diagnostic(b,raw[raw.trait_name.isin(TRAITS)])["all"] if {"state_set","quality","source_lineages","resolution_status","normalized_value"}<=set(raw) else None
    return {"status":"atomic_discrepancy_accounting_not_historical_lineage_proof",
            "original_parent":928,"original_reference_species":2234,"five_original_hashes_verified":True,
            "original_archive_precursor_basename_candidates":ancestor_count,
            "precursor_identity_check":precursor,
            "comparison":result,"no_new_trait_or_origin_labels":True,"new_biological_fits":0,
            "protected_identifiers_or_source_values_exported":False,"rights_clearance":False,
            "limits":"Later normalized states and quality fields were compared using the original normalization semantics. This does not establish original evidence lineage. Original precursor basename candidates are inventory counts, not verified precursor identity."}

def fixture():
    b=pd.DataFrame({"accepted_species":["A a","B b","C c","D d"],"trait_name":["x"]*4,
        "normalized_value":["red","red","red","red"],"evidence_quality":["high"]*4})
    u=pd.DataFrame({"accepted_species":["A a","B b","C c"],"trait_name":["x"]*3,
        "normalized_value":["red","red|blue","blue"],"state_set":['["red"]','["red","blue"]','["blue"]'],
        "quality":["medium","high","high"],"selected_quality":["high","high","high"],
        "resolution_status":["resolved"]*3,"source_lineages":["private"]*3})
    a=diagnostic(b,u)["all"]
    assert a["state_categories"]=={"exact_single_state":1,"multistate_contains_original":1,
        "different_single_state":1,"missing_key":1}
    assert a["raw_quality_match_on_exact_state"]==0
    assert a["historical_selected_quality_match_on_exact_state"]==1

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path);p.add_argument("--v1",type=Path)
    p.add_argument("--output",type=Path);p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Atomic discrepancy accounting fixture passed")
        else:
            q=run(a.root,a.v1);a.output.parent.mkdir(parents=True,exist_ok=True)
            a.output.write_text(json.dumps(q,indent=2,sort_keys=True)+"\n")
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Atomic audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
