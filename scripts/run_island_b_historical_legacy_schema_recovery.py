"""Schema-grounded recovery of original-era legacy floral evidence leads.

Replays the previous 90-cell packet result solely for exact de-duplication.
Adds the old common EVIDENCE_COLUMNS (quality), the explicit WFO converter,
and separately counts incomplete accepted wiki-page leads. No trait selection
or licence is certified. All joins and review records stay in source custody.
"""
import argparse,collections,hashlib,json,re,subprocess,traceback
from pathlib import Path
import pandas as pd
from run_island_b_historical_trait_packet_audit import (
    HIST,ROOTS,EVID,AUDIT,EXCLUDE,blob,rows,txt,yes,validurl,evidence_item,audit_item,fixture as old_fixture,load,INPUTS,TRAITS)
from run_island_b_upstream_metadata_audit import sha

MANIFEST="19954a277a4b311106e7a65fd52de839e29b9ae3b62af263a06b84c9ab4d4865"
LEGACY=(EVID-{"evidence_quality"})|{"quality","source_record_id","acceptance_contract","source_provider","name_match_method"}
LEGACY_AUDIT={"candidate_id","accepted_species","trait_name","normalized_value","source_url",
              "accepted_correct","cultivar_status","reviewer","reviewed_at_utc","audit_reason"}
FLAG_AUDIT={"candidate_id","accepted_species","trait_name","normalized_value","source_url","supporting_excerpt",
            "decision","species_identity_correct","value_correct","provenance_complete","cultivar_contamination","reviewer","reviewed_at_utc"}
EXCLUSION_FILE="data/v2/staging/traits/open_web_pilot/direct_evidence_exclusions_20260811.csv"
SOURCE_CHECKS=("src/island_v2/integrated_trait_coverage.py","src/island_v2/open_web_common.py",
               "src/island_v2/direct_evidence_exclusions.py","analysis/integrate_wfo_bulk_round2_20260807.py",
               "analysis/integrate_europe_pmc_reproduction_scale_20260807.py","analysis/curate_india_flora_online_traits_20260812.py")
def normquote(s):return " ".join(txt(s).split())
def key(r):return txt(r.get("accepted_species")),txt(r.get("trait_name"))
def audit_join(r):
    return (txt(r.get("candidate_id")),*key(r),txt(r.get("normalized_value")),txt(r.get("source_url")))
def audit_decision(r,head):
    if LEGACY_AUDIT<=head and ("exact_supporting_quote" in head or "source_excerpt" in head):
        quotes={normquote(r.get(c)) for c in ("exact_supporting_quote","source_excerpt") if txt(r.get(c))}
        good=(yes(r["accepted_correct"]) and bool(txt(r["cultivar_status"])) and
              re.search(r"cultivar|hybrid|horticultural",txt(r["cultivar_status"]),re.I) is None and
              all(txt(r[k]) for k in ("reviewer","reviewed_at_utc","audit_reason")))
        return "legacy_accepted_correct",good,quotes
    if FLAG_AUDIT<=head:
        good=(txt(r["decision"]).casefold()=="accept" and all(yes(r[k]) for k in ("species_identity_correct","value_correct","provenance_complete")) and
              txt(r["cultivar_contamination"]).casefold() in ("false","0","no","n") and bool(txt(r["reviewer"])) and bool(txt(r["reviewed_at_utc"])))
        return "explicit_flags_without_hash_requirement",good,{normquote(r["supporting_excerpt"])}
    return None
def legacy_common(r):
    z=dict(r);z["evidence_quality"]=txt(r["quality"]).casefold()
    z["evidence_scope"]=txt(r["evidence_scope"]).casefold()
    if not all(txt(z[k]) for k in ("source_record_id","source_provider","name_match_method","acceptance_contract")):return None
    return z
def wfo_common(r):
    # Verbatim semantics of historical common_evidence(accepted): the
    # converter assigns high, species_direct; multicolour is expanded.
    if not yes(r.get("promotion_accepted")):return None
    val=txt(r["normalized_value"])
    if val=="multicolored_variable":
        val="|".join(sorted({x for x in txt(r["raw_value"]).split(";") if x}))
    return dict(accepted_species=txt(r["accepted_species"]),trait_name=txt(r["trait_name"]),normalized_value=val,
                evidence_quality="high",evidence_scope="species_direct",source_url=txt(r["source_url"]),
                source_citation=txt(r["source_title"]),source_excerpt=txt(r["exact_supporting_quote"]),
                source_lineage=txt(r["source_lineage"]),source_record_id=txt(r["candidate_id"]),
                name_match_method=txt(r["name_match_method"]),source_provider=txt(r["provider"]),
                acceptance_contract="official_wfo_flora_context_gated_v1")
def exclusion_match(r,exclusions):
    a,t=key(r);v=txt(r["normalized_value"]);l=txt(r["source_lineage"])
    for e in exclusions:
        if t!=e["trait_name"]:continue
        if e["accepted_species"]=="*" and e["normalized_value"]=="*" and e["source_lineage"].endswith("*"):
            if l.startswith(e["source_lineage"][:-1]):return True
        elif (a,v,l)==(e["accepted_species"],e["normalized_value"],e["source_lineage"]):return True
    return False
def fixture():
    old_fixture()
    r=dict(accepted_species="Abca alba",trait_name="floral_form",normalized_value="bell",quality="medium",
           evidence_scope="species_direct",source_record_id="id",source_provider="p",name_match_method="exact",
           acceptance_contract="contract",source_url="https://example.org",source_citation="c",source_excerpt="x",source_lineage="l")
    assert evidence_item(legacy_common(r))[2]=="medium"
    assert legacy_common(dict(r,source_record_id="")) is None
    a=dict(candidate_id="id",accepted_species="Abca alba",trait_name="floral_form",normalized_value="bell",source_url="https://example.org",
      accepted_correct="true",cultivar_status="wild",reviewer="r",reviewed_at_utc="date",audit_reason="ok",source_excerpt="x")
    assert audit_decision(a,set(a))[1]
    assert not audit_decision(dict(a,cultivar_status=""),set(a))[1]
    assert not audit_decision(dict(a,cultivar_status="hybrid"),set(a))[1]
    assert exclusion_match(r,[dict(accepted_species="*",trait_name="floral_form",normalized_value="*",source_lineage="l*")])
    print("Legacy quality, explicit review, noncultivar and historical exclusion fixtures passed")
def run(root,hist):
    d,f=load(root);assert len(d)==928 and len(f)==81635
    v=pd.read_csv(root/next(iter(INPUTS)),dtype=str,keep_default_na=False)
    v=v[v.trait_name.isin(TRAITS)&v.evidence_scope.eq("species_direct")&v.evidence_quality.isin(("high","medium"))&v.normalized_value.ne("")&~v.normalized_value.str.contains("|",regex=False)]
    p=v.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    species=tuple(p.index);B={(r.accepted_species,r.trait_name):(r.normalized_value,r.evidence_quality) for r in v[v.accepted_species.isin(species)].itertuples()}
    assert len(B)==6702 and len(species)==2234
    assert subprocess.check_output(["git","-C",str(hist),"rev-parse","HEAD"],text=True).strip()==HIST
    raw=subprocess.check_output(["git","-C",str(hist),"ls-tree","-r","-z","HEAD"])
    tree={};paths=[]
    for item in raw.split(b"\0"):
        if not item:continue
        fields,rel=item.decode().split("\t",1);h=fields.split()[2];tree[rel]=h
        if not rel.startswith(ROOTS) or not rel.endswith((".csv",".csv.gz",".tsv",".tsv.gz")):continue
        name=Path(rel).name.lower();a="audit" in name and not EXCLUDE.search(name)
        e=bool(re.search(r"evidence|curated|reviewed_records",name)) and "audit" not in name and not EXCLUDE.search(name)
        if a or e:paths.append((rel,h,a))
    pins={}
    for rel in (*SOURCE_CHECKS,EXCLUSION_FILE):
        z=hist/rel;assert blob(z)==tree[rel];pins[rel]=sha(z)
    ex=pd.read_csv(hist/EXCLUSION_FILE,dtype=str,keep_default_na=False)
    assert not ex.duplicated(["accepted_species","trait_name","normalized_value","source_lineage"]).any()
    assert all(ex[x].str.strip().ne("").all() for x in ("accepted_species","trait_name","normalized_value","source_lineage","reason","reviewer","reviewed_at_utc"))
    for r in ex.to_dict("records"):
        if any("*" in r[k] for k in ("accepted_species","trait_name","normalized_value","source_lineage")):
            assert r["accepted_species"]==r["normalized_value"]=="*" and r["source_lineage"].endswith("*") and r["source_lineage"].count("*")==1 and "*" not in r["trait_name"]
    exclusions=ex.to_dict("records")
    count=collections.Counter();manifest=hashlib.sha256();oldgood=set();oldbad=set()
    aok=collections.defaultdict(set);abad=set();aformats=collections.Counter()
    for rel,h,is_audit in sorted(paths):
        z=hist/rel;assert blob(z)==h;manifest.update((rel+"\t"+h+"\n").encode())
        if not is_audit:continue
        it=rows(z);head=next(it);modern=AUDIT<=head
        if not modern:count["previously_ineligible_audit_files"]+=1
        # Audit file eligibility determined by documented explicit decision
        # fields, not names or source tier. Sample-level aggregate gates never
        # become individual reviews.
        supported=(LEGACY_AUDIT<=head and ("exact_supporting_quote" in head or "source_excerpt" in head)) or FLAG_AUDIT<=head
        if not modern and not supported:
            count["unmapped_audit_files"]+=1;continue
        if not modern:count["mapped_legacy_audit_files"]+=1
        for r in it:
            if modern:
                t=audit_item(r)
                if t:oldgood.add(t)
                elif txt(r["candidate_id"]):oldbad.add(txt(r["candidate_id"]))
            if supported:
                dec=audit_decision(r,head);kind,good,quotes=dec
                aformats[kind]+=1
                if key(r) not in B:continue
                k=audit_join(r)
                if not k[0]:continue
                if not good:abad.add(k);continue
                for quote in quotes:
                    if quote:aok[k].add((quote,txt(r.get("source_lineage")),txt(r.get("quality")),kind))
    assert len(paths)==263 and manifest.hexdigest()==MANIFEST
    assert count["previously_ineligible_audit_files"]==57
    stage=collections.defaultdict(set);leadlines=collections.defaultdict(set);other=set()
    old_rows=[];source_rows=[];wiki=set();wiki_no_quality=set()
    for rel,h,is_audit in sorted(paths):
        if is_audit:continue
        it=rows(hist/rel);head=next(it)
        modern=EVID<=head
        name=Path(rel).name
        if modern:kind="modern"
        else:
            count["previously_ineligible_evidence_files"]+=1
            if LEGACY<=head:kind="legacy_common"
            elif name=="accepted_wfo_bulk_evidence.csv.gz" and {"promotion_accepted","raw_value","source_title","exact_supporting_quote","candidate_id","source_lineage","provider","name_match_method"}<=head:kind="wfo_original_converter"
            elif name=="accepted_fulltext_evidence.csv.gz":
                # Original converter exclusively targets reproductive traits.
                kind="pmc_reproductive_only"
            elif name in ("plantuse_prota_reviewed_records_20260812.csv","india_flora_online_reviewed_records_20260812.csv","india_flora_online_synonym_reviewed_records_20260812.csv"):
                kind="accepted_page_no_quality_scope_lineage"
            elif name=="rebuilt_all_evidence_validated_low.csv.gz":kind="derived_low_not_direct_source"
            else:kind="unmapped"
            count["file_"+kind]+=1
        for r in it:
            k=key(r)
            if not modern:count["rows_"+kind]+=1
            if k not in B:continue
            if kind=="accepted_page_no_quality_scope_lineage":
                # No quality or historical direct-scope/lineage guessed.
                if (txt(r["normalized_value"])==B[k][0] and validurl(txt(r["source_url"])) and txt(r.get("supporting_excerpt"))
                    and re.fullmatch("[0-9a-f]{64}",txt(r.get("page_content_sha256")))):
                    wiki.add(k)
                    au=audit_join(r)
                    if au not in abad and any(q==normquote(r["supporting_excerpt"]) for q,_,_,_ in aok.get(au,())):wiki_no_quality.add(k)
                continue
            if kind not in ("modern","legacy_common","wfo_original_converter"):continue
            z=r if modern else legacy_common(r) if kind=="legacy_common" else wfo_common(r)
            if z is None:continue
            y=evidence_item(z)
            if not y:continue
            _,val,qual,line,integrity,token=y
            if modern:
                if val==B[k][0] and qual==B[k][1] and integrity and token in oldgood and token[0] not in oldbad:
                    stage["old90"].add(k);old_rows.append((k,z))
                continue
            stage["legacy_direct_locator"].add(k)
            if val!=B[k][0]:other.add(k);continue
            stage["legacy_exact_state"].add(k)
            if qual!=B[k][1]:continue
            stage["legacy_exact_state_quality_before_exclusions"].add(k)
            if exclusion_match(z,exclusions):
                stage["excluded_legacy_exact_state_quality"].add(k);continue
            stage["legacy_exact_state_quality_after_exclusions"].add(k)
            stage[kind+"_exact_state_quality"].add(k)
            leadlines[k].add(line)
            q=(txt(z["source_record_id"]),*k,val,txt(z["source_url"]))
            if q in abad:
                stage["known_rejected_review_key"].add(k);continue
            for quote,aline,aq,ak in aok.get(q,()):
                if quote==normquote(z["source_excerpt"]) and (not aline or aline==line) and (not aq or aq.casefold()==qual):
                    stage["legacy_exact_row_review"].add(k)
                    stage[ak+"_review"].add(k)
    assert count["previously_ineligible_evidence_files"]==44 and count["file_legacy_common"]==37
    assert len(stage["old90"])==90
    old_kept={k for k,r in old_rows if not exclusion_match(r,exclusions)}
    # Preserve the earlier reported 90 as-is. New union additionally respects
    # the original explicit exclusion list; no implicit data correction.
    def stats(keys):
        keys=set(keys);return {"cells":len(keys),"all_three_species":sum(all((s,t) in keys for t in TRAITS) for s in species),
                               "by_trait":{t:sum(k[1]==t for k in keys) for t in TRAITS}}
    new=stage["legacy_exact_state_quality_after_exclusions"];rev=stage["legacy_exact_row_review"]
    out={"status":"historical_legacy_schema_evidence_leads_not_selected_lineage_or_rights",
         "original_commit":HIST,"five_frozen_hashes_verified":True,"reference_cells":6702,"reference_species":2234,
         "file_manifest_sha256":manifest.hexdigest(),"historical_producer_file_sha256":pins,
         "file_row_accounting":dict(count),"audit_format_rows":dict(aformats),"historical_exclusion_rules":len(exclusions),
         "coverage":{s:stats(q) for s,q in sorted(stage.items())},
         "old90_after_historical_exclusion_check":stats(old_kept),
         "additional_exact_state_quality_locator_vs_old90":stats(new-stage["old90"]),
         "union_old_and_legacy_exact_state_quality_locator":stats(old_kept|new),
         "additional_legacy_row_review_vs_old90":stats(rev-stage["old90"]),
         "union_old_and_legacy_row_review":stats(old_kept|rev),
         "legacy_state_quality_multiple_lineages":stats({k for k,q in leadlines.items() if len(q)>1}),
         "legacy_state_quality_with_other_state_leads":stats(new&other),
         "accepted_page_state_leads_without_quality_scope_lineage":stats(wiki),
         "accepted_page_state_leads_with_matching_review_but_missing_quality_scope_lineage":stats(wiki_no_quality),
         "original_selected_lineage_cells_certified":0,"redistribution_permission_cells_certified":0,
         "new_biological_fits":0,"new_trait_origin_labels":0,"protected_identifiers_exported":False,
         "limits":"Legacy common evidence maps original quality verbatim; WFO explicit historical accepted-row converter assigns its documented high/species_direct. Historical exclusions applied to leads, not changing frozen data. Legacy individual review requires exact original record ID, species/trait/value/URL and matching quote with original recorded decision; not equivalent to modern hash-based review. Package audit acceptance alone does not certify individual rows. Wiki accepted-page rows lacking quality/scope/lineage are separate state leads, never promoted. Original promoted ledger remains unavailable; no source permission inferred."}
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","historical","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.historical);s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((x for x in reversed(fs) if Path(x.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Legacy schema audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
