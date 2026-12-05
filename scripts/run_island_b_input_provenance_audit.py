"""Source metadata availability in the exact B input subset; not a licence decision.

No species, island, donor or source-reference identity is emitted. The audit
does not use fresh provider records to invent historical provenance. In
particular, a nonempty source field or the parent's release policy does not
certify redistribution of an Article B trait value.
"""
import argparse, hashlib, json, re, traceback
from collections import Counter
from pathlib import Path
import pandas as pd
from run_island_b_native_status_budget import INPUTS, TRAITS, load

def metadata(frame, known_fields):
    # Fixed field allowlist: do not export arbitrary column names, cell
    # values, URL hosts, citation hashes or source reference identifiers.
    stats={}
    for c in known_fields:
        if c not in frame:
            stats[c]={"present":False}
            continue
        x=frame[c].fillna("").astype(str).str.strip()
        good=~x.str.casefold().isin({"","nan","none","null","na","unknown","unresolved"})
        stats[c]={"present":True,"nonempty_rows":int(good.sum()),
                  "distinct_nonempty_values":int(x[good].nunique())}
    return stats

SOURCE_FIELDS=("source_lineages","source_lineage","source_groups","source_group",
    "source_type","source_name","source","source_url","source_id","source_doi",
    "source_citation","citation","citation_id","reference","reference_id","ref_ID",
    "ref_id","evidence_source","evidence_url","evidence_citation","provenance",
    "license","licence","source_license","redistribution_status","datasetKey",
    "dataset_key","download_key","download_doi","gbif_download_doi","gbifID",
    "dataset_id","list_ID","list_id","GIFT_version","gift_version","database_version")

# These are metadata availability categories, NOT approved release status.
def summary(root):
    for p,h in INPUTS.items():
        assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    d,f=load(root) # replays the exact original 928-island/2234-species selection
    assert len(d)==928 and len(f)==81635
    keys=list(INPUTS)
    ledger=pd.read_csv(root/keys[0],dtype=str)
    z=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq("species_direct")&
        ledger.evidence_quality.isin(["high","medium"])&ledger.normalized_value.notna()&
        ~ledger.normalized_value.astype(str).str.contains("|",regex=False)].copy()
    assert not z.duplicated(["accepted_species","trait_name"]).any()
    p=z.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    assert len(p)==2234
    selected=z[z.accepted_species.isin(p.index)].copy()
    assert len(selected)==6702 and selected.groupby("trait_name").size().eq(2234).all()
    trait_meta=metadata(selected,SOURCE_FIELDS)
    # Count whether an actual source identifier/locator is present, separate
    # from a human-readable provider or extraction label.
    locators=("source_lineages","source_lineage","source_url","source_id","source_doi",
              "source_citation","citation","citation_id","reference","reference_id",
              "ref_ID","ref_id","evidence_url","evidence_citation")
    available=[c for c in locators if c in selected]
    has=pd.Series(False,index=selected.index)
    for c in available:
        x=selected[c].fillna("").astype(str).str.strip().str.casefold()
        has|=~x.isin({"","nan","none","null","na","unknown","unresolved"})
    fields={"selected_values":len(selected),"selected_species":len(p),
            "quality_counts":{str(k):int(v) for k,v in selected.evidence_quality.value_counts().items()},
            "retained_source_metadata":trait_meta,
            "rows_with_any_locator_field_nonempty":int(has.sum()),
            "rows_without_any_locator_field":int((~has).sum()),
            "by_axis":{t:{"rows":2234,"nonempty_locator_rows":int(has[selected.trait_name.eq(t)].sum())} for t in TRAITS},
            "species_all_three_values_have_nonempty_locator":int(has.groupby(selected.accepted_species).all().sum())}
    # Frozen island-status rows, not the raw GBIF download ledger.
    origin=pd.read_csv(root/keys[1],dtype=str)
    fk=f[["island_id","accepted_species"]].astype(str)
    origin=origin.merge(fk,on=["island_id","accepted_species"],validate="many_to_one")
    assert len(origin)==81635
    assignments=pd.read_csv(root/keys[3],dtype=str)
    assignments=assignments[assignments.island_id.isin(fk.island_id)&assignments.source_mode.eq("geo_k5")&
                            assignments.source_rank.astype(int).between(1,5)].copy()
    assert len(assignments)==928*5
    donors=set(assignments.entity_ID)
    native=pd.read_csv(root/keys[4],dtype=str)
    # Donor rows for the fixed complete reference and selected comparison
    # regions, before island-specific focal-species exclusion.
    native=native[native.entity_ID.isin(donors)&native.work_species.isin(p.index)].copy()
    result={"status":"exact_article_b_input_metadata_availability_not_rights_clearance",
        "five_input_hashes_verified":True,"original_parent":928,"reference_species":2234,
        "trait_reference":fields,
        "frozen_island_status":{"rows":len(origin),"retained_source_metadata":metadata(origin,SOURCE_FIELDS)},
        "frozen_donor_assignments":{"rows":len(assignments),"distinct_donor_regions":len(donors),
            "retained_source_metadata":metadata(assignments,SOURCE_FIELDS)},
        "frozen_donor_carrier_rows":{"rows":len(native),"distinct_species":int(native.work_species.nunique()),
            "distinct_regions":int(native.entity_ID.nunique()),"retained_source_metadata":metadata(native,SOURCE_FIELDS)},
        "actual_redistribution_permission_certified":False,"new_rights_decisions":0,
        "original_status_changed":0,"new_effect_fit":False,"source_identity_values_exported":False,
        "limits":"Nonempty metadata does not establish accurate citation, exact primary-source identity, or reuse rights. This audit checks frozen input metadata, not all upstream source files. Donor counts precede focal name exclusion. No historical version is imputed from a later API retrieval."}
    return result

def fixture():
    x=pd.DataFrame({"source_url":["",None,"unknown","url:test"],"source_group":["x"]*4,"accepted_species":["private"]*4})
    y=metadata(x,("source_url","source_group","license"))
    assert y["source_url"]=={"present":True,"nonempty_rows":1,"distinct_nonempty_values":1}
    assert y["license"]=={"present":False}
    assert "url:test" not in json.dumps(y) and "private" not in json.dumps(y)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    try:
        fixture()
        if a.test_only:
            print("Anonymous metadata audit fixtures passed")
        else:
            if a.root is None or a.output is None:raise ValueError("source root and output required")
            out=summary(a.root)
            a.output.parent.mkdir(parents=True,exist_ok=True)
            a.output.write_text(json.dumps(out,sort_keys=True,indent=2)+"\n")
            print("Exact Article B source metadata availability audited; no protected identity values exported or rights granted.")
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Source metadata audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
