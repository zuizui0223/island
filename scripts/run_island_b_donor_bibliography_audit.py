"""Version-specific donor bibliography recovery; no protected identifiers exported.

All public provider metadata is retrieved before joining to historical list IDs.
Same-version matching cannot prove the exact original citation text. No data
redistribution or origin/trait decisions are made.
"""
import argparse
import hashlib
import json
import re
import traceback
from pathlib import Path
import pandas as pd
from run_island_b_native_status_budget import INPUTS, TRAITS, load
from run_island_b_upstream_metadata_audit import read, sha, nonempty, gift_links

def canon_id(v):
    s = str(v).strip()
    if re.fullmatch(r"[0-9]+(?:\.0+)?", s):
        return str(int(s.split(".")[0]))
    return ""

def normalize_table(frame, fields):
    if not set(fields).issubset(frame.columns):
        raise ValueError("provider metadata missing required fields")
    z = frame[list(fields)].copy().fillna("")
    for c in fields:
        if c.endswith("_ID"):
            z[c] = z[c].map(canon_id)
        else:
            z[c] = z[c].map(lambda v: str(v).strip())
    return z.drop_duplicates()

def counts_for_lists(frozen, live_lists, refs, carriers):
    keys = ["list_ID", "entity_ID", "ref_ID", "taxon_ID"]
    f = normalize_table(frozen, keys + ["reference_type", "subset", "geo_entity"])
    live = normalize_table(live_lists.rename(columns={"type":"reference_type"}),
                           keys + ["reference_type", "subset", "geo_entity"])
    if f.list_ID.eq("").any() or f.list_ID.duplicated().any():
        raise ValueError("invalid historical list IDs")
    live = live[live.list_ID.isin(f.list_ID)].copy()
    ambiguous = set(live.loc[live.list_ID.duplicated(False), "list_ID"])
    live = live[~live.list_ID.isin(ambiguous)]
    j = f.merge(live, on="list_ID", how="left", indicator=True,
                suffixes=("_old", "_new"), validate="one_to_one")
    found = j._merge.eq("both")
    core = found.copy()
    for c in keys[1:]:
        core &= j[c+"_old"].eq(j[c+"_new"])
    extended = core.copy()
    for c in ["reference_type", "subset", "geo_entity"]:
        extended &= j[c+"_old"].eq(j[c+"_new"])
    refs = normalize_table(refs, ["ref_ID", "ref_long"])
    refs = refs[refs.ref_ID.isin(f.ref_ID)].copy()
    nrefs = f.ref_ID.nunique()
    present = set(refs.ref_ID)
    with_text = refs[refs.ref_long.map(nonempty)].copy()
    n_texts = with_text.groupby("ref_ID").ref_long.nunique()
    unique_text_ids = set(n_texts[n_texts.eq(1)].index)
    ambiguous_text_ids = set(n_texts[n_texts.gt(1)].index)
    core_text = core & j.ref_ID_old.isin(unique_text_ids)
    ext_text = extended & j.ref_ID_old.isin(unique_text_ids)
    core_ref_ids = set(j.loc[core_text,"ref_ID_old"])
    ext_ref_ids = set(j.loc[ext_text,"ref_ID_old"])
    def all_lists_verified(mask):
        return int(j.assign(ok=mask).groupby("ref_ID_old").ok.all().sum())
    return {
        "historical_lists": len(f),
        "historical_distinct_reference_ids": nrefs,
        "current_reference_ids_present": len(present),
        "current_reference_ids_with_one_nonempty_bibliography": len(unique_text_ids),
        "current_reference_ids_with_conflicting_bibliographies": len(ambiguous_text_ids),
        "historical_lists_found_unambiguous": int(found.sum()),
        "current_ambiguous_list_ids": len(ambiguous),
        "lists_matching_entity_reference_and_taxon_ids": int(core.sum()),
        "lists_also_matching_type_subset_and_region_name": int(extended.sum()),
        "lists_core_matching_with_unique_bibliography": int(core_text.sum()),
        "lists_extended_matching_with_unique_bibliography": int(ext_text.sum()),
        "distinct_reference_ids_core_matching_with_bibliography": len(core_ref_ids),
        "distinct_reference_ids_extended_matching_with_bibliography": len(ext_ref_ids),
        "reference_ids_all_historical_lists_core_matching_with_bibliography":
            all_lists_verified(core_text),
        "reference_ids_all_historical_lists_extended_matching_with_bibliography":
            all_lists_verified(ext_text),
        "carrier_rows_core_matching_with_bibliography":
            int(carriers.list_ID.isin(j.loc[core_text, "list_ID"]).sum()),
        "carrier_rows_extended_matching_with_bibliography":
            int(carriers.list_ID.isin(j.loc[ext_text, "list_ID"]).sum()),
    }

def fixture():
    old = pd.DataFrame({"list_ID":["1","2","3"],"entity_ID":["10","20","30"],
        "ref_ID":["4","4","5"],"taxon_ID":["6"]*3,"reference_type":["flora"]*3,
        "subset":["native"]*3,"geo_entity":["a","b","c"]})
    live = old.rename(columns={"reference_type":"type"}).copy()
    live.loc[1,"geo_entity"]="changed"
    live.loc[2,"ref_ID"]="8"
    refs = pd.DataFrame({"ref_ID":["4","5","5"],"ref_long":["text","old","other"]})
    car = pd.DataFrame({"list_ID":["1","1","2","3"]})
    q = counts_for_lists(old,live,refs,car)
    assert q["lists_matching_entity_reference_and_taxon_ids"]==2
    assert q["lists_extended_matching_with_unique_bibliography"]==1
    assert q["carrier_rows_core_matching_with_bibliography"]==3
    assert q["current_reference_ids_with_conflicting_bibliographies"]==1
    assert q["reference_ids_all_historical_lists_extended_matching_with_bibliography"]==0

def run(root, public):
    d,f=load(root)
    assert len(d)==928 and len(f)==81635
    ledger=read(root/next(iter(INPUTS)))
    z=ledger[ledger.trait_name.isin(TRAITS)&ledger.evidence_scope.eq("species_direct")&
        ledger.evidence_quality.isin(["high","medium"])&ledger.normalized_value.ne("")&
        ~ledger.normalized_value.str.contains("|",regex=False)]
    assert not z.duplicated(["accepted_species","trait_name"]).any()
    p=z.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    assert len(p)==2234
    a=read(root/"fixed/source/result/island_source_assignments.csv.gz")
    a=a[a.island_id.isin(f.island_id.astype(str))&a.source_mode.eq("geo_k5")&
        a.source_rank.astype(int).between(1,5)]
    assert len(a)==4640
    c=read(root/"fixed/source/source/gift_native_mainland_flora.csv.gz")
    c=c[c.entity_ID.isin(a.entity_ID)&c.work_species.isin(p.index)].copy()
    assert len(c)==36689 and c.list_ID.nunique()==321
    gp=root/"fixed/source/source/gift_eligible_mainland_lists.csv"
    mp=root/"fixed/source/source/gift_source_pool_manifest.json"
    assert sha(gp)=="1ed775a6788c42232d255ea988e2db1c757a153fbd09e2e424b1097354ee91ef"
    assert sha(mp)=="8e8f6676327dc24f150226f09de8f726ec4e02d18b962815767125749ed0c8cd"
    assert json.loads(mp.read_text())["gift_version"]=="3.2"
    g=read(gp)
    assert gift_links(c,g)["distinct_reference_ids_on_valid_lists"]==74
    g=g[g.list_ID.isin(c.list_ID)].copy()
    assert len(g)==321
    lpath=public/"lists.json";rpath=public/"references.json"
    l=json.loads(lpath.read_text());r=json.loads(rpath.read_text())
    if not isinstance(l,list) or not isinstance(r,list) or not l or not r:
        raise ValueError("invalid public response")
    q=counts_for_lists(g,pd.DataFrame(l),pd.DataFrame(r),c)
    return {"status":"version_specific_public_bibliography_recovery_not_historical_text_proof",
        "gift_version_requested":"3.2","frozen_inputs_verified":True,
        "full_public_list_rows":len(l),"full_public_reference_rows":len(r),
        "public_lists_sha256":sha(lpath),"public_references_sha256":sha(rpath),
        "donor_bibliography":q,"original_citation_text_byte_identity_verified":False,
        "new_biological_fits":0,"new_origin_or_trait_labels":0,
        "rights_clearance":False,"protected_ids_or_bibliographies_exported":False,
        "limits":"The original donor metadata preserves list and reference IDs, not full citation text. Current same-version provider metadata supplies candidate bibliography and list identity checks; it is not historical byte equality, primary-source review, or permission."}

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path);ap.add_argument("--public",type=Path)
    ap.add_argument("--output",type=Path);ap.add_argument("--test-only",action="store_true")
    args=ap.parse_args()
    try:
        fixture()
        if args.test_only:
            print("Bibliography join, conflict, and carrier accounting fixture passed")
        else:
            q=run(args.root,args.public)
            args.output.parent.mkdir(parents=True,exist_ok=True)
            args.output.write_text(json.dumps(q,sort_keys=True,indent=2)+"\n")
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Bibliography audit stopped: "+type(e).__name__+" at "+
                         Path(last.filename).name+":"+str(last.lineno)) from None
