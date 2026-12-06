"""Recover archived GIFT list-reference links and compare B atomic states with v1.

Aggregate-only diagnostic under the original source custody. Exact historical
GIFT joins are separate from later v1 state overlap, which is only a candidate
provenance route, not proof of the original observation or redistribution rights.
"""
import argparse
import hashlib
import json
import traceback
from pathlib import Path
import pandas as pd
from run_island_b_native_status_budget import INPUTS, TRAITS, load

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def read(p, **kw):
    return pd.read_csv(p, dtype=str, keep_default_na=False, **kw)

def gift_links(carriers, lists):
    if lists.list_ID.duplicated().any():
        raise ValueError("duplicate historical GIFT list identity")
    pairs = carriers[["list_ID", "entity_ID"]].drop_duplicates()
    if pairs.list_ID.duplicated().any():
        raise ValueError("inconsistent donor region for a list")
    j = pairs.merge(lists[["list_ID", "entity_ID", "ref_ID"]],
                    on="list_ID", how="left", suffixes=("_frozen", "_metadata"),
                    indicator=True, validate="one_to_one")
    match = j._merge.eq("both")
    region = match & j.entity_ID_frozen.eq(j.entity_ID_metadata)
    refs = j.ref_ID.fillna("").str.fullmatch(r"[1-9][0-9]*")
    valid = region & refs
    return {
        "frozen_unique_lists": len(j),
        "lists_found_in_historical_metadata": int(match.sum()),
        "list_region_identity_matches": int(region.sum()),
        "lists_with_same_region_and_positive_reference_id": int(valid.sum()),
        "distinct_reference_ids_on_valid_lists": int(j.loc[valid, "ref_ID"].nunique()),
        "carrier_rows_with_valid_historical_reference_link":
            int(carriers.list_ID.isin(j.loc[valid, "list_ID"]).sum()),
    }

def single_state(s):
    try:
        v = json.loads(s)
        if isinstance(v, list) and len(v) == 1 and isinstance(v[0], str):
            return v[0]
    except (TypeError, ValueError):
        pass
    return None

def nonempty(s):
    return isinstance(s, str) and s.strip().casefold() not in {
        "", "unknown", "unresolved", "na", "nan", "none", "null"
    }

def trait_overlap(b, upstream):
    key = ["accepted_species", "trait_name"]
    if b.duplicated(key).any() or upstream.duplicated(key).any():
        raise ValueError("ambiguous atomic key")
    upstream = upstream[key + ["state_set", "quality", "source_lineages"]].copy()
    upstream["upstream_single_state"] = upstream.state_set.map(single_state)
    j = b.merge(upstream, on=key, how="left", indicator=True, validate="one_to_one")
    j["key_match"] = j._merge.eq("both")
    j["state_match"] = j.key_match & j.normalized_value.eq(j.upstream_single_state)
    j["quality_match"] = j.state_match & j.evidence_quality.eq(j.quality)
    j["lineage_candidate"] = j.state_match & j.source_lineages.map(
        lambda s: nonempty(s) and any(nonempty(t) for t in s.split("|")))
    j["quality_and_lineage_candidate"] = j.quality_match & j.lineage_candidate
    cols = ["key_match", "state_match", "quality_match", "lineage_candidate",
            "quality_and_lineage_candidate"]
    def count(z):
        return {"frozen_values": len(z), **{c: int(z[c].sum()) for c in cols}}
    return {"all": count(j),
            "by_trait": {t: count(z) for t, z in j.groupby("trait_name")},
            "species_all_three_exact_state_matches":
                int(j.groupby("accepted_species").state_match.all().sum()),
            "species_all_three_exact_state_and_lineage_candidates":
                int(j.groupby("accepted_species").lineage_candidate.all().sum())}

def run(root, v1):
    # Recheck original biological subset; no model estimation.
    d, f = load(root)
    assert len(d) == 928 and len(f) == 81635
    ledger = read(root / next(iter(INPUTS)))
    z = ledger[ledger.trait_name.isin(TRAITS) &
               ledger.evidence_scope.eq("species_direct") &
               ledger.evidence_quality.isin(["high", "medium"]) &
               ledger.normalized_value.ne("") &
               ~ledger.normalized_value.str.contains("|", regex=False)].copy()
    assert not z.duplicated(["accepted_species", "trait_name"]).any()
    p = z.pivot(index="accepted_species", columns="trait_name",
                values="normalized_value").dropna(subset=list(TRAITS))
    assert len(p) == 2234
    b = z[z.accepted_species.isin(p.index)][
        ["accepted_species", "trait_name", "normalized_value", "evidence_quality"]]
    assert len(b) == 6702
    a = read(root / "fixed/source/result/island_source_assignments.csv.gz")
    a = a[a.island_id.isin(f.island_id.astype(str)) &
          a.source_mode.eq("geo_k5") &
          a.source_rank.astype(int).between(1, 5)]
    assert len(a) == 4640
    donors = read(root / "fixed/source/source/gift_native_mainland_flora.csv.gz")
    donors = donors[donors.entity_ID.isin(a.entity_ID) &
                    donors.work_species.isin(p.index)]
    assert len(donors) == 36689 and donors.list_ID.nunique() == 321
    gpath = root / "fixed/source/source/gift_eligible_mainland_lists.csv"
    mpath = root / "fixed/source/source/gift_source_pool_manifest.json"
    g = {"historical_list_metadata_present": gpath.is_file(),
         "historical_manifest_present": mpath.is_file()}
    if gpath.is_file():
        g["historical_list_metadata_sha256"] = sha(gpath)
        g.update(gift_links(donors, read(gpath)))
    if mpath.is_file():
        manifest = json.loads(mpath.read_text())
        g["historical_manifest_sha256"] = sha(mpath)
        # Export only booleans for fixed known contract/version.
        g["manifest_declares_gift_3_2"] = manifest.get("gift_version") == "3.2"
        g["expected_contract_matches"] = (
            manifest.get("contract") == "chapter1_pr138_gift_source_pool_v1")
    upstream = read(v1 / "direct_species_trait_ledger.csv.gz")
    t = trait_overlap(b, upstream[upstream.trait_name.isin(TRAITS)])
    return {
        "status": "historical_gift_and_candidate_atomic_provenance_audit",
        "original_islands": len(d), "reference_species": len(p),
        "exact_five_input_hashes_verified": True,
        "gift": g, "later_v1_atomic_overlap": t,
        "v1_atomic_ledger_sha256": sha(v1 / "direct_species_trait_ledger.csv.gz"),
        "new_origin_or_trait_labels": 0, "new_biological_fits": 0,
        "raw_identifiers_or_reference_ids_exported": False,
        "rights_clearance": False,
        "limits": "Historical list ID/region/reference linkage is not primary bibliography or a license. Later v1 exact state/quality/lineage overlap is a candidate source trace, not proof of original B evidence identity or rights. No provider data substituted."
    }

def fixture():
    c = pd.DataFrame({"list_ID":["1","1","2","3"],
                      "entity_ID":["10","10","20","30"]})
    m = pd.DataFrame({"list_ID":["1","2"],"entity_ID":["10","21"],
                      "ref_ID":["42","43"]})
    a = gift_links(c,m)
    assert a["lists_with_same_region_and_positive_reference_id"] == 1
    assert a["carrier_rows_with_valid_historical_reference_link"] == 2
    b = pd.DataFrame({"accepted_species":["A a","B b","C c"],
         "trait_name":["x"]*3,"normalized_value":["red","blue","red"],
         "evidence_quality":["high","high","high"]})
    u = pd.DataFrame({"accepted_species":["A a","B b"],
         "trait_name":["x"]*2,"state_set":['["red"]','["red","blue"]'],
         "quality":["medium","high"],"source_lineages":["private","private"]})
    t = trait_overlap(b,u)["all"]
    assert t == {"frozen_values":3,"key_match":2,"state_match":1,
        "quality_match":0,"lineage_candidate":1,"quality_and_lineage_candidate":0}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path)
    ap.add_argument("--v1", type=Path)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--test-only", action="store_true")
    args = ap.parse_args()
    try:
        fixture()
        if args.test_only:
            print("Synthetic provenance accounting fixtures passed")
        else:
            result = run(args.root, args.v1)
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
            print("Historical metadata and later atomic candidate overlap audited; counts only.")
    except Exception as e:
        last = traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Provenance audit stopped: " + type(e).__name__ +
                         " at " + Path(last.filename).name + ":" +
                         str(last.lineno)) from None
