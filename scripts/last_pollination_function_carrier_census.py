"""Outcome-blind upper-bound carrier census; no biological effect values used or emitted."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET

from last_pollination_function_source_preflight import read_bytes

FILES = {
    "page": (30155367, 157105, "dc493fa8966cd4fda26f692bdbda1038", "e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a"),
    "page_doc": (30332925, 16030, "fa0f064c52945c9d084476a044a99e41", None),
    "rodger": (28041726, 688699, "2e16349bb80d7337fed63096424d6392", "38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a"),
    "rodger_doc": (28041729, 4568, "27ec5c586241c122fe42ab3d058b8c63", "ecd043f8f5b6def23ff3c6ec568446604a016a9e6ac9cdf25823cb0ac45d9194"),
}
LEDGER_SHA = "9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745"
TRAITS = {
    "tube_depth_class": {"absent_or_open", "shallow", "deep"},
    "self_incompatibility": {"SC", "SI"},
    "autonomous_selfing_capacity": {"autonomous", "delayed", "absent"},
}
PAGE_KEYS = ("studyID", "study.year", "latitude", "longitude", "plant.species", "effectiveness.metric", "effectiveness.average.units")
PAGE_META = (*PAGE_KEYS, "crop", "pollinator.group", "pollinator.taxon")
MISSING = {"", "na", "nan", "n/a", "null", "none", "unknown"}


def key(s):
    return " ".join(str(s or "").replace("_", " ").casefold().split())


def present(s):
    return key(s) not in MISSING


def obtain(label):
    file_id, size, md5, sha = FILES[label]
    data = read_bytes(f"https://ndownloader.figshare.com/files/{file_id}", 10_000_000)
    actual = hashlib.sha256(data).hexdigest()
    if len(data) != size or hashlib.md5(data, usedforsecurity=False).hexdigest() != md5 or (sha and actual != sha):
        raise ValueError("pinned source bytes mismatch: " + label)
    return data, actual


def reader(data):
    try:
        t = data.decode("utf-8-sig")
        codec = "utf-8-sig"
    except UnicodeDecodeError:
        t = data.decode("latin-1")
        codec = "latin-1"
    return csv.DictReader(io.StringIO(t, newline="")), codec


def docx_paragraphs(data):
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    return [" ".join(t.text or "" for t in p.findall(".//w:t", ns)).strip()
            for p in root.findall(".//w:p", ns)]


def load_ledger(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != LEDGER_SHA:
        raise ValueError("original Direct ledger hash mismatch")
    selected = defaultdict(dict)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            trait, value = r["trait_name"], r["normalized_value"].strip()
            if trait not in TRAITS or value not in TRAITS[trait]:
                continue
            if r["evidence_scope"] != "species_direct" or r["evidence_quality"] not in {"high", "medium"}:
                continue
            name = key(r["accepted_species"])
            if name in selected[trait]:
                raise ValueError("duplicate retained atomic trait carrier")
            selected[trait][name] = value
    return selected


def counts(contexts, study_idx, species_idx, states=None):
    species = {c[species_idx] for c in contexts}
    studies = {c[study_idx] for c in contexts if present(c[study_idx])}
    base = {"contexts": len(contexts), "species": len(species), "study_keys": len(studies),
            "genera": len({x.split()[0] for x in species if x})}
    if states is not None:
        strata = {}
        for state in ("deep", "shallow_open", "autonomous", "absent"):
            subset = [c for c in contexts if states.get(c[species_idx]) == state]
            if subset:
                strata[state] = counts(subset, study_idx, species_idx)
        base["strata"] = strata
    return base


def page_census(rows, ledger):
    # Broad upper bounds: any recorded non-Bombus taxon (including nonbees)
    # in the same complete context, then non-Apis bee-labelled taxa.
    # These are potential pairs, NOT adjudicated independent publications,
    # conspecific pollen metrics, exact within-season trials, or eligible fits.
    groups = defaultdict(set)
    bees = defaultdict(set)
    wild = defaultdict(set)
    levels = {c: Counter() for c in ("crop", "pollinator.group", "effectiveness.metric", "effectiveness.average.units")}
    for r in rows:
        for c in levels:
            levels[c][str(r[c] or "")] += 1
        if not all(present(r[c]) for c in PAGE_KEYS) or not present(r["pollinator.taxon"]):
            continue
        context = tuple(key(r[c]) for c in PAGE_KEYS)
        taxon = key(r["pollinator.taxon"])
        group = key(r["pollinator.group"])
        genus = taxon.split()[0]
        role = "bombus" if genus == "bombus" else "other"
        groups[context].add(role)
        # deliberately permissive lexical candidate, not taxonomic confirmation
        if genus == "bombus" or ("bee" in group and genus not in {"apis", "bombus"} and "honey" not in group):
            bees[context].add(role)
            if key(r["crop"]) in {"no", "n", "false", "0", "wild", "non crop", "non-crop", "noncrop"}:
                wild[context].add(role)
    def paired(g):
        return sorted(c for c,v in g.items() if v == {"bombus", "other"})
    def panel(g):
        p = paired(g)
        ans = {"unmatched_to_traits": counts(p, 0, 4)}
        if ledger is not None:
            tube = {n: "deep" if v == "deep" else "shallow_open"
                    for n,v in ledger["tube_depth_class"].items()}
            m = [c for c in p if c[4] in tube]
            ans["exact_direct_HM_tube"] = counts(m, 0, 4, tube)
        return ans
    return {"public_rows": len(rows), "public_metadata_levels": {c: dict(v) for c,v in levels.items()},
            "max_any_other_taxon": panel(groups), "candidate_non_ap_is_bees": panel(bees),
            "candidate_wild_bee_pairs": panel(wild),
            "claim": "Upper bounds only; studyID is not validated publication identity, period not validated, metric and trait-source independence not adjudicated."}


def rodger_census(data, ledger):
    rd, codec = reader(data)
    fields = rd.fieldnames or []
    # Exact field candidates only; refuse ambiguity. This is an optimistic
    # all-recorded bound before source-disjointness and endpoint adjudication.
    aliases = {
        "species": {"species", "speciesname", "plant_species", "species_name", "taxon", "taxon_name",
                    "accepted_species", "species_accepted", "species.accepted", "taxonname", "taxon_name_accepted",
                    "species_full", "sp", "name", "species.wcvp", "species_accepted_name", "speciesaccepted"},
        "study": {"reference", "ref", "reference_id", "referenceid", "study", "studyid", "study_id",
                  "publication", "doi", "citation", "refid", "ref_id", "reference_key", "pubid", "studyref"},
    }
    found = {a: [f for f in fields if f.casefold() in keys] for a,keys in aliases.items()}
    species_cols = found["species"]
    study_cols = found["study"]
    out = {"codec": codec, "header": fields, "exact_field_candidates": found,
           "claim": "All-source potential carrier counts; no GloPL disjointness or experimental eligibility established."}
    n = 0
    species = set()
    candidate = set()
    studies = set()
    # Count species only when one exact field candidate; never select an ambiguous field.
    for row in rd:
        n += 1
        if len(species_cols) != 1 or not present(row[species_cols[0]]):
            continue
        s = key(row[species_cols[0]])
        species.add(s)
        if len(study_cols) == 1 and present(row[study_cols[0]]):
            t = key(row[study_cols[0]])
            studies.add(t)
        else:
            t = ""
        candidate.add((t,s))
    out.update(public_rows=n, distinct_species_candidates=len(species), distinct_study_keys=len(studies))
    if ledger is not None and len(species_cols)==1:
        sc = ledger["self_incompatibility"]
        auto = {n: "absent" if v=="absent" else "autonomous" for n,v in ledger["autonomous_selfing_capacity"].items()}
        eligible = [c for c in candidate if sc.get(c[1])=="SC" and c[1] in auto]
        out["exact_SC_and_autonomy_upper_bound"] = counts(eligible, 0, 1, auto)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ledger", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    ledger = load_ledger(args.ledger) if args.ledger else None
    loaded = {k: obtain(k) for k in FILES}
    page, page_codec = reader(loaded["page"][0])
    if not set(PAGE_META).issubset(page.fieldnames or []):
        raise ValueError("page metadata schema changed")
    # Values of effectiveness.average and visit.value are intentionally never selected.
    rows = [{c:r[c] for c in PAGE_META} for r in page]
    rd, doc_codec = reader(loaded["rodger_doc"][0])
    if rd.fieldnames != ["Column","Description"]:
        raise ValueError("Rodger dictionary header mismatch")
    data = {
        "source_license": "CC BY 4.0 exact DataCite DOI records; deposit receipt 16126931534",
        "source_sha256": {k:v[1] for k,v in loaded.items()},
        "ledger_sha256": LEDGER_SHA if ledger is not None else None,
        "outcome_values_used": False, "fit": False, "independent_support_established": False,
        "page_codec": page_codec, "page_public_dictionary": docx_paragraphs(loaded["page_doc"][0]),
        "rodger_dictionary_codec": doc_codec, "rodger_public_dictionary": list(rd),
        "page": page_census(rows, ledger),
        "rodger": rodger_census(loaded["rodger"][0], ledger),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, ensure_ascii=True, sort_keys=True) + "\n")
    print(json.dumps({"page": {k:v for k,v in data["page"].items() if k!="public_metadata_levels"},
                      "rodger": data["rodger"], "outcomes_used": False}, sort_keys=True))


if __name__ == "__main__":
    main()
