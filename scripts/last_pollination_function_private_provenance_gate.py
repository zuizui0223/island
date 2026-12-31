"""Reproduce the outcome-blind Rodger provenance gate from private verified inputs.

Do not upload the input files or individual match keys. Output aggregate counts only.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
import zipfile
from pathlib import Path

PINS = {
    "keys": "1ba52cbace5b5a62c4685c0e266ce36fa404ddfeaacf18a20250574af499a9f4",
    "ledger": "9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745",
    "source": "5e9c887e093c42eb720f3abd2dc85701ce123fb7fe888c916dc4098ac898ccdd",
}
TRAITS = {"self_incompatibility": {"SC", "SI"},
          "autonomous_selfing_capacity": {"autonomous", "delayed", "absent"}}


def key(s):
    return " ".join(str(s or "").replace("_", " ").casefold().split())


def digest(s):
    return hashlib.sha256(key(s).encode("utf-8")).hexdigest()


def verify(path, label):
    with path.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != PINS[label]:
            raise ValueError("Input hash mismatch: " + label)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--keys", type=Path, required=True)
    p.add_argument("--ledger", type=Path, required=True)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    for k in PINS:
        verify(getattr(a, k), k)
    with zipfile.ZipFile(a.keys) as z:
        if z.testzip() is not None:
            raise ValueError("metadata ZIP CRC failed")
        public = json.loads(z.read("rodger-keys.json"))
    rows = [tuple(r) for r in public["keys"]]
    glopl_studies = {study for _, study, source in rows if source == "glopl"}
    rows = [r for r in rows if r[2] in {"konstanz", "stellenbosch"}
            and r[1] not in glopl_studies]
    eligible = {r[0] for r in rows}
    traits = collections.defaultdict(dict)
    genus = {}
    with gzip.open(a.ledger, "rt", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            h = digest(r["accepted_species"])
            t, v = r["trait_name"], r["normalized_value"].strip()
            if h not in eligible or v not in TRAITS.get(t, set()):
                continue
            if r["evidence_scope"] != "species_direct" or r["evidence_quality"] not in {"high", "medium"}:
                continue
            if t in traits[h]:
                raise ValueError("Duplicate selected trait")
            traits[h][t] = r
            genus[h] = key(r["accepted_species"]).split()[0]
    matched = {h: r for h, r in traits.items()
               if r.get("self_incompatibility", {}).get("normalized_value") == "SC"
               and "autonomous_selfing_capacity" in r}
    src = {}
    with zipfile.ZipFile(a.source) as z:
        if z.testzip() is not None:
            raise ValueError("source ZIP CRC failed")
        data = gzip.decompress(z.read("direct_species_trait_ledger.csv.gz")).decode("utf-8-sig")
        for r in csv.DictReader(io.StringIO(data)):
            h, t = digest(r["accepted_species"]), r["trait_name"]
            if h in matched and t in matched[h]:
                if (h, t) in src:
                    raise ValueError("Duplicate provenance trait")
                src[h, t] = r
    if len(src) != 2 * len(matched):
        raise ValueError("Incomplete provenance join")

    def count(ss):
        rr = [r for r in rows if r[0] in ss]
        plants = {r[0] for r in rr}
        auto = {h for h in plants if matched[h]["autonomous_selfing_capacity"]["normalized_value"] in {"autonomous", "delayed"}}
        absent = plants - auto

        def c(s):
            return {"plants": len(s), "studies": len({r[1] for r in rr if r[0] in s}),
                    "genera": len({genus[h] for h in s})}

        return {"total": c(plants), "autonomous_or_delayed": c(auto), "absent": c(absent),
                "genera_both": len({genus[h] for h in auto} & {genus[h] for h in absent})}

    def label(h, word):
        return any(word in (src[h, t]["source_lineages"] + "|" + src[h, t]["source_groups"]).casefold()
                   for t in matched[h])

    allset = set(matched)
    consistent = {h for h in matched
                  if all(src[h, t]["normalized_value"].strip() == matched[h][t]["normalized_value"].strip()
                         for t in matched[h])}
    rodger = {h for h in matched if label(h, "rodger")}
    glopl = {h for h in matched if label(h, "glopl")}
    stages = {
        "all": count(allset),
        "exact_original_normalized_value_match": count(consistent),
        "rodger_label_any": count(rodger),
        "glopl_label_any": count(glopl),
        "without_explicit_rodger_or_glopl_labels": count(allset - rodger - glopl),
        "consistent_and_without_explicit_rodger_or_glopl_labels": count(consistent - rodger - glopl),
    }
    result = {
        "input_sha256": PINS,
        "matched_provenance_trait_rows": len(src),
        "consistent_normalized_value_rows": sum(
            src[h, t]["normalized_value"].strip() == matched[h][t]["normalized_value"].strip()
            for h, t in src),
        "rodger_label_on_autonomy_rows": sum(
            "rodger" in src[h, "autonomous_selfing_capacity"]["source_lineages"].casefold()
            for h in matched),
        "stages": stages,
        "absence_stratum_minimum_plants": 15,
        "absence_stratum_gate_passed_after_explicit_source_screen":
            stages["without_explicit_rodger_or_glopl_labels"]["absent"]["plants"] >= 15,
        "independence_certified": False,
        "outcomes_used": False,
        "fit_performed": False,
        "decision": "Stop; independent-comparator upper bound fails prespecified support.",
    }
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
