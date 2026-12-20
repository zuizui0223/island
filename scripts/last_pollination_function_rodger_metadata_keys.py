"""Public Rodger metadata-only join keys; no protected inputs or outcome columns.

Attribution: Rodger et al. (2021), Science Advances, doi:10.1126/sciadv.abd3524.
Figshare 10.6084/m9.figshare.14607882.v1, CC BY 4.0. Derived opaque keys,
not a redistribution of the original records. No raw names, publications,
coordinates, or reproductive outcomes are emitted.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from last_pollination_function_carrier_census import key, obtain, present, reader


def digest(s):
    return hashlib.sha256(key(s).encode("utf-8")).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    data, sha = obtain("rodger")
    rd, codec = reader(data)
    cols = {"taxon", "study", "source.dataset"}
    if not cols.issubset(rd.fieldnames or []):
        raise ValueError("metadata schema changed")
    rows = set()
    source_counts = Counter()
    incomplete = 0
    for r in rd:
        source = key(r["source.dataset"])
        if source not in {"glopl", "konstanz", "stellenbosch"}:
            source = "unknown"
        source_counts[source] += 1
        if not present(r["taxon"]) or not present(r["study"]):
            incomplete += 1
            continue
        rows.add((digest(r["taxon"]), digest(r["study"]), source))
    result = {
        "source_doi": "10.6084/m9.figshare.14607882.v1",
        "license": "CC BY 4.0",
        "csv_sha256": sha,
        "codec": codec,
        "normalization": "strip, collapse whitespace, replace underscore with space, casefold, SHA256 UTF-8",
        "source_row_counts": dict(source_counts),
        "incomplete_rows": incomplete,
        "unique_public_metadata_key_triples": len(rows),
        "protected_input_accessed": False,
        "effect_values_used": False,
        "keys": sorted(rows),
    }
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, sort_keys=True) + "\n")
    print(json.dumps({k:v for k,v in result.items() if k!="keys"}, sort_keys=True))


if __name__ == "__main__":
    main()
