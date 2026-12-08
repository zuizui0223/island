"""Author-only frozen rights-ledger planning; no rights promotion or model fit."""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path

import pandas as pd

PINS = {
    "rights": "6c5f2577e85e95e841b8659427e27c72ce631f59a3da5a335f54f505de5ea32a",
    "source": "5d3e5ea80e1cf9757cc7b3bbb64db2ca67f0b8ecce7f7f52668472511f07ad36",
}
FAMILIES = ["database:floraweb_biolflor", "database:pladias", "domain:europepmc.org"]


def main():
    parser = argparse.ArgumentParser(__doc__)
    for name in PINS:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    for name, digest in PINS.items():
        assert hashlib.sha256(getattr(args, name).read_bytes()).hexdigest() == digest
    with zipfile.ZipFile(args.rights) as z:
        assert z.testzip() is None
        d = pd.read_csv(z.open("CELL_RELEASE_RIGHTS.csv.gz"), compression="gzip")
    assert len(d) == 222688
    assert d.release_status.value_counts().to_dict() == {
        "rights_review_required": 176413, "redistributable": 46274, "semantic_review_required": 1}
    pending = d.loc[d.release_status.eq("rights_review_required")].copy()
    blockers = pending.blocked_source_families.map(lambda s: frozenset(str(s).split("|")))
    assert (blockers.map(len) == pending.blocked_source_family_count).all()
    scenarios = {}
    for label, f in (("biolflor_only", FAMILIES[:1]), ("pladias_only", FAMILIES[1:2]),
                     ("both_providers", FAMILIES[:2]), ("both_plus_europepmc", FAMILIES)):
        unlock = pending.loc[blockers.map(lambda x: x <= set(f))]
        scenarios[label] = {"families": f, "additional_cells": len(unlock),
                            "additional_by_axis": unlock.axis.value_counts().to_dict()}
    with zipfile.ZipFile(args.source) as z:
        assert z.testzip() is None
        s = pd.read_csv(z.open("SOURCE_LINEAGE_DETAILS.csv"))
        t = pd.read_csv(z.open("direct_species_trait_ledger.csv.gz"), compression="gzip",
                        usecols=["axis", "trait_name", "source_lineages", "resolution_status"])
    p = t.loc[t.axis.eq("reproductive_assurance") & t.resolution_status.eq("resolved")]
    feature_counts = {}
    for row in s.loc[s.source_family.eq(FAMILIES[1])].itertuples():
        feature = row.source_lineage.split(":")[2]
        hit = p.source_lineages.fillna("").str.split("|").map(lambda x: row.source_lineage in x)
        assert feature not in feature_counts
        feature_counts[feature] = {"direct_reproductive_rows": int(hit.sum()),
                                   "by_trait": p.loc[hit, "trait_name"].value_counts().to_dict()}
    print(json.dumps({"archive_hashes": PINS, "single_blocker_review_cells": int((blockers.map(len) == 1).sum()),
                      "scenarios": scenarios, "pladias_historical_features": feature_counts,
                      "newly_authorized_cells": 0, "interpretation": "counterfactual ceilings for v1 axis cells only; not H1 lineage or reviewer-access clearance"}, indent=2))


if __name__ == "__main__":
    main()
