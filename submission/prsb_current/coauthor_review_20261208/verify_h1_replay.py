"""Check Table S2c against the frozen results and the separate sensitivity."""
import csv
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "results/h1_final_traitwise_t_20261004").is_dir())

def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    by_key = {tuple(r[k] for k in ("evidence_scope", "flora_scope", "context", "outcome")): r for r in rows}
    assert len(rows) == len(by_key) == 112
    return by_key

original = read(ROOT / "results/h1_final_traitwise_t_20261004/traitwise_results.csv")
boundary = read(ROOT / "research/h1_boundary_sensitivity_20261208/boundary_sensitivity_readback.csv")
audit = read(HERE / "Table_S2c_H1_replay.csv")
assert original.keys() == boundary.keys() == audit.keys()
counts = Counter()
for key, row in audit.items():
    ref, alt = original[key], boundary[key]
    face = row["prior_sensitivity_face"]
    assert face == alt["face"] and alt["status"] == "ok"
    assert all(row[k] == ref[k] for k in ("n_islands", "n_species_trials"))
    ok = row["status"] == "ok"
    if not ok:
        assert key == ("all", "wcvp", "northern_high_latitude", "generalized_form")
        assert row["status"] == "optimizer_failure"
    checks = []
    for name in ("estimate", "se", "ci_low", "ci_high", "p_two_sided", "effective_clusters", "maximum_cluster_variance_share"):
        value = float(ref[name])
        assert value == float(row[name + "_original"])
        raw = row[name + "_rerun"]
        assert bool(raw) == ok
        within = ok and abs(float(raw) - value) <= 1e-7 + 1e-5 * abs(value)
        assert str(within) == row[name + "_pass"]
        checks.append(within)
    passed = ok and all(checks) and row["discrete_pass"] == "True"
    assert str(passed) == row["pass"]
    for fit, suffix in [(alt, "")] + ([(row, "_rerun")] if ok else []):
        assert float(fit["estimate" + suffix]) * float(ref["estimate"]) > 0
        assert (float(fit["p_two_sided" + suffix]) < .05) == (float(ref["p_two_sided"]) < .05)
    counts["ok"] += ok
    counts["slope"] += checks[0]
    counts[face] += 1
    counts[face + "_pass"] += passed
    counts[key[:2]] += passed
    if key[:2] == ("all", "broad") and key[3] == "self_compatibility":
        assert passed
        counts["primary_SC"] += 1
assert counts == Counter({"ok": 111, "slope": 110, "primary_SC": 4,
    "interior": 86, "interior_pass": 86, "upper": 26, "upper_pass": 7,
    ("all", "broad"): 26, ("all", "wcvp"): 22,
    ("direct", "broad"): 24, ("direct", "wcvp"): 21})
print("Table S2c verified. Strict replay remains incomplete (93/112).")
