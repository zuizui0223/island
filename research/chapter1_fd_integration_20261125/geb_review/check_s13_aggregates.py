#!/usr/bin/env python3
"""Verify pinned anonymous S13 aggregate tables; no biological refit."""
import csv
import hashlib
import json
import math
import shutil
from pathlib import Path

R = Path(__file__).resolve().parent
PINS = {
    "Table_S13c_matched_recurrence_all_panels.csv": ("79962fc25073f4c9c7d66e8ef4bd79f563733bde", 60),
    "Table_S13d_joint_prediction_all_panels.csv": ("38fff899631afcba43862049b669a43b9a815665", 120),
    "Table_S13e_external_prediction_all_panels.csv": ("ff03bacb1f6b756bfe7222cb15c365489283c248", 30),
}
SCOPES = ("strict", "axis", "high", "native", "strict_n30")
METRICS = ("profile_squared_error", "log_loss", "association_squared_error")


def near(a, b):
    assert math.isclose(a, b, abs_tol=1e-10, rel_tol=0), (a, b)


def load(name):
    path = R / name
    raw = path.read_bytes()
    pin, count = PINS[name]
    assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == pin
    with path.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == count
    assert all(None not in r for r in rows)
    return rows


def check(out):
    a, b, c = [load(n) for n in PINS]
    assert len({(r["scope"], r["reproduction"], r["flower"]) for r in a}) == 60
    assert len({(r["scope"], r["pair"], r["region"]) for r in b}) == 120
    assert len({(r["scope"], r["pair"], r["region"]) for r in c}) == 30
    for scope, expected in zip(SCOPES, (3, 3, 0, 0, 0)):
        rows = [r for r in a if r["scope"] == scope]
        assert len(rows) == 12
        fit = [r for r in rows if r["status"] == "fit"]
        assert len(fit) == expected
        assert all(float(r["holm_p"]) == 1 for r in fit)
        for r in fit:
            for v in json.loads(r["regions"]):
                near(v["beta"][2], v["beta"][0] - v["beta"][1])
    counts = {}
    for scope in SCOPES:
        rows = [r for r in b if r["scope"] == scope]
        assert len(rows) == 24
        fit = [r for r in rows if r["status"] == "fit"]
        p = []
        for r in fit:
            original = json.loads(r["gains"])
            pooled = json.loads(r["common_or_comparison"])
            strat = json.loads(r["stratified_or"])
            for i, k in enumerate(METRICS):
                near(pooled["metrics"][k]["block_equal_mean"][2],
                     original["block_equal_mean"][i])
            for comp in (pooled, strat["matched_independence"], strat["pooled_OR"]):
                for metric in comp["metrics"].values():
                    for weight in ("block_equal_mean", "island_equal_mean"):
                        x = metric[weight]
                        near(x[0] + x[1], x[2])
                for key in ("species_equal_proper_score_gains", "genus_equal_proper_score_gains"):
                    for x in comp[key]:
                        near(x[0] + x[1], x[2])
                for slope in comp["slope_audit"].values():
                    x = slope["error_gain"]
                    near(x[0] + x[1], x[2])
            p.append(strat["matched_independence"])
        counts[scope] = [len(fit)] + [
            sum(all(v["metrics"][k]["block_equal_mean"][i] > 0 for k in METRICS[:2]) for v in p)
            for i in range(3)
        ] + [
            sum(all(v["metrics"][k]["fixed_fold_range_025_975"][i][0] > 0 for k in METRICS[:2]) for v in p)
            for i in range(3)
        ]
    assert counts == {
        "strict": [19,10,16,13,8,13,10],
        "axis": [19,10,16,11,8,12,9],
        "high": [18,7,11,10,7,7,8],
        "native": [10,6,6,6,4,3,3],
        "strict_n30": [17,10,14,11,9,11,9],
    }
    strict = [r for r in b if r["scope"] == "strict" and r["status"] == "fit"]
    assert sum(all(x>0 for x in json.loads(r["gains"])["block_equal_mean"][:2]) for r in strict) == 13
    assert sum(json.loads(r["slope_audit"])["association"]["absolute_slope_error_gain"]>0 for r in strict) == 9
    focus = [r for r in c if r["scope"] == "primary" and r["status"] == "fit"]
    assert len(focus) == 1 and focus[0]["region"] == "north"
    assert int(focus[0]["eligible_targets"]) == 71
    x = json.loads(focus[0]["block_equal_gain"])
    near(x[0], .006632868395545347)
    near(x[1], .0191036473719443)
    assert len([r for r in c if r["status"] == "fit"]) == 5
    out.mkdir(parents=True, exist_ok=True)
    for name in PINS:
        shutil.copy2(R/name, out/name)
    print("S13_AGGREGATE_CHECK_PASS " + json.dumps({"rows": [60,120,30], "scope_counts": counts, "raw_refit": False}), flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True, type=Path)
    check(p.parse_args().out)
