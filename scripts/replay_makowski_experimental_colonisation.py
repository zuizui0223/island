"""Descriptive, source-pinned replay of Makowski et al. (2024).

One study/species, two source populations per autonomy class; not an island
experiment, independent replication, or a new confirmatory fit. Equal-weight
experimental populations rather than treating flowers as independent replicates.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean

from last_pollination_function_source_preflight import read_bytes

BASE = "https://zenodo.org/records/10814705/files/"
FILES = {
    "seed": ("PLdataindividual.csv", "b84fa5c83513dbe75c0bf7840d1c74aa"),
    "visit": ("pollinator.csv", "81e0deaa78a6a97e1211484cb9d0d3b3"),
}
ALIASES = {
    "pop": {"experimentalpopulation"},
    "source": {"sourcepopulation"},
    "site": {"site"},
    "autonomy": {"autonomy"},
    "size": {"size"},
    "treatment": {"treatment"},
    "seed": {"seednumber", "seedset", "seeds"},
    "visits": {"visitsperflower"},
    "totalvisits": {"totalpollvisits"},
}
MISSING = {"", "na", "nan", "null", "n/a"}


def normalize(v):
    return re.sub(r"[^a-z0-9]", "", str(v).casefold())


def get_file(label):
    filename, md5 = FILES[label]
    data = read_bytes(BASE + filename + "?download=1", 100_000)
    if hashlib.md5(data, usedforsecurity=False).hexdigest() != md5:
        raise ValueError("source bytes differ from published MD5: " + filename)
    table = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    if not table.fieldnames:
        raise ValueError("missing header")
    rows = list(table)
    return rows, {"filename": filename, "md5": md5,
                  "sha256": hashlib.sha256(data).hexdigest(), "n_rows": len(rows),
                  "header": table.fieldnames}


def columns(headers, names):
    result = {}
    for n in names:
        matches = [h for h in headers if normalize(h) in ALIASES[n]]
        if len(matches) != 1:
            raise ValueError("unresolved field " + n + ": " + repr(matches))
        result[n] = matches[0]
    return result


def number(s):
    if str(s).strip().casefold() in MISSING:
        return None
    v = float(s)
    if not math.isfinite(v) or v < 0:
        raise ValueError("invalid nonnegative response")
    return v


def category(s, allowed):
    x = str(s).strip().casefold()
    if x not in allowed:
        raise ValueError("unadjudicated category")
    return x


def unique_value(values):
    if len(set(values)) != 1:
        raise ValueError("inconsistent experimental-population metadata")
    return values[0]


def summarize(rows):
    return {"n_populations": len(rows), "n_sites": len({x["site"] for x in rows}),
            "n_source_populations": len({x["source"] for x in rows}),
            "control_mean_seeds": mean(x["control"] for x in rows) if rows else None,
            "supplemented_mean_seeds": mean(x["supplemented"] for x in rows) if rows else None,
            "supplement_minus_control": mean(x["delta"] for x in rows) if rows else None,
            "n_visit_matched": sum(x["visits"] is not None for x in rows),
            "visits_per_flower_mean": (mean(x["visits"] for x in rows if x["visits"] is not None)
                                       if any(x["visits"] is not None for x in rows) else None)}


def run():
    seed, srec = get_file("seed")
    visit, vrec = get_file("visit")
    out = {"source_doi": "10.5281/zenodo.10814705", "article_doi": "10.1002/ajb2.16351",
           "license": "CC BY 4.0", "source_files": [srec, vrec],
           "independent_replication": False, "island_experiment": False,
           "inferential_model_fit": False, "scientific_selector_changed": False}
    try:
        sc = columns(srec["header"], ("pop", "source", "site", "autonomy", "size", "treatment", "seed"))
        vc = columns(vrec["header"], ("pop", "source", "site", "autonomy", "size", "visits", "totalvisits"))
        out["resolved_fields"] = {"seed": sc, "visit": vc}
        out["raw_category_inventory"] = {
            k: sorted({str(x[sc[k]]) for x in seed}) for k in ("autonomy", "size", "treatment")}
        populations = defaultdict(list)
        for row in seed:
            if not str(row[sc["pop"]]).strip():
                raise ValueError("missing experimental population identity")
            p = str(row[sc["pop"]]).strip()
            t = {"c": "control", "s": "supplemented"}[category(row[sc["treatment"]], {"c", "s"})]
            a = category(row[sc["autonomy"]], {"high", "low"})
            z = category(row[sc["size"]], {"single", "small"})
            populations[p].append((str(row[sc["site"]]).strip(), str(row[sc["source"]]).strip(),
                                   a, z, t, number(row[sc["seed"]])))
        vmap = {}
        for row in visit:
            p = str(row[vc["pop"]]).strip()
            if p in vmap:
                raise ValueError("duplicate visit population; verify exact identity or additional source roster")
            vmap[p] = (str(row[vc["site"]]).strip(), str(row[vc["source"]]).strip(),
                       category(row[vc["autonomy"]], {"high", "low"}),
                       category(row[vc["size"]], {"single", "small"}),
                       number(row[vc["visits"]]), number(row[vc["totalvisits"]]))
        if len(populations) != 53:
            raise ValueError(f"expected 53 experimental populations from original article; got {len(populations)}")
        groups = defaultdict(list)
        incomplete = 0
        unpaired_arm_groups = 0
        nonmissing_arm_groups = 0
        missing_measurements = 0
        for p, values in populations.items():
            site, source, a, z = (unique_value([v[j] for v in values]) for j in range(4))
            arm = {}
            for t in ("control", "supplemented"):
                vals = [v[5] for v in values if v[4] == t and v[5] is not None]
                missing_measurements += sum(v[4] == t and v[5] is None for v in values)
                if vals:
                    arm[t] = mean(vals)
            nonmissing_arm_groups += len(arm)
            if len(arm) != 2:
                incomplete += 1
                unpaired_arm_groups += len(arm)
                continue
            v = vmap.get(p)
            if v is not None and v[:4] != (site, source, a, z):
                raise ValueError("seed and visitor source identities conflict")
            groups[a, z].append({"site": site, "source": source, "control": arm["control"],
                                 "supplemented": arm["supplemented"],
                                 "delta": arm["supplemented"] - arm["control"],
                                 "visits": v[4] if v else None,
                                 "total_visits": v[5] if v else None})
        out["support"] = {"experimental_populations": len(populations),
                          "paired_complete_populations": sum(map(len, groups.values())),
                          "incomplete_populations": incomplete, "nonmissing_arm_groups": nonmissing_arm_groups,
                          "unpaired_arm_groups": unpaired_arm_groups, "missing_seed_rows": missing_measurements,
                          "visitor_populations": len(vmap)}
        keys = [(a,z) for a in ("low","high") for z in ("single","small")]
        if any(not groups[k] for k in keys):
            raise ValueError("missing factorial cell")
        tab = {f"{a}_{z}": summarize(groups[a,z]) for a,z in keys}
        # Purely descriptive contrasts of population means. No independent
        # replication and no inferred autonomy mechanism from 2 source populations/class.
        diff = {}
        for metric in ("control_mean_seeds", "supplemented_mean_seeds",
                       "supplement_minus_control", "visits_per_flower_mean"):
            dd = {}
            for a in ("low","high"):
                x, y = tab[a+"_single"][metric], tab[a+"_small"][metric]
                dd[a+"_single_minus_small"] = x-y if x is not None and y is not None else None
            x, y = dd["low_single_minus_small"], dd["high_single_minus_small"]
            dd["low_minus_high_difference_of_differences"] = x-y if x is not None and y is not None else None
            diff[metric] = dd
        source_rows = []
        for a in ("low","high"):
            ss = sorted({r["source"] for z in ("single","small") for r in groups[a,z]})
            for i, src in enumerate(ss):
                t = {z: summarize([r for r in groups[a,z] if r["source"] == src])
                     for z in ("single","small")}
                source_rows.append({"autonomy": a, "anonymous_source_index": i+1, "size_cells": t})
        # Exact readback of previous complete-arm receipt, before adding any subset.
        expected = {
            "low_single": (15, 10.533333333333333, 44.266666666666666, 11),
            "low_small": (12, 22.590079365079365, 47.83888888888889, 10),
            "high_single": (15, 34.46666666666667, 70.86666666666666, 12),
            "high_small": (10, 36.11, 66.89428571428572, 10),
        }
        for name, (n, c, x, nv) in expected.items():
            t = tab[name]
            if (t["n_populations"] != n or t["n_visit_matched"] != nv or
                    not math.isclose(t["control_mean_seeds"], c, abs_tol=1e-12, rel_tol=0) or
                    not math.isclose(t["supplemented_mean_seeds"], x, abs_tol=1e-12, rel_tol=0)):
                raise ValueError("previous complete-arm aggregate did not replay")
        # Same experimental populations for seed and visitation endpoints.
        # No conditioning on a measured visitation level, no new inferential model.
        matched = {k: [x for x in groups[k] if x["visits"] is not None and
                       x["total_visits"] is not None] for k in keys}
        if any(not matched[k] for k in keys):
            raise ValueError("empty common seed-visit cell")
        def joint_summary(rows):
            m = summarize(rows)
            m["total_visits_mean"] = mean(x["total_visits"] for x in rows) if rows else None
            return m
        joint = {f"{a}_{z}": joint_summary(matched[a,z]) for a,z in keys}
        source_equal = {}
        source_level = []
        metrics = ("control_mean_seeds", "supplemented_mean_seeds",
                   "supplement_minus_control", "visits_per_flower_mean", "total_visits_mean")
        for a in ("low", "high"):
            ss = sorted({x["source"] for z in ("single","small") for x in matched[a,z]})
            if len(ss) != 2:
                raise ValueError("expected both source populations per autonomy class")
            by_src = []
            for i, src in enumerate(ss):
                cells = {z: joint_summary([x for x in matched[a,z] if x["source"] == src])
                         for z in ("single","small")}
                if any(cells[z]["n_populations"] == 0 for z in cells):
                    raise ValueError("source population missing from one size class")
                by_src.append(cells)
                source_level.append({"autonomy": a, "anonymous_source_index": i+1, "size_cells": cells})
            for z in ("single","small"):
                source_equal[a+"_"+z] = {m: mean(c[z][m] for c in by_src) for m in metrics}
        def descriptive_size_differences(t):
            return {m: {a+"_single_minus_small": t[a+"_single"][m]-t[a+"_small"][m]
                        for a in ("low","high")} for m in metrics}
        out.update(status="descriptive_reanalysis", group_means=tab,
                   descriptive_contrasts=diff, by_source_population=source_rows,
                   previous_complete_arm_aggregate_replayed=True,
                   common_seed_visit_n=sum(len(v) for v in matched.values()),
                   common_seed_visit_group_means=joint,
                   common_seed_visit_size_differences=descriptive_size_differences(joint),
                   common_seed_visit_source_equal_means=source_equal,
                   common_seed_visit_source_equal_size_differences=descriptive_size_differences(source_equal),
                   common_seed_visit_by_source=source_level)
    except ValueError as e:
        out.update(status="schema_or_support_gate_failed", reason=str(e))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    try:
        data = run()
    except Exception as exc:
        data = {"status": "source_intake_failed", "error_type": type(exc).__name__,
                "error": str(exc), "fit_performed": False}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    print(json.dumps(data, sort_keys=True))


if __name__ == "__main__":
    main()
