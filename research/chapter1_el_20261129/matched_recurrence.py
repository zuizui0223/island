#!/usr/bin/env python3
"""Matched-carrier regional response audit, separate from frozen Chapter 1.
Only anonymous aggregate outputs; all 12 reproductive x floral contrasts retained.
"""
from __future__ import annotations

import argparse
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import sparse
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/chapter1_fd_integration_20261125/rights_review"))
from atomic_direct_sensitivity import PINS, assert_hash, read_zip, strict_mask, truthy
from island_v2.chapter1_all_data_probability import _classify_signature

REGIONS = ("northern_midlatitude", "northern_high_latitude", "tropical", "southern_extratropical")
REPRO = ("self_compatibility", "selfing_mating_system", "autonomous_selfing")
FLORAL = ("plain_colour", "generalized_form", "actinomorphic_symmetry", "shallow_open_tube")
DIST = "log_distance_to_continent_km"
COV = ("log_island_area_km2", "climate_pc1", "climate_pc2", "climate_pc3", "climate_pc4")
BLOCK = "spatial_block"
REGION = "analysis_regime"
SEED = 20261129
DRAWS = 199
SCOPES = ("strict", "axis", "high", "native", "strict_n30")


def states(audit, cfg):
    audit = audit.loc[truthy(audit.resolved_for_primary)]
    columns = {}
    for outcome in REPRO + FLORAL:
        spec = cfg["broad_outcomes"][outcome]
        x = audit.loc[audit.trait_name.eq(spec["trait_name"])]
        assert x.accepted_species.is_unique
        columns[outcome] = pd.Series(
            [_classify_signature(v, set(spec["positive_states"]), set(spec["negative_states"]))
             for v in x.canonical_signature],
            index=x.accepted_species, dtype=float,
        )
    return pd.DataFrame(columns)


def make_pair(f, geo, pair, outcomes):
    s = outcomes[list(pair)].dropna()
    species = s.index
    si = pd.Series(np.arange(len(s)), index=species)
    j = f[["island_id", "accepted_species"]].merge(
        si.rename("si"), left_on="accepted_species", right_index=True, validate="many_to_one"
    )
    ids = pd.Index(sorted(j.island_id.unique()))
    ii = pd.Series(np.arange(len(ids)), index=ids)
    mat = sparse.csr_matrix((np.ones(len(j)), (j.island_id.map(ii).to_numpy(),
                            j.si.to_numpy())), shape=(len(ids), len(s)))
    assert mat.nnz == len(j) and np.all(mat.data == 1)
    n = np.asarray(mat.sum(1)).ravel()
    d = pd.DataFrame({"island_id": ids, "idx": np.arange(len(ids)), "n": n})
    d["coverage"] = d.n / d.island_id.map(f.groupby("island_id").size())
    d["log_n"] = np.log(d.n)
    d = d.merge(geo[["island_id", REGION, BLOCK, DIST, *COV]], on="island_id", validate="one_to_one")
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=[DIST, *COV, REGION, BLOCK, "coverage"])
    d = d.loc[d[REGION].isin(REGIONS) & d[BLOCK].astype(str).str.strip().ne("")]
    gcode = pd.factorize(species.str.split().str[0], sort=True)[0]
    return d, mat, s.to_numpy(float), gcode


def design(d):
    x = d[[DIST, *COV, "log_n", "coverage"]].to_numpy(float)
    # Drop constant nuisance columns, not the exposure; report the dimension.
    sd = x.std(0)
    if sd[0] <= 1e-12:
        return None
    keep = sd > 1e-12
    x = x[:, keep] - x[:, keep].mean(0)
    x[:, 1:] /= sd[keep][1:]
    x = np.column_stack([np.ones(len(x)), x])
    if np.linalg.matrix_rank(x) != x.shape[1]:
        return None
    return x


def fit(x, y, blocks):
    n, k = x.shape
    _, bi = np.unique(blocks, return_inverse=True)
    g = int(bi.max()) + 1
    if n < 50 or g < 10 or g <= k or n <= k:
        return None
    y = np.column_stack([y, y[:, 0] - y[:, 1]])
    inv = np.linalg.inv(x.T @ x)
    b = inv @ x.T @ y
    influence = (x @ inv[:, 1])[:, None] * (y - x @ b)
    scores = np.zeros((g, 3))
    np.add.at(scores, bi, influence)
    variance = np.sum(scores**2, axis=0) * g / (g - 1) * (n - 1) / (n - k)
    se = np.sqrt(variance)
    if not np.isfinite(se).all() or np.any(se <= 1e-14):
        return None
    sq = scores**2
    eff = sq.sum(0)**2 / (sq**2).sum(0)
    crit = t.ppf(.975, g - 1)
    assert abs(b[1, 2] - (b[1, 0] - b[1, 1])) < 1e-10
    return {
        "beta": b[1].tolist(), "se": se.tolist(),
        "interval": np.column_stack([b[1] - crit * se, b[1] + crit * se]).tolist(),
        "positive_p": t.sf(b[1] / se, g - 1).tolist(),
        "negative_p": t.cdf(b[1] / se, g - 1).tolist(),
        "effective_clusters": eff.tolist(), "blocks": g, "design_columns": k,
    }


def separation(regional):
    # IUT: every reproductive slope is positive AND at least one floral
    # slope is negative with a positive paired reproductive-minus-floral
    # contrast in that same region. Bonferroni across the four candidate
    # counter-regions; then Holm across all 12 endpoint pairs.
    pr = max(v["positive_p"][0] for v in regional)
    pf = min(1., 4 * min(max(v["negative_p"][1], v["positive_p"][2]) for v in regional))
    b = np.array([v["beta"][:2] for v in regional])
    return {"p_all_reproductive_positive": pr, "p_any_opposite_flower_paired": pf,
            "p_separation": max(pr, pf), "positive_regions": (b > 0).sum(0).tolist(),
            "minimum_slope": b.min(0).tolist(), "mean_slope": b.mean(0).tolist(),
            "between_region_sd": b.std(0, ddof=0).tolist(),
            "sd_flower_minus_reproductive": float(b[:, 1].std() - b[:, 0].std())}


def sensitivity(reg, mat, states_, gcode):
    # Coherent genus weights across ALL regions, plus common spatial-block
    # multipliers. Fixed masks and design; ranges are not calibrated CIs.
    rng = np.random.default_rng(SEED)
    names = np.unique(np.concatenate([v[2] for v in reg]))
    block_map = {v: i for i, v in enumerate(names)}
    region_setup = [(x, mat[idx], np.array([block_map[v] for v in blocks]))
                    for x, idx, blocks in reg]
    vals = []
    for _ in range(DRAWS):
        gw = rng.exponential(1, int(gcode.max()) + 1)[gcode]
        bw = rng.exponential(1, len(names))
        slopes = []
        for x, m, bi in region_setup:
            denom = np.asarray(m @ gw).ravel()
            if np.any(denom <= 0):
                break
            y = np.asarray(m @ (states_ * gw[:, None])) / denom[:, None]
            root = np.sqrt(bw[bi])
            fit_x = x * root[:, None]
            if np.linalg.matrix_rank(fit_x) != x.shape[1]:
                break
            slopes.append(np.linalg.lstsq(fit_x, y * root[:, None], rcond=None)[0][1])
        if len(slopes) == len(REGIONS):
            b = np.array(slopes)
            vals.append([b[:, 0].min(), b[:, 1].min(),
                         b[:, 1].std() - b[:, 0].std(),
                         float((b[:, 0] > 0).all() and (b[:, 1] < 0).any())])
    v = np.asarray(vals)
    return {"valid_draws": len(v), "requested_draws": DRAWS,
            "range_metrics": ["minimum_reproductive", "minimum_floral", "sd_difference"],
            "ranges": np.quantile(v[:, :3], [.025, .975], axis=0).T.tolist()
            if len(v) >= .9 * DRAWS else None,
            "sign_separation_fraction": float(v[:, 3].mean()) if len(v) else None,
            "not_calibrated_ci": True}


def panel(f, geo, pair, outcomes, scope):
    d, mat, st, gcode = make_pair(f, geo, pair, outcomes)
    d = d.loc[d.n.ge(30 if scope == "strict_n30" else 10)].copy()
    sizes = {r: int(d[REGION].eq(r).sum()) for r in REGIONS}
    result = {"scope": scope, "reproduction": pair[0], "flower": pair[1],
              "pair_species": len(st), "before_common_support": sizes,
              "status": "insufficient_region_support", "p_separation": None, "regions": []}
    if min(sizes.values()) < 50:
        return result
    lo = max(float(d.loc[d[REGION].eq(r), DIST].quantile(.05)) for r in REGIONS)
    hi = min(float(d.loc[d[REGION].eq(r), DIST].quantile(.95)) for r in REGIONS)
    result["distance_window"] = [lo, hi]
    if lo >= hi:
        result["status"] = "no_common_distance_support"
        return result
    d = d.loc[d[DIST].between(lo, hi)]
    setups = []
    for r in REGIONS:
        q = d.loc[d[REGION].eq(r)].sort_values("idx")
        idx = q.idx.to_numpy(int)
        blocks = q[BLOCK].to_numpy(str)
        record = {"region": r, "n": len(q), "blocks": int(q[BLOCK].nunique()),
                  "distinct_species": int(np.count_nonzero(np.asarray(mat[idx].sum(0)).ravel())),
                  "status": "insufficient_support"}
        if len(q) >= 50 and len(set(blocks)) >= 10:
            x = design(q)
            if x is not None:
                y = np.asarray(mat[idx] @ st) / q.n.to_numpy()[:, None]
                est = fit(x, y, blocks)
                if est is not None:
                    record.update(est)
                    record["status"] = "fit"
                    record["median_coverage"] = float(q.coverage.median())
                    setups.append((x, idx, blocks))
                else:
                    record["status"] = "rank_df_or_degenerate_variance"
            else:
                record["status"] = "rank_or_constant_distance"
        result["regions"].append(record)
    if len(setups) != 4:
        return result
    result["status"] = "fit"
    result.update(separation(result["regions"]))
    if scope == "strict":
        result["coherent_weight_sensitivity"] = sensitivity(setups, mat, st, gcode)
    return result


def holm(rows):
    p = [r["p_separation"] if r["p_separation"] is not None else 1. for r in rows]
    prev = 0.
    for j, i in enumerate(np.argsort(p)):
        prev = max(prev, min(1., p[i] * (len(rows) - j)))
        rows[i]["holm_p"] = prev if rows[i]["p_separation"] is not None else None


def self_test():
    rng = np.random.default_rng(17)
    n = 240
    x = np.column_stack([np.ones(n), rng.normal(size=n), rng.normal(size=n)])
    y = np.column_stack([.3 + .10*x[:, 1] + rng.normal(0, .02, n),
                         .5 - .08*x[:, 1] + rng.normal(0, .02, n)])
    v = fit(x, y, np.repeat(np.arange(30), 8))
    assert v is not None and v["beta"][0] > 0 and v["beta"][1] < 0
    assert abs(v["beta"][2] - v["beta"][0] + v["beta"][1]) < 1e-12
    assert separation([v]*4)["p_separation"] < .001
    rows = [{"p_separation": .01}, {"p_separation": None}, {"p_separation": .03}]
    holm(rows)
    assert rows[0]["holm_p"] == .03 and rows[1]["holm_p"] is None and rows[2]["holm_p"] == .06
    # Known same-species incidence and common-carrier mask.
    f = pd.DataFrame({"island_id": ["i1", "i1", "i2"], "accepted_species": ["Aa a", "Bb b", "Aa a"]})
    geo = pd.DataFrame({"island_id": ["i1", "i2"], REGION: REGIONS[:2],
                        BLOCK: ["b1", "b2"], DIST: [1., 2.], **{k: [1., 2.] for k in COV}})
    s = pd.DataFrame({"r": [1., 0.], "f": [0., np.nan]}, index=["Aa a", "Bb b"])
    d, m, v, _ = make_pair(f, geo, ("r", "f"), s)
    assert m.shape == (2, 1) and np.allclose(m @ v, [[1., 0.], [1., 0.]])
    assert np.allclose(d.coverage, [.5, 1.])
    print("MATCHED_RECURRENCE_SELF_TEST_PASS", flush=True)


def run(a):
    for p, k in [(a.analysis, "analysis"), (a.ledger, "ledger")]:
        assert_hash(p.read_bytes(), k)
    with zipfile.ZipFile(a.analysis) as z, zipfile.ZipFile(a.ledger) as l:
        f = read_zip(z, "fixed/canonical/input/chapter1_status_flora.csv.gz", "flora",
                     dtype=str, usecols=["island_id", "accepted_species", "origin_status"])
        audit = read_zip(z, "snapshot/chapter1_trait_state_audit_direct.csv.gz", "audit",
                         dtype=str, keep_default_na=False)
        atomic = read_zip(l, "direct_species_trait_ledger.csv.gz", "atomic",
                          dtype=str, keep_default_na=False)
    strict, _ = strict_mask(audit, atomic)
    high, _ = strict_mask(audit, atomic.loc[atomic.quality.eq("high")])
    assert len(audit) == 133421 and len(strict) == 130546
    assert len(f) == 1039757 and f.island_id.nunique() == 4505
    assert not f.duplicated(["island_id", "accepted_species"]).any()
    p = ROOT / "results/geography_20260924/corrected_geography_covariates.csv"
    assert_hash(p.read_bytes(), "geography")
    geo = pd.read_csv(p, dtype={"island_id": str, BLOCK: str})
    assert len(geo) == 8264 and geo.island_id.is_unique
    for k in (DIST, *COV):
        geo[k] = pd.to_numeric(geo[k], errors="coerce")
    p = ROOT / "config/chapter1_h1_final_traitwise_t_20261004.yml"
    raw = p.read_bytes().replace(b"\r\n", b"\n")
    assert_hash(raw.replace(b"\n", b"\r\n"), "h1_config_historical_crlf")
    cfg = yaml.safe_load(raw)
    assert list(cfg["contexts"]) == list(REGIONS)
    scopes = {"strict": (f, strict), "axis": (f, audit), "high": (f, high),
              "native": (f.loc[f.origin_status.eq("native")], strict), "strict_n30": (f, strict)}
    panels = []
    for scope in SCOPES:
        flora, evidence = scopes[scope]
        o = states(evidence, cfg)
        rows = [panel(flora, geo, (r, m), o, scope) for r in REPRO for m in FLORAL]
        holm(rows)
        panels.extend(rows)
        for row in rows:
            print("MATCHED_RECURRENCE_PANEL " + json.dumps(row, allow_nan=False), flush=True)
    assert len(panels) == 60
    result = {"owner": "island", "source_pins": PINS,
              "panels": panels, "frozen_selector_changed": False,
              "primary": "strict, all observed, n>=10; Holm over 12 fixed sign-separation tests",
              "warning": "Post-hoc same-carrier equal-island OLS, common 5-95% distance overlap; sign separation is a specific test, not proof of general reproductive convergence. Four fixed regions, not a random population of regions. High, literal-native, axis and n30 are separate sensitivity cohorts; unsupported slots retained. Coherent weights are sensitivity ranges, not calibrated intervals. No historical mechanism or independent replication."}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("MATCHED_RECURRENCE_COMPLETE " + json.dumps({
        scope: {"fit": sum(v["status"] == "fit" for v in panels if v["scope"] == scope),
                "holm_supported": sum(v["holm_p"] is not None and v["holm_p"] < .05
                                      for v in panels if v["scope"] == scope)}
        for scope in SCOPES}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("analysis", "ledger", "out"):
        p.add_argument("--" + name, type=Path)
    p.add_argument("--self-test", action="store_true")
    args = p.parse_args()
    if args.self_test:
        self_test()
    else:
        run(args)
