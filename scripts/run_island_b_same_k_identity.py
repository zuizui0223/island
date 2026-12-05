"""Article B: prospective same-island, same-5-distinct-genus comparison.
Only in the original source-controlled runner. No local or donor identities
are returned. Historical endpoints replayed separately by the workflow.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

from fd.discrete_functional_volume import TRAITS
from fd.genus_richness_rare_volume import _by_genus, _one_score, OUTCOMES
from fd.rare_profile_decomposition import RarityReference, _seedstr
from island_v2.fd_globi_macro_928_locality_v09 import strict_direct_928_flora
from run_fd_genus_richness_rare_volume import _complete_direct

SEED = 20261202
REGIONS = ("northern_midlatitude", "tropical")
DRAWS = 40
BOOT = 1999
PRIMARY = "k_residual_rare_minus_common"
MIN_SUPPORT = (30, 10, 10)


def draw_groups(left, right, n, rng, matched):
    """Uniform distinct genus sampling; one independently chosen name per genus."""
    if matched:
        shared = sorted(set(left) & set(right))
        if len(shared) < n:
            raise ValueError("insufficient common genera")
        a = b = sorted(rng.choice(shared, size=n, replace=False).tolist())
    else:
        a = sorted(rng.choice(sorted(left), size=n, replace=False).tolist())
        b = sorted(rng.choice(sorted(right), size=n, replace=False).tolist())
    x = [str(rng.choice(left[g])) for g in a]
    y = [str(rng.choice(right[g])) for g in b]
    if len(set(x)) != n or len(set(y)) != n or set(x) & set(y):
        raise AssertionError("invalid independent taxon samples")
    if len(set(a)) != n or len(set(b)) != n or (matched and a != b):
        raise AssertionError("invalid genus sampling")
    return x, y


def estimate(left, right, n, label, score, matched):
    # Each replicate is independently seeded, with the same pre-fixed seed
    # for both arms. Random choice streams differ because frames differ.
    vals = []
    for j in range(DRAWS):
        rng = np.random.default_rng(_seedstr(SEED, *label, n, j))
        a, b = draw_groups(left, right, n, rng, matched)
        vals.append(np.asarray(score(a), float) - np.asarray(score(b), float))
    return dict(zip(OUTCOMES, np.mean(vals, axis=0).tolist()))


def grouped_stats(frame, metric, group, seed):
    values = frame.groupby(group, sort=True)[metric].mean().to_numpy(float)
    if len(values) < MIN_SUPPORT[1] or not np.isfinite(values).all():
        raise ValueError("insufficient independent grouping support")
    obs = float(values.mean())
    rng = np.random.default_rng(seed)
    means = values[rng.integers(0, len(values), (BOOT, len(values)))].mean(axis=1)
    lo, hi = np.quantile(means, [.025, .975])
    # One-sided null-centred cluster bootstrap, approximate not exact.
    p = (1 + np.sum(means - obs >= obs)) / (BOOT + 1)
    leave = (values.sum() - values) / (len(values) - 1)
    return dict(estimate=obs, interval=[float(lo), float(hi)],
                p_directional=float(p), leave_range=[float(leave.min()), float(leave.max())])


def counts(q):
    return dict(islands=int(len(q)), blocks=int(q.block.nunique()),
                sources=int(q.source.nunique()))


def sufficient(c):
    return all(c[k] >= m for k, m in zip(("islands", "blocks", "sources"), MIN_SUPPORT))


def report(q, region, scope, n):
    c = counts(q)
    out = dict(region=region, scope=scope, distinct_genera_per_side=n,
               parent_support=c, common_support=counts(q.loc[q.matched]),
               estimable=False)
    eligible = q.loc[q.matched].copy()
    if len(q):
        out["median_shared_fraction"] = float(q.shared_fraction.median())
        out["median_donor_genera"] = float(q.donor_genera.median())
    if sufficient(c):
        out["parent_unrestricted"] = {
            g: grouped_stats(q, "U_" + PRIMARY, g, _seedstr(SEED, region, scope, n, "parent", g))
            for g in ("block", "source")}
    if not sufficient(out["common_support"]):
        return out
    out["estimable"] = True
    metrics = {}
    for metric in OUTCOMES:
        eligible["delta"] = eligible["M_" + metric] - eligible["U_" + metric]
        metrics[metric] = {}
        for arm, col in (("unrestricted", "U_" + metric),
                         ("matched", "M_" + metric), ("paired_change", "delta")):
            metrics[metric][arm] = {
                g: grouped_stats(eligible, col, g, _seedstr(SEED, region, scope, n, metric, arm, g))
                for g in ("block", "source")}
    out["metrics"] = metrics
    d = metrics[PRIMARY]["paired_change"]
    out["p_conservative"] = max(d[g]["p_directional"] for g in ("block", "source"))
    out["both_intervals_positive"] = all(d[g]["interval"][0] > 0 for g in ("block", "source"))
    return out


def holm_two(panels):
    # Missing slots remain nonestimable. Include p=1 only in the multiplicity calculation.
    ordered = sorted(panels, key=lambda p: p.get("p_conservative", 1.0))
    last = 0.
    for j, p in enumerate(ordered):
        last = max(last, min(1., (2-j)*p.get("p_conservative", 1.0)))
        p["holm_primary"] = last if p["estimable"] else None
        p["supported"] = bool(p["estimable"] and last < .05 and p["both_intervals_positive"])


def self_test():
    a = {f"G{i}": (f"G{i} left",) for i in range(5)}
    b = {f"G{i}": (f"G{i} right",) for i in range(5)}
    b["X"] = ("X right",)
    score = lambda names: np.repeat(sum(x.startswith("X ") for x in names), len(OUTCOMES))
    m = estimate(a, b, 5, ("synthetic",), score, True)
    u = estimate(a, b, 5, ("synthetic",), score, False)
    assert all(v == 0 for v in m.values())
    assert all(v < 0 for v in u.values())
    assert u == estimate(a, b, 5, ("synthetic",), score, False)
    # Group equality rather than island equality.
    q = pd.DataFrame({"block": ["a"]*11 + [str(i) for i in range(10)],
                      "v": [1.]*11 + [0.]*10})
    assert abs(grouped_stats(q, "v", "block", SEED)["estimate"] - 1/11) < 1e-12
    p = [{"estimable": True, "p_conservative": .02, "both_intervals_positive": True},
         {"estimable": False}]
    holm_two(p)
    assert p[0]["holm_primary"] == .04 and p[0]["supported"] and p[1]["holm_primary"] is None
    print("Synthetic sampling, grouping and multiplicity checks passed")


def compare_archive(old, new, path="root"):
    """Exact structural comparison, narrow floating-point tolerance only."""
    if isinstance(old, dict):
        if not isinstance(new, dict) or set(old) != set(new):
            raise ValueError("historical replay structure mismatch")
        for k in old:
            compare_archive(old[k], new[k], path)
    elif isinstance(old, list):
        if not isinstance(new, list) or len(old) != len(new):
            raise ValueError("historical replay list mismatch")
        for a, b in zip(old, new):
            compare_archive(a, b, path)
    elif isinstance(old, float):
        if not isinstance(new, (int, float)) or not np.isclose(old, new, rtol=0, atol=1e-10):
            raise ValueError("historical replay numerical mismatch")
    elif old != new:
        raise ValueError("historical replay mismatch")


def run(root, out):
    ledger = pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                         usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora = pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
                        usecols=["island_id","accepted_species","origin_status"])
    original, gate = strict_direct_928_flora(ledger, flora)
    if gate["n_original_eligible_islands"] != 928:
        raise ValueError("original population drift")
    triple = _complete_direct(ledger)
    geo = pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
                      usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates()
    src = pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
                      usecols=["island_id","source_mode","source_rank","entity_ID"])
    mainland = pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",
                           usecols=["entity_ID","work_species"])
    ref = RarityReference.from_original(triple, null_draws=399, seed=20261113)
    if ref.n_bins != {"rare":29,"middle":46,"common":25}:
        raise ValueError("reference profile bins drift")
    original = original.loc[original.accepted_species.isin(triple.index)]
    eligible = set(original.groupby("island_id").accepted_species.nunique().loc[lambda s:s>=30].index)
    if len(eligible) != 928 or geo.island_id.duplicated().any() or not eligible.issubset(set(geo.island_id)):
        raise ValueError("original island/geography drift")
    if original.duplicated(["island_id","accepted_species"]).any():
        raise ValueError("duplicate island/name")
    location = geo.set_index("island_id")
    assignment = src.loc[src.island_id.isin(eligible) & src.source_mode.eq("geo_k5") &
                         src.source_rank.between(1,5)]
    if assignment.duplicated(["island_id","source_rank"]).any():
        raise ValueError("duplicate donor assignment")
    donors = assignment.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    if any(len(donors.get(i,()))!=5 or len(set(donors[i]))!=5 for i in eligible):
        raise ValueError("donor assignment drift")
    gift = mainland.loc[mainland.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    bitmap = {str(name):(tuple(row),ref.volume.masks[tuple(row)][1])
              for name,row in zip(triple.index,triple[list(TRAITS)].to_numpy(dtype=str))}
    score = lambda names: _one_score(ref,triple,names,source_profile_bitmap=bitmap)
    # Cohort mask is fixed from taxonomic opportunity alone, before scoring.
    frames = []
    for i, group in original.loc[original.island_id.isin(eligible)].groupby("island_id"):
        region = str(location.at[i,"analysis_regime"])
        if region not in REGIONS:
            continue
        local_all = set(group.accepted_species)
        donor = set().union(*(gift.get(j,set()) for j in donors[i])) - local_all
        if len(donor)<30:
            continue
        right = _by_genus(donor)
        for scope, names in (("all_recorded",local_all),("source_native",set(group.loc[group.origin_status.eq("native"),"accepted_species"]))):
            if len(names)<30:
                continue
            left = _by_genus(names)
            shared = set(left)&set(right)
            for n in (5,8):
                if min(len(left),len(right))<n:
                    continue
                frames.append(dict(region=region,scope=scope,n=n,block=str(location.at[i,"spatial_block"]),
                                   source=donors[i][0],shared_fraction=len(shared)/len(left),
                                   donor_genera=len(right),matched=len(shared)>=n,
                                   left=left,right=right,label=(i,scope)))
    rows = []
    for f in frames:
        left,right,label = f.pop("left"),f.pop("right"),f.pop("label")
        u = estimate(left,right,f["n"],label,score,False)
        m = estimate(left,right,f["n"],label,score,True) if f["matched"] else {}
        rows.append({**f,**{"U_"+k:v for k,v in u.items()},**{"M_"+k:v for k,v in m.items()}})
    cols = ["region","scope","n","block","source","shared_fraction","donor_genera","matched"]
    table = pd.DataFrame(rows) if rows else pd.DataFrame(columns=cols)
    panels = [report(table.loc[(table.region==region)&(table.scope==scope)&(table.n==n)],region,scope,n)
              for scope in ("all_recorded","source_native") for n in (5,8) for region in REGIONS]
    holm_two([p for p in panels if p["scope"]=="all_recorded" and p["distinct_genera_per_side"]==5])
    result = dict(status="conditional_composition_comparison",historical_replay_required=True,
                  original_island_eligible=928,original_reference_species=2234,reference_bins=ref.n_bins,
                  random_seed=SEED,reference_seed=20261113,rarefactions=DRAWS,bootstrap_draws=BOOT,
                  reference_null_draws=399,primary_endpoint=PRIMARY,
                  minimum_support=list(MIN_SUPPORT),panels=panels,
                  source_native_and_eight_genus_are_sensitivities=True,
                  wcvp_and_alternate_donors_not_run=True,
                  historical_loss_causation_inferred=False)
    # Only fixed region/scope labels and anonymous summary statistics exported.
    raw = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
    if any('"'+k+'"' in raw for k in ("island_id","accepted_species","work_species","entity_ID","genus","family","source_signature","spatial_block","longitude","latitude")):
        raise ValueError("protected keys in export")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(raw+"\n")
    print("Completed protected paired comparison; only aggregate output written")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--old-richness",type=Path)
    p.add_argument("--replay-richness",type=Path)
    p.add_argument("--old-shapley",type=Path)
    p.add_argument("--replay-shapley",type=Path)
    args=p.parse_args()
    try:
        if args.self_test:
            self_test()
        else:
            for old,new in ((args.old_richness,args.replay_richness),(args.old_shapley,args.replay_shapley)):
                if old is None or new is None:
                    raise ValueError("replay gate requires both original archives")
                compare_archive(json.loads(old.read_text()),json.loads(new.read_text()))
            print("Both archived historical estimands replayed within 1e-10")
            run(args.root,args.output)
    except Exception as exc:
        # Avoid reporting any exception that could include source identities.
        raise SystemExit("Protected computation stopped: "+type(exc).__name__) from None
