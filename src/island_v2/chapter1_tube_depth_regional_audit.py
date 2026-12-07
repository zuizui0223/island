"""Post-hoc flower-tube audit. Frozen H1 remains unchanged. Aggregate output only."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import t

from island_v2.chapter1_all_data_probability import (
    _classify_signature, _prepare, _truthy, build_broad_counts,
)
from island_v2.chapter1_h1_traitwise import cluster_inference, fit_trait, holm_fixed
from island_v2.chapter1_wcvp_native_compatibility import (
    build_regional_native_compatible_flora,
)

REGIONS = ("northern_high_latitude", "southern_extratropical")
TUBE = "shallow_open_tube"
GROUPS = {
    "shallow_open": {"absent_or_open", "shallow"},
    "intermediate": {"intermediate"},
    "deep": {"deep"},
}
D = "log_distance_to_continent_km"
C = "analysis_regime"
B = "spatial_block"
ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "results/h1_final_traitwise_t_20261004"
CONFIG = ROOT / "config/chapter1_h1_final_traitwise_t_20261004.yml"
TAXONOMY = ROOT / "data/v2/staging/gbif/collected/island_taxa.csv"


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def checked(path, name, manifest):
    if not Path(path).is_file():
        raise FileNotFoundError(f"Missing frozen input: {name}")
    digest = sha256(path)
    if digest != manifest["inputs"][name]["sha256"]:
        raise ValueError(f"Frozen input checksum mismatch: {name}")
    return digest


def correction_audit(table):
    rows = []
    for (evidence, flora), part in table.groupby(["evidence_scope", "flora_scope"]):
        if len(part) != 28 or part.duplicated(["context", "outcome"]).any():
            raise ValueError("Expected 28 unique H1 slots per surface")
        part = part.copy()
        part["holm_28_sensitivity"] = holm_fixed(part.p_two_sided)
        tube = part.loc[part.outcome.eq(TUBE)].copy()
        if len(tube) != 4:
            raise ValueError("Expected four tube slots")
        tube["holm_4_tube_sensitivity"] = holm_fixed(tube.p_two_sided)
        rows.append(tube)
    return pd.concat(rows, ignore_index=True)


def states_for_tube(audit, three=False):
    d = audit.loc[
        _truthy(audit.resolved_for_primary) & audit.trait_name.eq("tube_depth_class"),
        ["accepted_species", "canonical_signature"],
    ].drop_duplicates("accepted_species").copy()
    d["accepted_species"] = d.accepted_species.astype(str)
    if three:
        def classify(v):
            tokens = {x.strip() for x in str(v).split("|") if x.strip()}
            hits = [k for k, s in GROUPS.items() if tokens and tokens <= s]
            return hits[0] if len(hits) == 1 else None
        d["state"] = d.canonical_signature.map(classify)
    else:
        d["state"] = d.canonical_signature.map(
            lambda v: _classify_signature(v, GROUPS["shallow_open"], GROUPS["deep"])
        )
    return d.dropna(subset=["state"])[["accepted_species", "state"]]


def roster(flora, states):
    d = flora[["island_id", "accepted_species"]].drop_duplicates().copy()
    d = d.astype(str)
    return d.merge(states, on="accepted_species", validate="many_to_one")


def prepared_counts(joined, cov, cfg, category=None):
    work = joined[["island_id", "state"]].copy()
    work["y"] = work.state.astype(float) if category is None else work.state.eq(category).astype(int)
    counts = work.groupby("island_id", as_index=False).agg(successes=("y", "sum"), trials=("y", "size"))
    counts["outcome"] = TUBE if category is None else category
    counts["stratum"] = "all_observed"
    return _prepare(counts, cov, cfg)


def fit(part, cfg):
    n, g = part.island_id.nunique(), part[B].nunique()
    if n < cfg["minimum_islands_per_outcome"] or g < 10:
        return {"status": "insufficient_support", "n_islands": int(n), "n_clusters": int(g)}
    if not 0 < part.successes.sum() < part.trials.sum():
        return {"status": "no_outcome_variation", "n_islands": int(n), "n_clusters": int(g)}
    ans = fit_trait(part, TUBE, cfg)
    if ans["status"] == "ok":
        sd = float(part[D].std(ddof=0))
        ans.update(raw_log_distance_sd=sd)
        for key in ("estimate", "se", "ci_low", "ci_high"):
            ans["raw_" + key] = ans[key] / sd
    return ans


def binary_replay(flora, audit, cov, cfg, evidence, frozen, scope):
    local = dict(cfg, strata=["all_observed"], broad_outcomes={TUBE: cfg["broad_outcomes"][TUBE]})
    counts = build_broad_counts(flora, audit, local)
    d = _prepare(counts, cov, local)
    independent = prepared_counts(roster(flora, states_for_tube(audit)), cov, cfg)
    columns = ["island_id", "successes", "trials"]
    pd.testing.assert_frame_equal(
        d[columns].sort_values("island_id").reset_index(drop=True),
        independent[columns].sort_values("island_id").reset_index(drop=True),
        check_dtype=False,
    )
    rows = []
    for region in REGIONS:
        part = d.loc[d[C].eq(region)]
        ans = fit(part, cfg)
        if scope in {"broad", "wcvp"}:
            old = frozen.loc[
                frozen.evidence_scope.eq(evidence) & frozen.flora_scope.eq(scope)
                & frozen.context.eq(region) & frozen.outcome.eq(TUBE)
            ].iloc[0]
            if (ans["status"] != "ok" or ans["n_islands"] != old.n_islands
                or ans["n_species_trials"] != old.n_species_trials
                or abs(ans["estimate"] - old.estimate) > 0.002
                or abs(ans["se"] - old.se) > 0.002):
                raise ValueError("Binary parent replay failed; stop interpretation")
        rows.append(dict(evidence=evidence, scope=scope, region=region, **ans))
    return d, rows


def block_deletion(d, cfg, evidence, scope):
    rows = []
    for region in REGIONS:
        part = d.loc[d[C].eq(region)].copy()
        parent = fit(part, cfg)
        if parent["status"] != "ok":
            rows.append(dict(evidence=evidence, scope=scope, region=region, status=parent["status"]))
            continue
        for label in sorted(part[B].unique()):
            subset = part.loc[part[B].ne(label)]
            ans = fit(subset, cfg)
            rows.append(dict(
                evidence=evidence, scope=scope, region=region, excluded_block=str(label),
                n_removed=int(len(part) - len(subset)), parent_raw_estimate=parent["raw_estimate"],
                **ans,
            ))
    return rows


def categories(flora, audit, cov, cfg, evidence, scope):
    j = roster(flora, states_for_tube(audit, three=True))
    pieces = {k: prepared_counts(j, cov, cfg, k) for k in GROUPS}
    base = pieces["shallow_open"].set_index("island_id").trials
    total = sum(p.set_index("island_id").successes for p in pieces.values())
    if not total.sort_index().equals(base.sort_index()):
        if not np.array_equal(total.sort_index(), base.sort_index()):
            raise ValueError("Three-state counts do not sum to a common denominator")
    rows = []
    for region in REGIONS:
        for k, data in pieces.items():
            p = data.loc[data[C].eq(region)]
            ans = fit(p, cfg)
            rows.append(dict(evidence=evidence, scope=scope, region=region,
                             category=k, n_classified_trials=int(p.trials.sum()),
                             n_category_trials=int(p.successes.sum()), **ans))
    result = pd.DataFrame(rows)
    result["holm_6_sensitivity"] = holm_fixed(
        result.get("p_two_sided", pd.Series(np.nan, index=result.index))
    )
    return result.to_dict("records")


def ols(part, target, cfg):
    predictors = [*cfg["baseline_covariates"], D]
    if len(part) < 50 or part[B].nunique() < 10:
        return {"status": "insufficient_support"}
    x = part[predictors].to_numpy(float)
    if (x.std(axis=0) <= 0).any():
        return {"status": "invalid_design"}
    x = np.column_stack([np.ones(len(x)), (x - x.mean(axis=0)) / x.std(axis=0)])
    if np.linalg.matrix_rank(x) != x.shape[1]:
        return {"status": "rank_deficient"}
    y = part[target].to_numpy(float)
    beta = np.linalg.lstsq(x, y, rcond=None)[0]
    bread = np.linalg.inv(x.T @ x)
    scores = x * (y - x @ beta)[:, None]
    labels = part[B].to_numpy()
    infl = np.array([bread[-1] @ scores[labels == a].sum(axis=0) for a in np.unique(labels)])
    return cluster_inference(beta[-1], infl, len(x), x.shape[1])


def taxonomy_rows(flora, audit, cov, cfg, tax, evidence, scope):
    # Expectations trained on scored species, never on occurrence counts.
    taxa = tax[["accepted_species", "family", "genus"]].dropna().astype(str)
    taxa = taxa.loc[taxa.family.str.strip().ne("") & taxa.genus.str.strip().ne("")]
    taxa = taxa.drop_duplicates()
    taxa = taxa.loc[~taxa.accepted_species.duplicated(keep=False)]
    s = states_for_tube(audit).merge(taxa, on="accepted_species", validate="one_to_one")
    s["genus_key"] = s.family + "|" + s.genus
    for key in ("family", "genus_key"):
        g = s.groupby(key).state
        n = g.transform("size")
        s[key + "_mean"] = (g.transform("sum") - s.state) / (n - 1).replace(0, np.nan)
    s = s.dropna(subset=["family_mean", "genus_key_mean"])
    j = roster(flora, s[["accepted_species", "state"]]).merge(
        s[["accepted_species", "family_mean", "genus_key_mean"]],
        on="accepted_species", validate="many_to_one",
    )
    j["within_genus"] = j.state - j.genus_key_mean
    j["between_genus_within_family"] = j.genus_key_mean - j.family_mean
    summary = j.groupby("island_id", as_index=False).agg(
        observed=("state", "mean"), family_component=("family_mean", "mean"),
        genus_component=("between_genus_within_family", "mean"),
        residual=("within_genus", "mean"),
    )
    d = prepared_counts(j, cov, cfg).merge(summary, on="island_id", validate="one_to_one")
    rows = []
    for region in REGIONS:
        p = d.loc[d[C].eq(region)]
        gate = fit(p, cfg)
        fits = {name: ols(p, name, cfg) for name in
                ("observed", "family_component", "genus_component", "residual")}
        if all(a["status"] == "ok" for a in fits.values()):
            if abs(fits["observed"]["estimate"] - sum(
                fits[k]["estimate"] for k in ("family_component", "genus_component", "residual")
            )) > 1e-9:
                raise ValueError("Taxonomic slope accounting failed")
        for stage, ans in fits.items():
            rows.append(dict(evidence=evidence, scope=scope, region=region, stage=stage,
                             n_islands=int(len(p)), gate_status=gate["status"],
                             gate_estimate=gate.get("estimate"), gate_p=gate.get("p_two_sided"),
                             **ans))
    result = pd.DataFrame(rows)
    # Family-specific screen: 2 regions x 3 non-observed accounting components.
    result["holm_6_components"] = np.nan
    mask = result.stage.ne("observed")
    result.loc[mask, "holm_6_components"] = holm_fixed(
        result.loc[mask].get("p_two_sided", pd.Series(np.nan, index=result.index[mask]))
    )
    return result.to_dict("records")


def common_support(d, cov, cfg, evidence, scope):
    part = d.loc[d[C].isin(REGIONS)].merge(
        cov[["island_id", "abs_latitude"]].drop_duplicates("island_id"),
        on="island_id", validate="one_to_one",
    ).dropna(subset=["abs_latitude"])
    rows = []
    for name, columns in [("abs_latitude", ["abs_latitude"]),
                          ("lat_distance_climate", ["abs_latitude", D, *cfg["baseline_covariates"][1:]])]:
        keep = pd.Series(True, index=part.index)
        overlap = True
        for col in columns:
            a = [part.loc[part[C].eq(r), col] for r in REGIONS]
            if any(len(x) == 0 for x in a):
                overlap = False
                break
            low, high = max(x.quantile(.05) for x in a), min(x.quantile(.95) for x in a)
            if low > high:
                overlap = False
                break
            keep &= part[col].between(low, high)
        sub = part.loc[keep] if overlap else part.iloc[0:0]
        fits = [fit(sub.loc[sub[C].eq(r)], cfg) for r in REGIONS]
        item = dict(evidence=evidence, scope=scope, support=name,
                    n_north=int(sub[C].eq(REGIONS[0]).sum()), n_south=int(sub[C].eq(REGIONS[1]).sum()),
                    north_status=fits[0]["status"], south_status=fits[1]["status"])
        if all(a["status"] == "ok" for a in fits):
            # Blocks are geographically disjoint. Shared species histories remain a limitation.
            block_sets = [set(sub.loc[sub[C].eq(r), B]) for r in REGIONS]
            if not block_sets[0].intersection(block_sets[1]):
                est = fits[0]["raw_estimate"] - fits[1]["raw_estimate"]
                se = np.hypot(fits[0]["raw_se"], fits[1]["raw_se"])
                df = min(fits[0]["df"], fits[1]["df"])
                item.update(north_raw=fits[0]["raw_estimate"], south_raw=fits[1]["raw_estimate"],
                            contrast_raw=est, contrast_se=se, df=df,
                            ci_low=est-t.ppf(.975, df)*se, ci_high=est+t.ppf(.975, df)*se,
                            p_two_sided=2*t.sf(abs(est/se), df))
        rows.append(item)
    return rows


def main():
    parser = argparse.ArgumentParser(__doc__)
    for key in ("flora", "all-audit", "direct-audit", "covariates", "wcvp", "mapping"):
        parser.add_argument("--" + key, type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    frozen = pd.read_csv(FROZEN / "traitwise_results.csv")
    correction_audit(frozen).to_csv(args.output / "frozen_tube_audit.csv", index=False)
    if not args.flora:
        return
    manifest = json.loads((FROZEN / "manifest.json").read_text())
    # Original manifest was generated in a Windows worktree. Git may normalize
    # the YAML to LF in Linux. Recover its exact bytes; never waive the hash.
    config_bytes = CONFIG.read_bytes()
    config_checkout_sha = hashlib.sha256(config_bytes).hexdigest()
    config_expected = manifest["inputs"]["config"]["sha256"]
    config_representation = "checkout_exact"
    if config_checkout_sha != config_expected:
        config_bytes = config_bytes.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        if hashlib.sha256(config_bytes).hexdigest() != config_expected:
            raise ValueError("Frozen config checksum mismatch after exact CRLF reconstruction")
        config_representation = "exact_original_CRLF_reconstructed"
    cfg = yaml.safe_load(config_bytes)
    hashes = {"config": config_expected, "config_checkout": config_checkout_sha}
    for key in ("flora", "all_audit", "direct_audit", "covariates"):
        hashes[key] = checked(getattr(args, key), key, manifest)
    flora = pd.read_csv(args.flora, dtype={"island_id": str})
    cov = pd.read_csv(args.covariates, dtype={"island_id": str})
    native = flora.loc[flora.origin_status.eq("native")]
    scopes = {"broad": flora, "literal_native": native}
    wcvp_status = "unavailable: exact original WCVP/mapping inputs required"
    if args.wcvp and args.mapping:
        hashes["wcvp"] = checked(args.wcvp, "wcvp", manifest)
        hashes["mapping"] = checked(args.mapping, "mapping", manifest)
        upgraded, info = build_regional_native_compatible_flora(
            flora, pd.read_csv(args.wcvp), pd.read_csv(args.mapping, dtype={"island_id": str})
        )
        if info != manifest["wcvp_coverage"]:
            raise ValueError("Frozen WCVP coverage mismatch")
        scopes["wcvp"] = upgraded.loc[upgraded.origin_status.eq("native")]
        wcvp_status = "exact_inputs_verified"
    tax = pd.read_csv(TAXONOMY, usecols=["accepted_species", "genus", "family"])
    hashes["taxonomy_current_pinned_not_original_h1_input"] = sha256(TAXONOMY)
    all_rows = {k: [] for k in ("binary", "delete_block", "three_category", "taxonomy", "common_support", "origin_common_islands")}
    for evidence, path in (("all", args.all_audit), ("direct", args.direct_audit)):
        audit = pd.read_csv(path)
        baseline, baseline_rows = binary_replay(flora, audit, cov, cfg, evidence, frozen, "broad")
        all_rows["binary"].extend(baseline_rows)
        for scope, frame in scopes.items():
            if scope == "broad":
                d = baseline
            else:
                d, rows = binary_replay(frame, audit, cov, cfg, evidence, frozen, scope)
                all_rows["binary"].extend(rows)
                for region in REGIONS:
                    n = d.loc[d[C].eq(region)]
                    b = baseline.loc[baseline[C].eq(region) & baseline.island_id.isin(n.island_id)]
                    for name, p in (("broad_on_restricted_islands", b), (scope, n)):
                        all_rows["origin_common_islands"].append(dict(
                            evidence=evidence, restriction=scope, region=region,
                            scope=name, **fit(p, cfg)))
            all_rows["delete_block"].extend(block_deletion(d, cfg, evidence, scope))
            all_rows["three_category"].extend(categories(frame, audit, cov, cfg, evidence, scope))
            all_rows["taxonomy"].extend(taxonomy_rows(frame, audit, cov, cfg, tax, evidence, scope))
            all_rows["common_support"].extend(common_support(d, cov, cfg, evidence, scope))
    for name, rows in all_rows.items():
        pd.DataFrame(rows).to_csv(args.output / (name + ".csv"), index=False)
    receipt = dict(status="aggregate_only", inputs=hashes, wcvp=wcvp_status,
                   config_representation=config_representation, scopes=list(scopes), table_rows={k: len(v) for k,v in all_rows.items()},
                   claim_ceiling="Post-hoc composition, support and representation audits, not pollinator causation.")
    (args.output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
