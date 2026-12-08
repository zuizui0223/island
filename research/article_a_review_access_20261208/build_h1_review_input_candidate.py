"""Local-only model-input minimization audit; no fits, no permission grants."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from island_v2.chapter1_all_data_probability import (
    _prepare, _standardize, build_broad_counts,
)
from island_v2.chapter1_wcvp_native_compatibility import build_regional_native_compatible_flora

KEYS = ["evidence_scope", "flora_scope", "context", "outcome"]
SOURCE_BLOBS = {
    "chapter1_all_data_probability.py": "9ce9ad14a275467844c7c997cea5cb4ea914a183",
    "chapter1_h1_traitwise.py": "2443165673f03c2b3aa447615473f082929692ee",
    "chapter1_wcvp_native_compatibility.py": "956c2e024ae60379ce1acc8ab1ea38942c75b59a",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def low_counts(y, n):
    # A screening diagnostic, not a privacy/anonymity or licensing guarantee.
    return {"rows": int(len(n)), "n_eq_1": int(np.sum(n == 1)),
            "n_le_5": int(np.sum(n <= 5)),
            "all_same_state": int(np.sum((y == 0) | (y == n))),
            "n_le_5_all_same_state": int(np.sum((n <= 5) & ((y == 0) | (y == n))))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    repo, output = a.repo.resolve(), a.output.resolve()
    assert output != repo and repo not in output.parents and not output.exists()
    os.umask(0o077)
    rd = Path("results/h1_final_traitwise_t_20261004")
    m = json.loads((repo / rd / "manifest.json").read_text())
    lock = json.loads((repo / "config/chapter1_submission_current.json").read_text())
    paths = {k: a.inputs / v["name"] for k, v in m["inputs"].items()}
    assert len(paths) == 7 and all(sha(v) == m["inputs"][k]["sha256"] for k, v in paths.items())
    for name, expected in SOURCE_BLOBS.items():
        raw = (repo / "src/island_v2" / name).read_bytes()
        assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == expected
    for name in ("all_broad", "all_wcvp", "direct_broad", "direct_wcvp", "traitwise_results"):
        f = rd / (name + ".csv")
        assert sha(repo / f) == lock["files"][f.as_posix()]
    ref = pd.read_csv(repo / rd / "traitwise_results.csv").set_index(KEYS)
    assert len(ref) == 112 and ref.index.is_unique
    cfg = yaml.safe_load(paths["config"].read_text())
    flora = pd.read_csv(paths["flora"], dtype={"island_id": str})
    cov = pd.read_csv(paths["covariates"], dtype={"island_id": str})
    native, cover = build_regional_native_compatible_flora(
        flora, pd.read_csv(paths["wcvp"]), pd.read_csv(paths["mapping"], dtype={"island_id": str}))
    assert cover == m["wcvp_coverage"]
    cols = [*cfg["baseline_covariates"], cfg["geography_column"]]
    output.mkdir(mode=0o700, parents=True)
    panel_manifest, risk, nest = [], [], []
    keys = set()
    for e in ("all", "direct"):
        audit = pd.read_csv(paths[e + "_audit"])
        broad_counts = {}
        for f, source, stratum in (("broad", flora, "all_observed"), ("wcvp", native, "all_native")):
            local = dict(cfg, strata=[stratum])
            prepared = _prepare(build_broad_counts(source, audit, local), cov, local)
            for context in cfg["contexts"]:
                for outcome in cfg["model_outcomes"]:
                    key = (e, f, context, outcome)
                    part = prepared.loc[prepared[cfg["context_column"]].eq(context) & prepared.outcome.eq(outcome)]
                    assert part.island_id.is_unique
                    x = np.column_stack([np.ones(len(part)), *[_standardize(part[c]) for c in cols]])
                    y, n = part.successes.to_numpy(float), part.trials.to_numpy(float)
                    labels = part[cfg["cluster_column"]].astype(str).to_numpy()
                    orig_labels, group = np.unique(labels, return_inverse=True)
                    # Preserve the original lexical order of cluster sums without exporting their labels.
                    groups = np.array([f"{v:08d}" for v in group], dtype="U8")
                    assert np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(n).all()
                    assert (y == y.astype(int)).all() and (n == n.astype(int)).all()
                    original = ref.loc[key]
                    assert len(part) == original.n_islands and int(n.sum()) == original.n_species_trials
                    assert len(orig_labels) == original.n_clusters
                    # No source row, island ID, raw covariate, original block code or species identifier.
                    target = output / f"panel_{len(panel_manifest):03d}.npz"
                    np.savez_compressed(target, y=y, n=n, design=x, cluster=groups)
                    with np.load(target, allow_pickle=False) as z:
                        assert set(z.files) == {"y", "n", "design", "cluster"}
                        for name, value in (("y", y), ("n", n), ("design", x), ("cluster", groups)):
                            assert np.array_equal(z[name], value)
                        for idx, label in enumerate(orig_labels):
                            assert np.array_equal(z["cluster"] == f"{idx:08d}", labels == label)
                    panel_manifest.append({"key": key, "file": target.name, "sha256": sha(target),
                                           "rows": len(y), "trial_sum": int(n.sum()), "clusters": len(orig_labels)})
                    keys.add(key)
                    risk.append({"scope": e + "_" + f, **low_counts(y, n),
                                 "unique_design_rows": int(np.sum(np.unique(x, axis=0, return_counts=True)[1] == 1))})
                    # WCVP native-compatible records are a subset of the same broad evidence roster.
                    # Screen exact arithmetic disclosure if both scopes can be linked; no row-level result exported.
                    c = part.set_index("island_id")[["successes", "trials"]]
                    if f == "broad":
                        broad_counts[(context, outcome)] = c
                    else:
                        b = broad_counts[(context, outcome)]
                        assert c.index.isin(b.index).all()
                        delta = b.loc[c.index] - c
                        dy, dn = delta.successes.to_numpy(float), delta.trials.to_numpy(float)
                        assert (dn >= 0).all() and (dy >= 0).all() and (dy <= dn).all()
                        nest.append({"evidence": e, "overlap_rows": len(dn),
                                     **low_counts(dy[dn > 0], dn[dn > 0])})
    assert len(panel_manifest) == len(keys) == 112 and keys == set(ref.index)
    risks = pd.DataFrame(risk).groupby("scope").sum().to_dict("index")
    diffs = pd.DataFrame(nest).groupby("evidence").sum().to_dict("index")
    private = {"release_status": "owner_only_candidate_not_authorized_for_sharing",
               "model_design_columns": ["intercept", *cols], "panels": panel_manifest}
    (output / "PRIVATE_MODEL_INPUT_MANIFEST.json").write_text(json.dumps(private, indent=2) + "\n")
    summary = {"status": "exact_model_input_roundtrip_no_refit", "input_hashes_verified": 7,
               "frozen_reference_csvs_verified": 5, "original_model_blobs_verified": 3,
               "wcvp_counts_exact": True, "panels": 112, "all_panel_keys_counts_and_cluster_counts_match": True,
               "stored_arrays_equal_original_design_inputs": True,
               "original_cluster_partition_and_sorted_sum_order_preserved": True,
               "scope_disclosure_screen": risks, "same_evidence_broad_minus_wcvp_screen": diffs,
               "model_input_candidate_bytes": sum(p.stat().st_size for p in output.glob("*.npz")),
               "raw_species_or_island_ids_exported": False, "anonymity_certified": False,
               "permission_granted": False, "review_access_granted": False, "new_fit": False,
               "strict_replay_certified": False}
    (output / "AGGREGATE_AUDIT.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
