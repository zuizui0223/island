"""Verify and optionally replay the frozen broad H1 scopes without WCVP inputs.

No downloads, release, model change, or default fit. Run only with locally
authorised inputs. A partial replay never certifies the WCVP sensitivity.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = Path("results/h1_final_traitwise_t_20261004")
MANIFEST = RESULTS / "manifest.json"
SELECTOR = Path("config/chapter1_submission_current.json")
INPUTS = ("flora", "all_audit", "direct_audit", "covariates", "config")
KEYS = ["evidence_scope", "flora_scope", "context", "outcome"]
EXACT = [
    "domain", "n_islands", "n_species_trials", "optimizer_success",
    "status", "df", "n_clusters", "interpretation",
]
NUMERIC = [
    "estimate", "se", "ci_low", "ci_high", "p_two_sided",
    "effective_clusters", "maximum_cluster_variance_share",
]
# Cross-platform optimizer comparison is a numerical, not byte-identity, test.
RTOL = 1e-5
ATOL = 1e-7


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def input_status(path: Path | None, expected: str, *, config: bool = False) -> str:
    if path is None or not path.is_file():
        return "missing"
    if sha256(path) == expected:
        return "exact"
    if config:
        # The pinned original used CRLF. Accept only a byte-identical
        # reconstruction, in memory; never rewrite the working config.
        raw = path.read_bytes()
        crlf = raw.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
        if hashlib.sha256(crlf).hexdigest() == expected:
            return "exact_crlf_reconstruction"
    return "hash_mismatch"


def inspect_inputs(paths: dict, manifest: dict) -> dict:
    return {
        key: input_status(paths.get(key), manifest["inputs"][key]["sha256"],
                          config=key == "config")
        for key in INPUTS
    }


def verify_reference(root: Path, selector: dict) -> dict:
    """Check the exact committed broad result bytes against the science lock."""
    return {
        scope: input_status(
            root / RESULTS / f"{scope}_broad.csv",
            selector["files"][str(RESULTS / f"{scope}_broad.csv").replace("\\", "/")],
        )
        for scope in ("all", "direct")
    }


def compare_scope(observed, reference) -> dict:
    import numpy as np

    if len(observed) != 28 or len(reference) != 28:
        raise ValueError("Expected 28 fixed rows per broad evidence scope")
    if observed.duplicated(KEYS).any() or reference.duplicated(KEYS).any():
        raise ValueError("Duplicate fixed hypothesis keys")
    a = observed.set_index(KEYS).sort_index()
    b = reference.set_index(KEYS).sort_index()
    if not a.index.equals(b.index):
        raise ValueError("Replay does not have the exact frozen hypothesis roster")
    if not a["status"].eq("ok").all() or not b["status"].eq("ok").all():
        raise ValueError("Incomplete model fits")
    for column in EXACT:
        if not a[column].equals(b[column]):
            # Equal values are required, not an identical pandas dtype.
            if not (a[column].notna() & b[column].notna() & a[column].eq(b[column])).all():
                raise ValueError(f"Replay differs in fixed field: {column}")
    differences = {}
    for column in NUMERIC:
        x, y = a[column].to_numpy(float), b[column].to_numpy(float)
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            raise ValueError(f"Non-finite replay field: {column}")
        differences[column] = float(np.max(np.abs(x - y)))
        if not np.allclose(x, y, rtol=RTOL, atol=ATOL):
            raise ValueError(f"Numerical replay differs: {column}")
    return {"rows": 28, "maximum_absolute_differences": differences}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("flora", "all_audit", "direct_audit"):
        parser.add_argument("--" + key.replace("_", "-"), type=Path)
    parser.add_argument("--covariates", type=Path,
                        default=ROOT / "results/geography_20260924/corrected_geography_covariates.csv")
    parser.add_argument("--config", type=Path,
                        default=ROOT / "config/chapter1_h1_final_traitwise_t_20261004.yml")
    parser.add_argument("--fit", action="store_true",
                        help="Explicitly run the two already-frozen broad scopes locally.")
    parser.add_argument("--output", type=Path,
                        help="New directory outside the repository for local aggregate output.")
    args = parser.parse_args()

    manifest = json.loads((ROOT / MANIFEST).read_text(encoding="utf-8"))
    selector = json.loads((ROOT / SELECTOR).read_text(encoding="utf-8"))
    paths = {key: getattr(args, key) for key in INPUTS}
    states = inspect_inputs(paths, manifest)
    refs = verify_reference(ROOT, selector)
    ready = all(state.startswith("exact") for state in states.values())
    refs_ok = all(state == "exact" for state in refs.values())
    receipt = {
        "scope": "broad_only",
        "expected_fits": 56,
        "input_status": states,
        "locked_reference_status": refs,
        "input_hash_gate_pass": ready and refs_ok,
        "wcvp_replayed": False,
        "full_h1_replay_certified": False,
        "rights_certified": False,
        "fit_performed": False,
    }
    print(json.dumps(receipt, indent=2), flush=True)
    if not ready or not refs_ok:
        return 2
    if not args.fit:
        return 0
    if args.output is None:
        parser.error("--fit requires a fresh local --output outside the repository")
    output = args.output.resolve()
    if output == ROOT or ROOT in output.parents or output.exists():
        parser.error("--output must be a nonexistent directory outside the repository")

    import numpy as np
    import pandas as pd
    import scipy
    import yaml

    from island_v2.chapter1_h1_traitwise import run_scope

    versions = {"python": platform.python_version(), "numpy": np.__version__,
                "scipy": scipy.__version__}
    if any(versions[key] != manifest[key] for key in versions):
        raise SystemExit("Frozen Python/NumPy/SciPy versions required for numerical replay")
    cfg = yaml.safe_load(paths["config"].read_text(encoding="utf-8-sig"))
    if cfg.get("multiplicity") != "none" or len(cfg["contexts"]) * len(cfg["model_outcomes"]) != 28:
        raise SystemExit("Unexpected final H1 configuration")
    flora = pd.read_csv(paths["flora"], dtype={"island_id": str})
    covariates = pd.read_csv(paths["covariates"], dtype={"island_id": str})
    frames = {}
    checks = {}
    for scope in ("all", "direct"):
        audit = pd.read_csv(paths[f"{scope}_audit"])
        result = run_scope(flora, audit, covariates, cfg, "all_observed")
        result.insert(0, "flora_scope", "broad")
        result.insert(0, "evidence_scope", scope)
        reference = pd.read_csv(ROOT / RESULTS / f"{scope}_broad.csv")
        checks[scope] = compare_scope(result, reference)
        frames[scope] = result
    # Write only after both complete comparisons pass. Never write input rows.
    output.mkdir(parents=True, exist_ok=False)
    for scope, frame in frames.items():
        frame.to_csv(output / f"{scope}_broad.csv", index=False)
    receipt.update(fit_performed=True, broad_numerical_replay_pass=True,
                   versions=versions, comparison=checks, rtol=RTOL, atol=ATOL)
    (output / "broad_replay_receipt.json").write_text(
        json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
