"""Exact intersection of previously recovered evidence tiers, in source custody only.

Replay the two previously authenticated producers without changing their gates.
Expose their local cell sets only to this process by wrapping their final
return expression; write strictly aggregate statistics, never names/keys,
lineages, quotations, source rows or new trait labels.
"""
import argparse
import ast
import inspect
import json
import textwrap
import traceback
from pathlib import Path

import run_island_b_historical_legacy_schema_recovery as legacy
import run_island_b_historical_package_membership as package
from run_island_b_historical_trait_packet_audit import blob, TRAITS, HIST
import run_island_b_historical_trait_packet_audit as packet
import run_island_b_upstream_metadata_audit as upstream
import run_island_b_native_status_budget as budget

PINS = {
    legacy: "11805b28e22b8d541257a7b4060a97596a76a89c",
    package: "1e518bb57796f1845277f39a580fb8d5cf1f6955",
    packet: "93c8c4f4dfe2937db3da3426048318be9b201e67",
    upstream: "65534735da8c2c9072b0591de126993f51b240b2",
    budget: "ab10e03b4c39e0182b221ffedca8382fc08a74af",
}

def instrument(module, extra):
    source = textwrap.dedent(inspect.getsource(module.run))
    tree = ast.parse(source)
    assert len(tree.body) == 1 and isinstance(tree.body[0], ast.FunctionDef)
    func = tree.body[0]
    assert func.name == "run" and isinstance(func.body[-1], ast.Return)
    old = func.body[-1]
    old.value = ast.Tuple(elts=[old.value, ast.parse(extra, mode="eval").body], ctx=ast.Load())
    ast.fix_missing_locations(tree)
    namespace = dict(vars(module))
    exec(compile(tree, str(module.__file__), "exec"), namespace)
    return namespace["run"]

def stats(keys, species):
    keys = set(keys)
    return {
        "cells": len(keys),
        "all_three_species": sum(all((s, t) in keys for t in TRAITS) for s in species),
        "by_trait": {t: sum(k[1] == t for k in keys) for t in TRAITS},
    }

def compare_sets(B, locators, reviewed, pkg, curated, workflow_pkg):
    universe = set(B)
    sp = {s for s, _ in universe}
    accepted = pkg | curated | workflow_pkg
    assert len(universe) == 6702 and len(sp) == 2234
    assert all(q <= universe for q in (locators, reviewed, pkg, curated, workflow_pkg))
    assert reviewed <= locators
    assert len(locators) == 2871 and len(reviewed) == 285 and len(accepted) == 1257
    assert len(pkg) == 1164 and len(curated) == 89 and len(workflow_pkg) == 7
    assert len(pkg & (curated | workflow_pkg)) == 0
    assert len(curated & workflow_pkg) == 3
    union = locators | accepted
    partition = {
        "locator_only": locators - accepted,
        "both_tiers": locators & accepted,
        "package_workflow_only": accepted - locators,
        "neither_tier": universe - union,
    }
    assert sum(len(q) for q in partition.values()) == 6702
    assert len(union) == len(locators) + len(accepted) - len(locators & accepted)
    assert 2871 <= len(union) <= 3900
    return {
        "reference_cells": len(universe),
        "reference_species": len(sp),
        "legacy_locator_tier": stats(locators, sp),
        "legacy_individual_review_tier": stats(reviewed, sp),
        "package_workflow_tier": stats(accepted, sp),
        "partition": {k: stats(v, sp) for k, v in partition.items()},
        "any_locator_or_package_workflow_candidate": stats(union, sp),
        "individual_review_and_package_workflow": stats(reviewed & accepted, sp),
        "individual_review_or_package_workflow": stats(reviewed | accepted, sp),
        "package_manifest_overlap_with_locators": stats(pkg & locators, sp),
        "workflow_curated_overlap_with_locators": stats(curated & locators, sp),
        "workflow_package_overlap_with_locators": stats(workflow_pkg & locators, sp),
        "candidate_coverage_fraction": len(union) / len(universe),
        "original_selected_lineage_cells_certified": 0,
        "redistribution_permission_cells_certified": 0,
        "protected_identifiers_exported": False,
        "new_biological_fits": 0,
        "new_trait_origin_labels": 0,
        "scope": "cell-level candidate intersection; no original source selection or rights certification",
    }

def fixture():
    legacy.fixture()
    # Test the transformation independently, without any biological records.
    # Every transformation leaves the function body intact apart from the final return.
    assert stats({("fixture", t) for t in TRAITS}, {"fixture"})["all_three_species"] == 1
    assert stats(set(), {"fixture"})["cells"] == 0
    assert len({"a", "b"} | {"b", "c"}) == 3
    print("Synthetic aggregate and original producer fixtures passed")

def run(root, hist):
    assert all(blob(Path(mod.__file__)) == expected for mod, expected in PINS.items())
    legacy_run = instrument(legacy, "(B, old_kept|new, old_kept|rev)")
    pkg_run = instrument(package, "(B, P, C, D)")
    prior_a, (B1, locators, reviewed) = legacy_run(root, hist)
    prior_b, (B2, pkg, curated, workflow_pkg) = pkg_run(root, hist)
    assert B1 == B2
    assert prior_a["five_frozen_hashes_verified"] and prior_b["five_frozen_hashes_verified"]
    assert prior_a["original_commit"] == prior_b["historical_commit"] == HIST
    # Reproduce the previous receipt's exact per-axis and triple-complete values
    # before any new intersection or union is reported.
    def check(s, n, triple, colour, form, symmetry):
        assert s == {"cells": n, "all_three_species": triple, "by_trait": {
            "flower_primary_color": colour, "floral_form": form, "floral_symmetry": symmetry}}
    check(prior_a["union_old_and_legacy_exact_state_quality_locator"], 2871, 339, 762, 839, 1270)
    check(prior_a["union_old_and_legacy_row_review"], 285, 10, 61, 101, 123)
    check(prior_b["coverage"]["all_package_and_workflow_head_union"], 1257, 11, 33, 32, 1192)
    check(prior_b["coverage"]["manifest_gate_cells"], 1164, 2, 3, 6, 1155)
    check(prior_b["coverage"]["workflow_head_curated_cells"], 89, 9, 26, 26, 37)
    check(prior_b["coverage"]["workflow_head_package_cells"], 7, 0, 7, 0, 0)
    assert prior_a["file_manifest_sha256"] == "19954a277a4b311106e7a65fd52de839e29b9ae3b62af263a06b84c9ab4d4865"
    assert prior_b["manifest_outcomes"] == {"exact_manifest_gate_replay": 5}
    assert len(prior_b["chain_replay_results"]) == 13
    assert all(x["status"] == "producer_gate_replay_passed" for x in prior_b["chain_replay_results"])
    assert prior_b["chain_boundary"]["run"] == 31666705636
    out = compare_sets(B1, locators, reviewed, pkg, curated, workflow_pkg)
    sp = {s for s, _ in B1}
    assert out["legacy_locator_tier"] == prior_a["union_old_and_legacy_exact_state_quality_locator"]
    assert out["legacy_individual_review_tier"] == prior_a["union_old_and_legacy_row_review"]
    assert out["package_workflow_tier"] == prior_b["coverage"]["all_package_and_workflow_head_union"]
    out.update(
        five_frozen_hashes_verified=True,
        historical_commit=HIST,
        producer_blob_sha={Path(mod.__file__).name: expected for mod, expected in PINS.items()},
        prior_legacy_run=47759367983,
        prior_package_run=47761715052,
        exact_prior_tier_counts_reproduced=True,
        archive_artifact=10058653212,
        old_dispatch_boundary=31666705636,
        notes="The exact union counts cells with at least one qualifying candidate under either original tier. Neither tier establishes which original observation was selected; permission remains unverified. No repeated source discovery or biological fit."
    )
    return out

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for name in ("root", "historical", "output"):
        parser.add_argument("--"+name, type=Path)
    parser.add_argument("--test-only", action="store_true")
    args = parser.parse_args()
    try:
        fixture()
        if not args.test_only:
            result = run(args.root, args.historical)
            rendered = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(rendered + "\n")
            print("B_TRAIT_TIER_OVERLAP " + json.dumps(result, sort_keys=True, allow_nan=False))
    except Exception as exc:
        frames = traceback.extract_tb(exc.__traceback__)
        last = frames[-1]
        raise SystemExit("Trait tier overlap stopped: "+type(exc).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
