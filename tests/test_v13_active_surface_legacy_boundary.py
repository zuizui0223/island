from __future__ import annotations

import re
from pathlib import Path

import yaml


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "legacy" / "chapter1-pre-v13"

# These branches are historical scientific provenance after the v13 (#229-#234)
# canonicalization. They may exist under legacy/, but must not re-enter the active
# package, test, workflow, configuration, or publication-facing document surface.
RETIRED_ACTIVE_PATTERNS = (
    "src/island_v2/bombus_*.py",
    "src/island_v2/trait_bombus_analysis.py",
    "src/island_v2/m1_m3_bombus_channel_input.py",
    "src/island_v2/chapter1_h5_bombus_*.py",
    "src/island_v2/chapter1_pr138_*.py",
    "src/island_v2/chapter1_submission_freeze.py",
    "tests/test_bombus*.py",
    "tests/test_trait_bombus_analysis.py",
    "tests/test_m1_m3_bombus_channel_input.py",
    "tests/test_chapter1_h5_bombus_*.py",
    "tests/test_chapter1_pr138_*.py",
    "tests/test_chapter1_submission_freeze.py",
    ".github/workflows/*bombus*.yml",
    ".github/workflows/*pr138*.yml",
    ".github/workflows/validate-chapter1-submission-freeze.yml",
    "config/chapter1_h5_bombus_*",
    "config/chapter1_submission_freeze_lock.json",
    "docs/chapter1_h5_bombus_*.md",
    "docs/chapter1_pr138_*.md",
    "docs/chapter1_submission_freeze_20260914.md",
    "docs/chapter1_submission_freeze_20260915.md",
    "docs/chapter1_p0_*.md",
    "docs/chapter1_p1_*.md",
    "docs/manuscript_submission_contract.md",
    "scripts/build_chapter1_v10_*.py",
    "scripts/promote_chapter1_v11_*.py",
)

CANONICAL_V13 = (
    "docs/chapter1_manuscript_full_v13_global_pollination_constraint_20260917.md",
    "config/chapter1_v13_unified_island_syndrome_result_lock.json",
    "config/chapter1_v13_functional_bridge_result_lock.json",
    "docs/chapter1_unified_hypothesis_20260917.md",
    "docs/chapter1_v13_raw_colour_audit_20260917.md",
    "docs/chapter1_v13_raw_colour_coupling_audit_20260917.md",
    "docs/chapter1_submission_freeze_v13_20260917.md",
)

# Frozen parent result locks are deliberately retained in active config because the
# v13 result lock validates their contracts directly. Historical implementation code
# does not need to remain importable just because the frozen parent result does.
PROTECTED_PARENT_LOCKS = (
    "config/chapter1_all_data_route_result_lock.json",
    "config/chapter1_v12_two_panel_result_lock.json",
    "config/chapter1_v12_h5_glopl_extension_result_lock.json",
)


def test_retired_pre_v13_branches_are_not_on_active_surface() -> None:
    offenders: list[str] = []
    for pattern in RETIRED_ACTIVE_PATTERNS:
        offenders.extend(str(path.relative_to(ROOT)) for path in ROOT.glob(pattern))
    # Marshall (December 2026) is an independent contemporary diagnostic,
    # not a restored pre-v13 Bombus pathway. Keep it explicitly manual-only.
    marshall = ".github/workflows/marshall-bombus-specificity.yml"
    if marshall in offenders:
        document = yaml.safe_load((ROOT / marshall).read_text(encoding="utf-8"))
        assert document.get("on", document.get(True)) == {"workflow_dispatch": None}
        assert document["permissions"]["contents"] == "read"
        assert "scripts/marshall_bombus_specificity.py" in (ROOT / marshall).read_text()
        offenders.remove(marshall)
    assert not sorted(set(offenders)), "retired pre-v13 files remain active: " + ", ".join(
        sorted(set(offenders))
    )


REFERENCE_PATTERN = re.compile(
    r"(?<![\w./-])(?:[\w.-]+/)*(?:src/island_v2|tests)/[\w./-]+\.py"
)


def _missing_local_workflow_references(text: str, root: Path) -> list[str]:
    """Validate repository paths without truncating archived or external paths.

    External tests must belong to an explicitly declared checkout path and ref
    in the same job. Their existence is tested by the source-pinned replay job,
    not by pretending that another repository's files live in island/tests.
    """
    document = yaml.safe_load(text)
    missing = set()
    triggers = document.get("on", document.get(True))
    for relative in REFERENCE_PATTERN.findall(str(triggers)):
        if not (root / relative).is_file():
            missing.add(relative)
    for job in document.get("jobs", {}).values():
        checkouts = []
        for step in job.get("steps", []):
            settings = step.get("with", {})
            if (
                str(step.get("uses", "")).startswith("actions/checkout@")
                and settings.get("repository")
                and settings.get("ref")
                and settings.get("path")
            ):
                checkouts.append(str(settings["path"]).rstrip("/") + "/")
        for relative in REFERENCE_PATTERN.findall(yaml.safe_dump(job, width=10000)):
            if (root / relative).is_file():
                continue
            if any(relative.startswith(prefix) for prefix in checkouts):
                continue
            missing.add(relative)
    return sorted(missing)


def test_active_workflows_reference_existing_python_files() -> None:
    offenders = []
    for workflow in sorted((ROOT / ".github" / "workflows").glob("*.y*ml")):
        text = workflow.read_text(encoding="utf-8")
        offenders.extend(
            f"{workflow.relative_to(ROOT)} -> {relative}"
            for relative in _missing_local_workflow_references(text, ROOT)
        )
    assert not offenders, "active workflows reference missing Python files: " + "; ".join(offenders)


def test_workflow_reference_guard_distinguishes_local_archive_and_external_checkout(tmp_path):
    archived = tmp_path / "research/replay/tests/test_preserved.py"
    archived.parent.mkdir(parents=True)
    archived.touch()
    text = """
name: Example
on: workflow_dispatch
jobs:
  verify:
    steps:
      - uses: actions/checkout@v4
        with:
          repository: owner/dependency
          ref: 1234567
          path: work/dependency
      - run: pytest research/replay/tests/test_preserved.py work/dependency/tests/test_external.py tests/test_missing.py
"""
    assert _missing_local_workflow_references(text, tmp_path) == ["tests/test_missing.py"]
    assert _missing_local_workflow_references(
        text.replace("path: work/dependency", "path: work/other"), tmp_path
    ) == ["tests/test_missing.py", "work/dependency/tests/test_external.py"]


def test_archive_manifest_exists() -> None:
    assert (ARCHIVE / "ARCHIVE_MANIFEST.md").is_file()


def test_canonical_v13_and_required_parent_locks_remain_active() -> None:
    for relative in (*CANONICAL_V13, *PROTECTED_PARENT_LOCKS):
        assert (ROOT / relative).is_file(), relative
