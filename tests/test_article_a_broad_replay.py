"""Synthetic and committed-output tests; no protected inputs or model fits."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "h1_broad_replay", ROOT / "scripts/submission/replay_h1_broad.py"
)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)


def test_frozen_broad_reference_and_roster():
    selector = json.loads((ROOT / M.SELECTOR).read_text(encoding="utf-8"))
    assert M.verify_reference(ROOT, selector) == {"all": "exact", "direct": "exact"}
    for scope in ("all", "direct"):
        frame = pd.read_csv(ROOT / M.RESULTS / f"{scope}_broad.csv")
        assert M.compare_scope(frame, frame.copy())["rows"] == 28
        assert set(frame["flora_scope"]) == {"broad"}
        assert set(frame["evidence_scope"]) == {scope}


def test_missing_mismatch_and_exact_crlf(tmp_path):
    file = tmp_path / "config.yml"
    expected = hashlib.sha256(b"a: 1\r\n").hexdigest()
    assert M.input_status(file, expected, config=True) == "missing"
    file.write_bytes(b"a: 1\n")
    assert M.input_status(file, expected) == "hash_mismatch"
    assert M.input_status(file, expected, config=True) == "exact_crlf_reconstruction"
    assert file.read_bytes() == b"a: 1\n"
    file.write_bytes(b"a: 2\n")
    assert M.input_status(file, expected, config=True) == "hash_mismatch"


def test_roster_counts_and_numeric_drift_fail_closed():
    ref = pd.read_csv(ROOT / M.RESULTS / "all_broad.csv")
    bad = ref.copy()
    bad.loc[0, "estimate"] += 0.02
    with pytest.raises(ValueError, match="Numerical replay differs"):
        M.compare_scope(bad, ref)
    bad = ref.copy()
    bad.loc[0, "n_islands"] += 1
    with pytest.raises(ValueError, match="fixed field"):
        M.compare_scope(bad, ref)
    bad = ref.copy()
    bad.loc[0, "context"] = "unregistered"
    with pytest.raises(ValueError, match="roster"):
        M.compare_scope(bad, ref)
    with pytest.raises(ValueError, match="28 fixed rows"):
        M.compare_scope(ref.iloc[:-1], ref)
