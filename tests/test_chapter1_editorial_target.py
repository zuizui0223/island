"""Editorial target only: never promote or replace the scientific lock."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_prsb_target_keeps_scientific_lock_and_archived_geb():
    target = json.loads((ROOT / "config/chapter1_editorial_target.json").read_text())
    assert target["short_name"] == "PRSB"
    assert target["scientific_lock_unchanged"] is True
    science = (ROOT / target["science_selector"]).read_bytes()
    git_blob = hashlib.sha1(f"blob {len(science)}\0".encode() + science).hexdigest()
    assert git_blob == target["science_selector_blob"]
    assert target["previous_editorial_package"]["status"] == "archived_not_active"
    previous = json.loads((ROOT / target["previous_editorial_package"]["config"]).read_text())
    assert previous["target_journal"] == "Global Ecology and Biogeography"
    assert previous["science_selector"] == target["science_selector"]
    assert target["source_review"]["pr"] == 370
    assert target["source_review"]["aggregate_csvs"] == 22
    assert target["requirements"]["abstract_max_words"] == 200
    assert target["requirements"]["double_anonymous"]
    assert target["requirements"]["transparent_peer_review"]
    assert not target["ready_to_submit"]
    assert not target["external_submission_performed"]
    assert all(v == "pending" for v in target["submission_gates"].values())
    assert (ROOT / target["active_editorial_workspace"]).is_file()
    assert "Active journal first-shot (30 November 2026): Proceedings" in (ROOT / "README.md").read_text()
