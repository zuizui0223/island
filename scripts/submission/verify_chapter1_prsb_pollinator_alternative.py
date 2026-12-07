"""Verify alternative Article A review archive against the exact parent and sources."""
from __future__ import annotations

import argparse
import csv
import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "submission/prsb_current/article_a_pollinator_reassembly"
QA = ROOT / "research/chapter1_fd_integration_20261125/review_qa"
sys.path.insert(0, str(QA))
from verify_article_a_review_archive import INNER, OUTER, members, require, sha, verify


def contents(raw):
    rows = members(raw)
    roots = {name.split("/", 1)[0] for name in rows}
    require(len(roots) == 1 and all("/" in name for name in rows), "archive root")
    return {name.split("/", 1)[1]: value for name, value in rows.items()}


def verify_bundle(archive, parent, expected_sha):
    raw = archive.read_bytes()
    require(sha(raw) == expected_sha, "downloaded inner ZIP digest")
    out = contents(raw)
    manifest = json.loads(out["REVIEW_MANIFEST.json"])
    require(set(manifest["files"]) == set(out) - {"REVIEW_MANIFEST.json"}, "manifest roster")
    for name, spec in manifest["files"].items():
        require(sha(out[name]) == spec["sha256"] and len(out[name]) == spec["bytes"], name)
    verify(parent)
    p = parent.read_bytes()
    if sha(p) == OUTER:
        p = next(iter(members(p).values()))
    require(sha(p) == INNER, "parent digest")
    old = contents(p)
    prefix = "BLINDED_WORKING/"
    csvs = {n: b for n, b in old.items() if n.startswith(prefix) and n.endswith(".csv")}
    require(len(csvs) == 18, "parent CSV roster")
    for name, value in csvs.items():
        require(out[name] == value, "changed table " + name)
        rr = list(csv.reader(io.StringIO(value.decode("utf-8-sig"))))
        require(bool(rr) and all(len(row) == len(rr[0]) for row in rr), "CSV schema " + name)
    for i in range(1, 5):
        name = prefix + f"MAIN_FIGURES/Figure_{i}.pdf"
        require(out[name] == old[name], name)
    for i in range(1, 11):
        name = prefix + f"SUPPLEMENTARY_FIGURES/Figure_S{i}.pdf"
        require(out[name] == old[name], name)
    require(out[prefix+"MAIN_FIGURES/Figure_5.pdf"] == old[prefix+"MAIN_FIGURES/Figure_6.pdf"], "Fig 5 remap")
    require(out[prefix+"SUPPLEMENTARY_FIGURES/Figure_S11.pdf"] == old[prefix+"MAIN_FIGURES/Figure_5.pdf"], "Fig S11 remap")
    figs = [n for n in out if n.startswith((prefix+"MAIN_FIGURES/",prefix+"SUPPLEMENTARY_FIGURES/")) and n.endswith(".pdf")]
    require(len(figs) == 17, "figure roster")
    for source_name, target in (
        ("MANUSCRIPT_AUTHOR_REVIEW.md", "MANUSCRIPT_AUTHOR_REVIEW.md"),
        ("SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md", "SUPPLEMENTARY_INFORMATION_AUTHOR_REVIEW.md"),
        ("H4_MATCHED_LINK_PANELS.json", "H4_MATCHED_LINK_PANELS.json"),
        ("FIGURE_6_POLLINATOR.svg", "MAIN_FIGURES/Figure_6.svg"),
    ):
        require(out[prefix+target] == (SOURCE/source_name).read_bytes(), "source readback " + source_name)
    for note in ("THEORY_AND_PRIOR_ART_AUDIT_20261206.md", "EVIDENCE_CHAIN_AND_STOP_RULE_20261206.md"):
        require("AUTHOR_ONLY/"+note in out and not any(n.startswith(prefix) and n.endswith(note) for n in out), "author-only " + note)
    data = json.loads(out[prefix+"H4_MATCHED_LINK_PANELS.json"])
    require(len(data["panels"]) == 28 and len(data["matched_geography_without_plant_filter"]) == 6, "H4 slots")
    require(sum(v["status"] == "fit" for v in data["panels"]) == 26, "H4 fitted")
    sv = out[prefix+"MAIN_FIGURES/Figure_6.svg"]
    require(b"47505951148" not in sv and b"zuizui0223" not in sv, "SVG source ID")
    ET.fromstring(sv)
    docs = [n for n in out if n.startswith(prefix) and n.endswith(".docx")]
    require(len(docs) == 2, "Word roster")
    for n in docs:
        dc = members(out[n])
        ET.fromstring(dc["word/document.xml"])
        props = ET.fromstring(dc["docProps/core.xml"])
        names = [el.text for el in props if el.tag.endswith(("}creator", "}lastModifiedBy"))]
        require(names == ["Anonymous", "Anonymous"], "Word metadata " + n)
    a = manifest["audit"]
    require(a["page_flags"] == [] and not a["ready_to_submit"] and not a["new_fit"], "audit boundary")
    return {"inner_zip_sha256": sha(raw), "crc": "pass", "manifest_members": len(manifest["files"]),
            "parent_csvs_byte_identical": len(csvs), "old_figure_pdfs_preserved": 16,
            "new_figure_pdfs": 1, "h4_panels": 28, "h4_prefilter": 6,
            "word_crc_and_creator_check": len(docs), "audit": a, "human_visual_proof": False,
            "rights_cleared": False, "reviewer_access_verified": False, "ready_to_submit": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--parent", required=True, type=Path)
    parser.add_argument("--expected-sha", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    result = verify_bundle(args.archive, args.parent, args.expected_sha)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print("ALTERNATIVE_ARCHIVE_READBACK " + json.dumps(result), flush=True)
