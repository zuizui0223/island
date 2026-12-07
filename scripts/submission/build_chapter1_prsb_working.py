"""Build a PRSB author-editing package from the verified prior review archive.

The source archive is used only for frozen figures/tables and comparison text.
No restricted observations, biological fitting or final submission authorization.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "submission/prsb_current"
PARENT = "14895f8a05b8bc66f435223d115855f1f9248606795ed0e664afa3381454993b"
OLD_ROOT = "GEB_COMPREHENSIVE_AUTHOR_REVIEW_ONLY"
OLD_MAIN = "MANUSCRIPT_BLINDED_REVIEW_COMPREHENSIVE_20261128.md"
OLD_SI = "SUPPLEMENTARY_INFORMATION_BLINDED_REVIEW_COMPREHENSIVE_20261128.md"
MAIN = "MANUSCRIPT_NUMBERED_WORKING.md"
SI = "SUPPLEMENTARY_INFORMATION_NUMBERED_WORKING.md"
ROSTER = "Table_GBIF_download_citations.csv"
CITE = re.compile(r"\[(\d+(?:,\d+)*)\]")
PINS = {
    "config/gbif_full_acquisition_v2.json": "12c8eedb7f5635437fc8141c23ead16fc9506f65",
    "data/v2/staging/gbif/collected/collection_manifest.csv":
        "efa918fef76f47255d28ebb53737eff37769b90e",
    "data/v2/staging/gbif/collected/collection_status.json":
        "9b186799a43f9108cf62f6a54eef074f8d42d3c3",
    "config/chapter1_submission_current.json": "8d284752eddcc01dfa2a979797d08388f98bef82",
}


def read(path):
    return path.read_text(encoding="utf-8")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def section(text, a, b):
    return text[text.index(a):text.index(b, text.index(a))]


def replace_once(text, original, replacement):
    assert original in text, original[:80]
    return text.replace(original, replacement, 1)


def verify_roster():
    for name, pin in PINS.items():
        assert blob((ROOT / name).read_bytes()) == pin, name
    campaign = json.loads(read(ROOT / "config/gbif_full_acquisition_v2.json"))
    ledger = {v["block_id"]: v for v in campaign["ledger"]}
    collected = rows(ROOT / "data/v2/staging/gbif/collected/collection_manifest.csv")
    status = json.loads(read(ROOT / "data/v2/staging/gbif/collected/collection_status.json"))
    actual = rows(R / ROSTER)
    assert len(ledger) == len(collected) == len(actual) == 103
    assert len({x["doi"] for x in actual}) == 103
    assert len({x["block_id"] for x in actual}) == 103
    expected = []
    for x in collected:
        a = ledger[x["block_id"]]
        assert x["doi"] == a["doi"] and x["download_key"] == a["download_key"]
        assert x["collection_status"] == "collected" and a["request_status"] == "succeeded"
        assert re.fullmatch(r"10\.15468/dl\.[a-z0-9]+", x["doi"])
        row = {k: x[k] for k in ("block_id", "download_key", "doi", "collection_status",
                                  "archive_sha256", "n_source_rows",
                                  "n_rows_retained_after_global_dedup")}
        row["doi_url"] = "https://doi.org/" + x["doi"]
        row["submitted_at_utc"] = a["submitted_at_utc"]
        expected.append(row)
    assert actual == expected
    assert status["n_island_species_pairs"] == 1039757
    assert status["n_collected_succeeded_blocks"] == 103
    assert status["n_failed_blocks"] == 0
    return {"downloads": 103, "island_species_pairs": 1039757,
            "raw_rows": sum(int(x["n_source_rows"]) for x in actual),
            "retained_rows": sum(int(x["n_rows_retained_after_global_dedup"]) for x in actual)}


def verify_text(oldmain, oldsi):
    order = json.loads(read(R / "REFERENCE_ORDER_AUDIT.json"))
    meta = json.loads(read(R / "REFERENCE_METADATA_VERIFIED_20261130.json"))
    convert = json.loads(read(R / "DATA_REFERENCE_CONVERSION_20261130.json"))
    assert blob(oldmain) == order["source_blob"]
    assert blob(oldsi) == convert["source_si_blob"]
    original = oldmain.decode("utf-8")
    body = section(original, "## Introduction", "## References")
    for g in order["main_citation_groups"]:
        body = replace_once(body, g["original"], g["replacement"])
    shift = convert["old_to_new"]
    body = CITE.sub(lambda m: "[" + ",".join(shift[str(n)] if isinstance(shift[str(n)], str)
                                           else str(shift[str(n)])
                                           for n in m[1].split(",")) + "]", body)
    for g in convert["main_additions"]:
        body = replace_once(body, g["original"], g["replacement"])
    main = read(R / MAIN)
    assert body == section(main, "## Introduction", "## References")
    refs = section(main, "## References", "## Data and Code Availability")
    refs = refs.split("\n", 1)[1].strip().split("\n\n")
    expected = {int(shift[str(v["number"])]): v["formatted_working_reference"]
                for v in meta["references"]}
    expected.update({int(k): v for k, v in convert["new_references"].items()})
    assert refs == [f"{i}. {expected[i]}" for i in range(1, 35)]
    cited = [int(n) for m in CITE.finditer(body) for n in m[1].split(",")]
    assert list(dict.fromkeys(cited)) == list(range(1, 35))
    assert len(set(re.findall(r"doi:(10\.[^\s)]+)", "\n".join(refs)))) == 34
    abstract = section(main, "## Abstract", "**Keywords:**").split("\n", 1)[1]
    assert len(abstract.split()) == 182
    assert len(body.split()) == 4865
    assert main[main.index("## Data and Code Availability"):] == original[
        original.index("## Data and Code Availability"):]
    si = read(R / SI)
    expected_si = oldsi.decode("utf-8")
    for g in convert["si_replacements"]:
        expected_si = replace_once(expected_si, g["original"], g["replacement"])
    assert si.split("# Appendix S14.", 1)[0].rstrip() == expected_si.rstrip()
    assert "Table_GBIF_download_citations.csv" in si
    assert not re.search(r"\bGEB\b|geb_current|chapter1_geb_submission", main + si), "stale journal route"
    assert all(1 <= int(n) <= 34 for m in CITE.finditer(si) for n in m[1].split(","))
    return {"abstract_words": 182, "body_words": 4865, "references": 34,
            "source_body_preserved_except_audited_edits": True,
            "source_si_preserved_except_citations_and_S14": True,
            "audited_si_journal_label_correction": True}


def verify_focused():
    """Replay every audited textual edit, retaining all secondary evidence."""
    f = R / "focused"
    plan = json.loads(read(f / "EDIT_PLAN.json"))
    parent = (R / MAIN).read_bytes()
    parent_si = (R / SI).read_bytes()
    assert blob(parent) == plan["parent_main_blob"]
    assert blob(parent_si) == plan["parent_si_blob"]
    original = parent.decode("utf-8")
    actual = read(f / "MANUSCRIPT_FOCUSED_AUTHOR_EDITING.md")
    expected = original
    for p in plan["paragraph_moves"]:
        assert expected.count(p["original"]) == 1, p["index"]
        expected = replace_once(expected, p["original"], p["replacement"])
    expected = re.sub(r"\n{3,}", "\n\n", expected)
    for p in plan["main_edits"]:
        assert expected.count(p["original"]) == 1
        expected = replace_once(expected, p["original"], p["replacement"])
    assert actual == expected
    si = read(f / "SUPPLEMENTARY_INFORMATION_FOCUSED_AUTHOR_EDITING.md")
    expected_si = parent_si.decode("utf-8")
    for p in plan["si_edits"]:
        assert expected_si.count(p["original"]) == 1
        expected_si = replace_once(expected_si, p["original"], p["replacement"])
    expected_si = expected_si.rstrip() + "\n\n---\n\n" + plan["appendix"] + "\n"
    assert si == expected_si
    appendix = si.split("# Appendix S15.", 1)[1]
    for p in plan["paragraph_moves"]:
        assert p["original"] in appendix
    body = section(actual, "## Introduction", "## References")
    assert len(body.split()) == plan["body_words"] == 4062
    addendum = plan["discussion_genus_covariance_addendum"]
    assert blob(si.encode("utf-8")) == addendum["supplementary_source_blob"]
    assert si.count(addendum["table_row"]) == 1
    assert math.isclose(addendum["between_genus_pp"] + addendum["within_genus_pp"],
                        addendum["covariance_difference_pp"], rel_tol=0, abs_tol=1e-10)
    assert actual.split("## Discussion", 1)[1].split("## References", 1)[0].count(addendum["sentence"]) == 1
    assert addendum["words_added"] == 33
    abstract = section(actual, "## Abstract", "**Keywords:**").split("\n", 1)[1]
    assert len(abstract.split()) == plan["abstract_words"] == 165
    assert actual[actual.index("## References"): ] == original[original.index("## References"): ]
    cited = [int(n) for m in CITE.finditer(body) for n in m[1].split(",")]
    assert list(dict.fromkeys(cited)) == list(range(1, 35))
    assert len(plan["paragraph_moves"]) == 13
    assert plan["ready_to_submit"] is False and plan["new_empirical_fit"] is False
    return {"focused_author_editing": True, "abstract_words": 165, "body_words": 4062,
            "genus_covariance_discussion_addendum_verified": True,
            "relocated_or_condensed_paragraphs_preserved": 13,
            "original_references_and_availability_unchanged": True,
            "first_appearance_reference_order_preserved": True,
            "figure_numbering_unchanged": True}


def build(archive, renderer, out, focused=False):
    assert sha(archive.read_bytes()) == PARENT
    roster = verify_roster()
    out.mkdir(parents=True, exist_ok=True)
    bundle = out / ("PRSB_FOCUSED_AUTHOR_EDITING_ONLY" if focused else "PRSB_AUTHOR_EDITING_ONLY")
    blind = bundle / "BLINDED_WORKING"
    author = bundle / "AUTHOR_ONLY"
    work = out / "working"
    for p in (blind, author, work):
        p.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(renderer / "scripts/submission"))
    from build_chapter1_geb_integrated_candidate import (
        BANNED,
        check_docx,
        convert_review_pdfs,
        raster_qa,
        save_blind_doc,
    )
    from present_chapter1_geb_comprehensive import restart_si_lists

    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        manifest = json.loads(z.read(f"{OLD_ROOT}/REVIEW_MANIFEST.json"))
        assert len(manifest["files"]) == 57
        assert manifest["audit"]["source_commit"] == "3c4f03ecaf3fa95d21421a7b5e0b4685f2d5d9e7"
        assert set(z.namelist()) == {f"{OLD_ROOT}/{p}" for p in manifest["files"]} | {
            f"{OLD_ROOT}/REVIEW_MANIFEST.json"}
        for p, v in manifest["files"].items():
            raw = z.read(f"{OLD_ROOT}/{p}")
            assert len(raw) == v["bytes"] and sha(raw) == v["sha256"], p
        prefix = f"{OLD_ROOT}/BLINDED_REVIEW/"
        audit = verify_text(z.read(prefix + OLD_MAIN), z.read(prefix + OLD_SI))
        if focused:
            audit.update(verify_focused())
        groups = {}
        for name in ("MAIN_FIGURES", "SUPPLEMENTARY_FIGURES", "AGGREGATE_RESULTS"):
            (blind / name).mkdir()
        for p in manifest["files"]:
            if re.fullmatch(r"BLINDED_REVIEW/(MAIN_FIGURES|SUPPLEMENTARY_FIGURES)/Figure_(?:S)?[1-8]\.pdf", p) or re.fullmatch(
                    r"BLINDED_REVIEW/AGGREGATE_RESULTS/[^/]+\.csv", p):
                rel = p.removeprefix("BLINDED_REVIEW/")
                (blind / rel).write_bytes(z.read(f"{OLD_ROOT}/{p}"))
        captions = z.read(prefix + "FIGURE_CAPTIONS_REVIEW.md").decode()
        (blind / "FIGURE_CAPTIONS_REVIEW.md").write_text(captions, encoding="utf-8")
        for part in re.split(r"(?=^## (?:Supplementary )?Figure (?:[1-6]|S[1-8]) \|)", captions, flags=re.MULTILINE):
            m = re.match(r"^## (?:Supplementary )?Figure ([1-6]|S[1-8]) \|", part)
            if m:
                groups[m[1]] = part.strip()
        assert set(groups) == set("123456") | {"S3", "S4", "S8"}
    mains = [(str(i), blind / "MAIN_FIGURES" / f"Figure_{i}.pdf") for i in range(1, 7)]
    supp = [(f"S{i}", blind / "SUPPLEMENTARY_FIGURES" / f"Figure_S{i}.pdf") for i in range(1, 9)]
    assert all(p.is_file() for _, p in mains + supp)
    tables = sorted((blind / "AGGREGATE_RESULTS").glob("*.csv"))
    assert len(tables) == 22 and sum(len(rows(p)) for p in tables) == 2291
    shutil.copy2(R / ROSTER, blind / ROSTER)
    main_source, si_source = R / MAIN, R / SI
    if focused:
        main_source = R / "focused/MANUSCRIPT_FOCUSED_AUTHOR_EDITING.md"
        si_source = R / "focused/SUPPLEMENTARY_INFORMATION_FOCUSED_AUTHOR_EDITING.md"
        shutil.copy2(R / "focused/EDIT_PLAN.json", author / "FOCUSED_EDIT_PLAN.json")
    for source in (main_source, si_source):
        shutil.copy2(source, blind / source.name)
    for name in ("README.md", "AUTHOR_ADAPTATION_BRIEF.md", "AI_USE_AND_AUTHOR_VERIFICATION.md",
                 "DATA_ACCESS_GATE.md", "DATA_CITATION_AUDIT_20261130.md",
                 "REFERENCE_ORDER_AUDIT.json", "REFERENCE_METADATA_VERIFIED_20261130.json",
                 "DATA_REFERENCE_CONVERSION_20261130.json"):
        shutil.copy2(R / name, author / name)
    mdoc = blind / "Manuscript_PRSB_AUTHOR_EDITING.docx"
    sdoc = blind / "Supporting_Information_PRSB_AUTHOR_EDITING.docx"
    save_blind_doc(main_source, mdoc, "PRSB manuscript", mains, work, groups)
    save_blind_doc(si_source, sdoc, "PRSB supporting information", supp, work, groups)
    restart_si_lists(sdoc)
    convert_review_pdfs(blind)
    pages = {}
    for doc in (mdoc, sdoc):
        check_docx(doc, True)
        pages[doc.stem] = raster_qa(doc.with_suffix(".pdf"), out / "PAGE_QA" / doc.stem, True)
    import fitz
    with fitz.open(mdoc.with_suffix(".pdf")) as pdf:
        text = " ".join(p.get_text() for p in pdf)
        main_keys = ("0.02762", "10.1002/joc.5086", "0.09191", "0.22031", "10.5061/dryad.ghx3ffbrh")
        if not focused:
            main_keys += ("0.01967", "0.02463", "0.02089")
        for key in main_keys:
            assert key in text, key
    with fitz.open(sdoc.with_suffix(".pdf")) as pdf:
        text = " ".join(p.get_text() for p in pdf)
        si_keys = ("S13.5", "S14.1", "S14.2", "S14.3", "Table_GBIF_download_citations.csv")
        if focused:
            si_keys += ("S15.1", "S15.2", "S15.3", "0.01967", "0.02463", "0.02089")
        for key in si_keys:
            assert key in text, key
    for p in blind.rglob("*"):
        if p.suffix in {".csv", ".md"}:
            assert not BANNED.search(read(p)), p.name
    flags = [{"document": k, "page": p["page"], "flags": p["flags"]}
             for k, v in pages.items() for p in v if p["flags"]]
    audit.update({"roster": roster, "parent_inner_sha256": PARENT,
                  "original_aggregate_tables": 22, "aggregate_rows": 2291,
                  "additional_provenance_tables": 1, "figures": [6, 8],
                  "pages": {k: len(v) for k, v in pages.items()},
                  "page_flags": flags, "author_proof_complete": False,
                  "original_raw_inputs_replayed": False, "ready_to_submit": False})
    (out / "PAGE_QA" / "PAGE_AUDIT.json").write_text(json.dumps({"audit": audit, "pages": pages}, indent=2))
    (bundle / "README_DO_NOT_SUBMIT.txt").write_text(
        "PRSB author-editing copy only. No external sharing/submission, raw data release "
        "or author approval. Full author scientific/prose proof, data and AI policy, "
        "citation-context checks and current journal-specific length review remain pending.\n")
    (bundle / "REVIEW_MANIFEST.json").write_text(json.dumps({
        "audit": audit, "files": {str(p.relative_to(bundle)): {
            "sha256": sha(p.read_bytes()), "bytes": p.stat().st_size}
            for p in sorted(bundle.rglob("*")) if p.is_file()}}, indent=2) + "\n")
    target = out / ("Chapter1_PRSB_FOCUSED_AUTHOR_EDITING_ONLY.zip" if focused else "Chapter1_PRSB_AUTHOR_EDITING_ONLY.zip")
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(bundle.parent))
    print("PRSB_WORKING_RENDER_RESULT " + json.dumps(audit), flush=True)
    assert not flags, flags


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--renderer", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--focused", action="store_true")
    args = parser.parse_args()
    build(args.archive, args.renderer, args.out, focused=args.focused)
