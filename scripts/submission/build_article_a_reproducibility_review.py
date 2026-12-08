"""Render/read back the 8 December author-review revision from the verified focused parent.

Only already-published aggregate inputs and exact parent figures. No model fits,
protected inputs, approval, release of raw data or submission.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "submission/prsb_current/article_a_pollinator_reassembly"
BOUNDARY = ROOT / "research/h1_boundary_sensitivity_20261208"
PARENT_SHA = "899adb6602cffdfe8e4f9583096e894ecf1226f8ed55c55fa23ab4bbf4ae66f1"
PARENT_OUTER = "f168e913e2158d6f7ecaeb2fe2d6c735142780c52ad44aea9975aedd3d41a2a2"
MAIN = "MANUSCRIPT_POLLINATOR_FOCUSED_20261208.md"
SI = "SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261208.md"
TABLE = "AGGREGATE_RESULTS/Table_S2b_H1_boundary_sensitivity.csv"
PREFIX = "BLINDED_WORKING/"
ARCHIVE = "Chapter1_PRSB_ARTICLE_A_REPRODUCIBILITY_AUTHOR_REVIEW_ONLY.zip"
KEYS = ("evidence_scope", "flora_scope", "context", "outcome")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def members(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names = [n for n in z.namelist() if not n.endswith("/")]
        require(len(names) == len(set(names)) and z.testzip() is None, "ZIP CRC/roster")
        require(all(not n.startswith("/") and ".." not in Path(n).parts for n in names), "ZIP paths")
        return {n: z.read(n) for n in names}


def content(raw):
    files = members(raw)
    roots = {k.split("/", 1)[0] for k in files}
    require(len(roots) == 1 and all("/" in k for k in files), "single archive root")
    return {k.split("/", 1)[1]: v for k, v in files.items()}


def verify_manifest(files):
    m = json.loads(files["REVIEW_MANIFEST.json"])
    require(set(m["files"]) == set(files) - {"REVIEW_MANIFEST.json"}, "manifest roster")
    for n, v in m["files"].items():
        require(len(files[n]) == v["bytes"] and sha(files[n]) == v["sha256"], n)
    return m


def load_parent(path):
    raw = path.read_bytes()
    if sha(raw) == PARENT_OUTER:
        outer = members(raw)
        require(len(outer) == 1, "parent outer roster")
        raw = next(iter(outer.values()))
    require(sha(raw) == PARENT_SHA, "exact 7 December inner archive")
    files = content(raw)
    m = verify_manifest(files)
    require(len(m["files"]) == 60 and not m["audit"]["ready_to_submit"], "parent gate")
    return files


def preserved_parent(files):
    # Keep all 16 standalone figure PDFs, SVG, exact captions, H4 aggregates
    # and 16 CSVs. Historical author notes are moved under a provenance folder.
    return {
        k: v for k, v in files.items()
        if k.startswith(PREFIX) and not (
            k.endswith((".docx", "MANUSCRIPT_POLLINATOR_FOCUSED_20261207.md",
                        "SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261207.md")) or
            (k.endswith(".pdf") and not k.startswith(
                (PREFIX+"MAIN_FIGURES/", PREFIX+"SUPPLEMENTARY_FIGURES/")))
        )
    }


def check_sensitivity(original, sensitivity):
    def keyed(raw):
        rr = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
        rows = {tuple(r[k] for k in KEYS): r for r in rr}
        require(len(rr) == len(rows) == 112, "112 unique keys")
        return rows
    old, new = keyed(original), keyed(sensitivity)
    require(set(old) == set(new), "fixed family")
    upper = flags = 0
    groups = {}
    for key, row in new.items():
        ref = old[key]
        require(row["status"] == ref["status"] == "ok", str(key))
        require((float(row["estimate"]) > 0) == (float(ref["estimate"]) > 0), "sign")
        require((float(row["p_two_sided"]) < .05) == (float(ref["p_two_sided"]) < .05), "nominal decision")
        require(0 <= float(row["projected_score_per_island"]) <= 1e-8, "residual")
        require(row["face"] in ("upper", "interior"), "face")
        require(row["root_status"] in ("1", "5"), "root status")
        upper += row["face"] == "upper"
        flags += row["root_status"] == "5"
        require(row["root_status"] == "1" or row["face"] == "upper", "nonprogress face")
        g = groups.setdefault("_".join(key[:2]), {"slots": 0, "nominal_support": 0})
        g["slots"] += 1
        g["nominal_support"] += float(row["p_two_sided"]) < .05
    require(upper == 26 and flags == 11, "diagnostic counts")
    require(groups == {
        "all_broad": {"slots": 28, "nominal_support": 17},
        "all_wcvp": {"slots": 28, "nominal_support": 10},
        "direct_broad": {"slots": 28, "nominal_support": 15},
        "direct_wcvp": {"slots": 28, "nominal_support": 11},
    }, "scope counts")
    return {"slots": 112, "upper": upper, "nonprogress": flags,
            "sign_changes": 0, "nominal_decision_changes": 0, "scopes": groups}


def inputs():
    return {
        PREFIX+MAIN: (SRC/MAIN).read_bytes(),
        PREFIX+SI: (SRC/SI).read_bytes(),
        PREFIX+TABLE: (BOUNDARY/"boundary_sensitivity_readback.csv").read_bytes(),
        "AUTHOR_ONLY/DATA_ACCESS_GATE.md": (ROOT/"submission/prsb_current/DATA_ACCESS_GATE.md").read_bytes(),
        "AUTHOR_ONLY/H1_BOUNDARY_SENSITIVITY_REPORT.md": (BOUNDARY/"README.md").read_bytes(),
        "AUTHOR_ONLY/H1_BOUNDARY_SENSITIVITY_SUMMARY.json": (BOUNDARY/"SUMMARY.json").read_bytes(),
        "AUTHOR_ONLY/H1_RECORDED_VERSION_DIAGNOSIS.md": (
            ROOT/"docs/ARTICLE_A_H1_RECORDED_VERSION_DIAGNOSIS_20261208.md").read_bytes(),
    }


def verify_revision(path, parent, expected_sha=None):
    raw = path.read_bytes()
    if expected_sha:
        require(sha(raw) == expected_sha, "inner readback SHA")
    old = load_parent(parent)
    new = content(raw)
    m = verify_manifest(new)
    preserved = preserved_parent(old)
    for k, v in {**preserved, **inputs()}.items():
        require(new.get(k) == v, "exact readback "+k)
    for k, v in old.items():
        if k.startswith("AUTHOR_ONLY/"):
            require(new["AUTHOR_ONLY/PARENT_20261207/"+k.split("/", 1)[1]] == v, "historical author note")
    csvs = [k for k in preserved if k.endswith(".csv")]
    figures = [k for k in preserved if k.endswith(".pdf")]
    require(len(csvs) == len(figures) == 16, "parent CSV/figure roster")
    require(sum(k.startswith(PREFIX) and k.endswith(".csv") for k in new) == 17, "new CSV roster")
    counts = check_sensitivity(old[PREFIX+"AGGREGATE_RESULTS/Table_S2_H1_traitwise.csv"], new[PREFIX+TABLE])
    docs = [k for k in new if k.startswith(PREFIX) and k.endswith(".docx")]
    require(len(docs) == 2, "Word roster")
    for k in docs:
        dc = members(new[k])
        ET.fromstring(dc["word/document.xml"])
        props = ET.fromstring(dc["docProps/core.xml"])
        names = [el.text for el in props if el.tag.endswith(("}creator", "}lastModifiedBy"))]
        require(names == ["Anonymous", "Anonymous"], "Word metadata")
    a = m["audit"]
    require(not a["page_flags"] and not a["ready_to_submit"] and not a["new_fit"]
            and not a["strict_replay_certified"], "review-only boundary")
    return {"inner_sha256": sha(raw), "manifest_members": len(m["files"]),
            "parent_csvs_preserved": len(csvs), "figure_pdfs_preserved": len(figures),
            "boundary_table": counts, "word_creator_checks": 2, "audit": a}


def build(parent, renderer, out):
    old = load_parent(parent)
    data = {**preserved_parent(old), **inputs()}
    for k, v in old.items():
        if k.startswith("AUTHOR_ONLY/"):
            data["AUTHOR_ONLY/PARENT_20261207/"+k.split("/",1)[1]] = v
    counts = check_sensitivity(old[PREFIX+"AGGREGATE_RESULTS/Table_S2_H1_traitwise.csv"], data[PREFIX+TABLE])
    bundle = out / "PRSB_ARTICLE_A_REPRODUCIBILITY_AUTHOR_REVIEW_ONLY"
    blind = bundle / "BLINDED_WORKING"
    work = out / "working"
    work.mkdir(parents=True, exist_ok=False)
    for k,v in data.items():
        p = bundle/k
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(v)
    text = data[PREFIX+MAIN].decode()
    abstract = text.split("## Abstract\n",1)[1].split("**Keywords:**",1)[0]
    body = text.split("## Introduction",1)[1].split("## References",1)[0]
    refs = list(dict.fromkeys(int(v) for m in re.finditer(r"\[(\d+(?:\s*,\s*\d+)*)\]",body) for v in m[1].split(",")))
    require(refs == list(range(1,36)) and len(abstract.split()) <= 200,"reference/abstract roster")
    si = data[PREFIX+SI].decode()
    require(re.findall(r"^# Appendix S(\d+)\.",si,re.MULTILINE) == [str(i) for i in range(1,16)], "appendix roster")
    require("S3.1 H1 input recovery" in si and "Table_S2b_H1_boundary_sensitivity.csv" in si, "new sensitivity")
    # The unchanged captions already use current H3a/H3b and H4 labels.
    groups = {}
    captions = data[PREFIX+"FIGURE_CAPTIONS_REVIEW.md"].decode()
    for part in re.split(r"(?=^## (?:Supplementary )?Figure (?:[1-6]|S(?:10|[1-9])) \|)", captions, flags=re.MULTILINE):
        m = re.match(r"^## (?:Supplementary )?Figure ([1-6]|S(?:10|[1-9])) \|", part)
        if m:
            groups[m[1]] = part.strip()
    require(set(groups) == set("123456") | {"S3","S4","S8","S9","S10"}, "caption roster")
    sys.path.insert(0, str(renderer/"scripts/submission"))
    from build_chapter1_geb_integrated_candidate import (
        BANNED,
        check_docx,
        convert_review_pdfs,
        raster_qa,
        save_blind_doc,
    )
    from present_chapter1_geb_comprehensive import restart_si_lists
    for p in blind.rglob("*"):
        if p.suffix in {".md", ".csv", ".json", ".svg"}:
            require(not BANNED.search(p.read_text()), "identity token "+p.name)
    mf = [(str(i), blind/f"MAIN_FIGURES/Figure_{i}.pdf") for i in range(1,7)]
    sf = [(f"S{i}", blind/f"SUPPLEMENTARY_FIGURES/Figure_S{i}.pdf") for i in range(1,11)]
    mdoc = blind/"Manuscript_PRSB_ARTICLE_A_REPRODUCIBILITY_REVIEW.docx"
    sdoc = blind/"Supporting_Information_PRSB_ARTICLE_A_REPRODUCIBILITY_REVIEW.docx"
    save_blind_doc(blind/MAIN,mdoc,"PRSB manuscript",mf,work,groups)
    save_blind_doc(blind/SI,sdoc,"PRSB supporting information",sf,work,groups)
    restart_si_lists(sdoc)
    convert_review_pdfs(blind)
    pages = {}
    for p in (mdoc,sdoc):
        check_docx(p,True)
        pages[p.stem] = raster_qa(p.with_suffix(".pdf"),out/"PAGE_QA"/p.stem,True)
    flags = [{"doc":k,"page":p["page"],"flags":p["flags"]} for k,v in pages.items() for p in v if p["flags"]]
    audit = {"main_words":len(body.split()), "abstract_words":len(abstract.split()),
             "references":35, "appendices":15, "parent_empirical_csvs":15,
             "parent_csvs_preserved":16, "additional_boundary_csvs":1,
             "boundary_table":counts,"figure_pdfs_preserved":16,
             "pages":{k:len(v) for k,v in pages.items()}, "page_flags":flags,
             "new_fit":False, "strict_replay_certified":False, "human_visual_proof":False,
             "rights_cleared":False, "reviewer_access_verified":False, "ready_to_submit":False}
    (bundle/"README_DO_NOT_SUBMIT.txt").write_text(
        "8 December author-review revision. Historical author notes are under AUTHOR_ONLY/PARENT_20261207. "
        "No approval, strict original replay certificate or reviewer access. Do not submit.\n")
    (bundle/"REVIEW_MANIFEST.json").write_text(json.dumps({
        "parent_inner_sha256":PARENT_SHA, "audit":audit,
        "files":{str(p.relative_to(bundle)):{"bytes":p.stat().st_size,"sha256":sha(p.read_bytes())}
                 for p in sorted(bundle.rglob("*")) if p.is_file()}},indent=2)+"\n")
    (out/"PAGE_QA"/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit,"pages":pages},indent=2)+"\n")
    target=out/ARCHIVE
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():
                z.write(p,p.relative_to(bundle.parent))
    require(not flags,"automated page flags")
    print("REVISION_BUILD "+json.dumps(verify_revision(target,parent)),flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent",type=Path,required=True)
    p.add_argument("--renderer",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--verify",type=Path)
    p.add_argument("--expected-sha")
    a=p.parse_args()
    if a.verify:
        result=verify_revision(a.verify,a.parent,a.expected_sha)
        a.out.write_text(json.dumps(result,indent=2)+"\n")
        print("REVISION_READBACK "+json.dumps(result),flush=True)
    else:
        require(a.renderer is not None,"renderer required")
        build(a.parent,a.renderer,a.out)
