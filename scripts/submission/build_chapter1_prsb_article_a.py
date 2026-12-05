"""Assemble a separated Article A review edition from a fixed prior archive.

No biological refit, new data release, or author approval.
The original archive remains intact, including Article B results.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "submission/prsb_current/article_a_separated"
QA = ROOT / "research/chapter1_fd_integration_20261125/review_qa"
sys.path.insert(0, str(QA))
from verify_plant_assembly_archive import read_archive
from verify_plant_assembly_archive import verify as verify_parent

PARENT_MAIN = "BLINDED_WORKING/MANUSCRIPT_PLANT_ASSEMBLY_AUTHOR_EDITING.md"
PARENT_SI = "BLINDED_WORKING/SUPPLEMENTARY_INFORMATION_PLANT_ASSEMBLY_AUTHOR_EDITING.md"
MAIN = "MANUSCRIPT_ARTICLE_A_AUTHOR_EDITING.md"
SI = "SUPPLEMENTARY_INFORMATION_ARTICLE_A_AUTHOR_EDITING.md"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def section(text, start, end):
    i = text.index(start)
    return text[i:text.index(end, i + len(start))]


def renumber(text):
    text = re.sub(r"(?<![A-Za-z0-9])S12\.(3|4)(?!\d)", lambda m: "S10." + str(int(m[1])-2), text)
    return re.sub(r"(?<![A-Za-z0-9])S(13|14|15)(?!\d)", lambda m: "S"+str(int(m[1])-2), text)


def edits(text, plan):
    for p in plan:
        require(text.count(p["original"]) == 1, "edit anchor")
        text = text.replace(p["original"], p["replacement"], 1)
    return renumber(text)


def verify_text(files, plan):
    parent_main = files[PARENT_MAIN]
    parent_si = files[PARENT_SI]
    require(blob(parent_main) == plan["parent_main_blob"], "main parent")
    require(blob(parent_si) == plan["parent_si_blob"], "SI parent")
    oldmain = parent_main.decode()
    oldsi = parent_si.decode()
    main = (SOURCE / MAIN).read_text()
    si = (SOURCE / SI).read_text()
    require(main == edits(oldmain, plan["edits"]["main"]), "main exact edit replay")
    require(si == edits(oldsi, plan["edits"]["si"]), "SI exact edit replay")
    require(section(si, "# Appendix S1.", "# Appendix S9.") ==
            section(oldsi, "# Appendix S1.", "# Appendix S9."), "core SI unchanged")
    require(section(si, "## S10.1 Animal channel", "## S10.2 Evidence coverage").split("\n",1)[1] ==
            section(oldsi, "## S12.3 Animal channel", "## S12.4 Evidence coverage").split("\n",1)[1],
            "mixed-input S12.3 body unchanged")
    require(section(si, "# Appendix S11.", "# Appendix S12.") ==
            renumber(section(oldsi, "# Appendix S13.", "# Appendix S14.")), "prediction evidence unchanged")
    require(section(si, "# Appendix S12.", "# Appendix S13.") ==
            renumber(section(oldsi, "# Appendix S14.", "# Appendix S15.")), "data provenance unchanged")
    require(section(main, "## Abstract", "**Keywords:**") == section(oldmain, "## Abstract", "**Keywords:**"),
            "abstract unchanged")
    require(section(main, "## References", "## Data and Code Availability") ==
            section(oldmain, "## References", "## Data and Code Availability"), "bibliography unchanged")
    body = section(main, "## Introduction", "## References")
    cited = [int(n) for m in re.finditer(r"\[(\d+(?:,\d+)*)\]",body) for n in m[1].split(",")]
    require(list(dict.fromkeys(cited)) == list(range(1,35)), "reference order")
    require(len(body.split()) == plan["main_words"] == 4704, "main word count")
    require(len(si.split()) == plan["SI_words"] == 9641, "SI word count")
    require([int(n) for n in re.findall(r"^# Appendix S(\d+)\.",si,flags=re.MULTILINE)] ==
            list(range(1,14)), "appendix numbering")
    require(not re.search(r"−0\.03669|\+0\.13458|### Table S10b\. Rare-minus-common|"
                          r"### Table S11b\. Systematic symmetry|## S12\.1 Predictability",
                          main+"\n"+si), "known Article B numerical duplication")
    require(plan["no_biological_refit"] and plan["science_selector_unchanged"]
            and not plan["author_approval"] and not plan["ready_to_submit"], "author-only gates")
    return main, si


def build(archive, renderer, out):
    # Re-run the parent's portable aggregate checks before deriving the new edition.
    parent_verification = verify_parent(archive)
    _, files = read_archive(archive)
    plan = json.loads((SOURCE / "SEPARATION_PLAN.json").read_text())
    main, si = verify_text(files, plan)
    bundle = out / "PRSB_ARTICLE_A_SEPARATED_AUTHOR_EDITING_ONLY"
    blind = bundle / "BLINDED_WORKING"
    author = bundle / "AUTHOR_ONLY"
    work = out / "working"
    for p in (blind, author, work):
        p.mkdir(parents=True,exist_ok=False)
    excluded = set(plan["table_exclusions"])
    old_tables = {Path(n).name: b for n,b in files.items()
                  if n.startswith("BLINDED_WORKING/AGGREGATE_RESULTS/") and n.endswith(".csv")}
    require(len(old_tables) == 22 and excluded <= old_tables.keys(), "table roster")
    table_dir = blind / "AGGREGATE_RESULTS"
    table_dir.mkdir()
    receipt = []
    removed_rows = 0
    retained_rows = 0
    for name, data in sorted(old_tables.items()):
        rows = list(csv.DictReader(io.StringIO(data.decode())))
        if name in excluded:
            removed_rows += len(rows)
            disposition = "Article B repertoire" if name.startswith("Table_S11") else "mixed historical inventory"
            receipt.append({"old_name":name,"new_name":None,"rows":len(rows),"sha256":sha(data),
                            "disposition":disposition,"archive_preserved":True})
            continue
        new_name = renumber(name)
        (table_dir/new_name).write_bytes(data)
        retained_rows += len(rows)
        receipt.append({"old_name":name,"new_name":new_name,"rows":len(rows),"sha256":sha(data),
                        "disposition":"Article A retained"})
    require(len(list(table_dir.glob("*.csv"))) == 17 and retained_rows == 505 and removed_rows == 1786,
            "A/B table arithmetic")
    require(sum(r["rows"] for r in receipt if r["disposition"]=="Article B repertoire")==1720,
            "B rows")
    require(sum(r["rows"] for r in receipt if r["disposition"]=="mixed historical inventory")==66,
            "inventory rows")
    # Keep exact standalone figure bytes and acquisition roster.
    figure_count=0
    for n,b in files.items():
        if n.startswith(("BLINDED_WORKING/MAIN_FIGURES/","BLINDED_WORKING/SUPPLEMENTARY_FIGURES/")) and n.endswith(".pdf"):
            p=bundle/n
            p.parent.mkdir(exist_ok=True)
            p.write_bytes(b)
            figure_count+=1
        elif n=="BLINDED_WORKING/Table_GBIF_download_citations.csv":
            (bundle/n).write_bytes(b)
    require(figure_count==16,"all standalone figures preserved")
    captions=renumber(files["BLINDED_WORKING/FIGURE_CAPTIONS_REVIEW.md"].decode())
    (blind/"FIGURE_CAPTIONS_REVIEW.md").write_text(captions)
    plot=json.loads(files["BLINDED_WORKING/FIGURE_SOURCE_DATA.json"])
    require("S13d" in plot and "S11d" not in plot,"historical figure source key")
    plot["S11d"]=plot.pop("S13d")
    (blind/"FIGURE_SOURCE_DATA.json").write_text(json.dumps(plot,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    for name,content in ((MAIN,main),(SI,si)):
        (blind/name).write_text(content,encoding="utf-8")

    # Author-only provenance, excluding the removed numerical sections from the new publication surface.
    # Full original edit plan is stored in Git and the prior archive, not recopied into this bundle.
    compact_plan={k:v for k,v in plan.items() if k!="edits"}
    (author/"SEPARATION_RECEIPT.json").write_text(json.dumps(
        {"allocation":compact_plan,"table_disposition":receipt},indent=2,ensure_ascii=False)+"\n")
    (author/"PARENT_AGGREGATE_VERIFICATION.json").write_text(json.dumps(
        {k:v for k,v in parent_verification.items() if k not in ("population",)},indent=2,allow_nan=False)+"\n")
    shutil.copy2(SOURCE/"PUBLICATION_ALLOCATION.md", author/"PUBLICATION_ALLOCATION.md")
    r = ROOT / "submission/prsb_current"
    for name in ("AI_USE_AND_AUTHOR_VERIFICATION.md","DATA_ACCESS_GATE.md","DATA_CITATION_AUDIT_20261130.md",
                 "REFERENCE_METADATA_VERIFIED_20261130.json"):
        shutil.copy2(r/name,author/name)
    # Review decisions and source-access preflight are author-side material.
    # Preserve working-package links without exposing these notes in the
    # blinded manuscript/SI or changing the verified scientific selector.
    review_notes = (
        "AUTHOR_REVIEW_GATE.md",
        "TROPICAL_FLORAL_MECHANISM_AUTHOR_REVIEW_20261202.md",
        "MARSHALL_BEE_BRIDGE_AUTHOR_REVIEW_20261206.md",
        "SUBMISSION_PREFLIGHT_20261206.md",
    )
    for name in review_notes:
        shutil.copy2(SOURCE/name,author/name)
        require((author/name).read_bytes()==(SOURCE/name).read_bytes(),"author-only note bytes "+name)
        require(not any(blind.rglob(name)),"author-only note leak "+name)
    for name in review_notes[1:]:
        require(name in (author/"AUTHOR_REVIEW_GATE.md").read_text(),"missing author review link "+name)
    groups={}
    for part in re.split(r"(?=^## (?:Supplementary )?Figure (?:[1-6]|S(?:10|[1-9])) \|)",
                         captions,flags=re.MULTILINE):
        m=re.match(r"^## (?:Supplementary )?Figure ([1-6]|S(?:10|[1-9])) \|",part)
        if m:
            groups[m[1]]=part.strip()
    require(set(groups)==set("123456")|{"S3","S4","S8","S9","S10"},"figure caption roster")
    sys.path.insert(0,str(renderer/"scripts/submission"))
    import fitz
    from build_chapter1_geb_integrated_candidate import (
        BANNED,
        check_docx,
        convert_review_pdfs,
        raster_qa,
        save_blind_doc,
    )
    from present_chapter1_geb_comprehensive import restart_si_lists

    mains=[(str(i),blind/"MAIN_FIGURES"/f"Figure_{i}.pdf") for i in range(1,7)]
    supp=[(f"S{i}",blind/"SUPPLEMENTARY_FIGURES"/f"Figure_S{i}.pdf") for i in range(1,11)]
    require(all(p.is_file() for _,p in mains+supp),"figure paths")
    mdoc=blind/"Manuscript_PRSB_ARTICLE_A_AUTHOR_EDITING.docx"
    sdoc=blind/"Supporting_Information_PRSB_ARTICLE_A_AUTHOR_EDITING.docx"
    save_blind_doc(blind/MAIN,mdoc,"PRSB manuscript",mains,work,groups)
    save_blind_doc(blind/SI,sdoc,"PRSB supporting information",supp,work,groups)
    restart_si_lists(sdoc)
    convert_review_pdfs(blind)
    pages={}
    for doc in (mdoc,sdoc):
        check_docx(doc,True)
        pages[doc.stem]=raster_qa(doc.with_suffix(".pdf"),out/"PAGE_QA"/doc.stem,True)
    with fitz.open(mdoc.with_suffix(".pdf")) as pdf:
        t=" ".join(p.get_text() for p in pdf)
        for value in ("0.02463","0.02089","4.057","0.039","4.67","0.00663","0.09191","0.22031"):
            require(value in t,"retained main value "+value)
    with fitz.open(sdoc.with_suffix(".pdf")) as pdf:
        t=" ".join(p.get_text() for p in pdf)
        for value in ("S10.1","S11.5","S12.3","S13.3","Table_GBIF_download_citations.csv"):
            require(value in t,"retained SI section "+value)
    for p in blind.rglob("*"):
        if p.suffix in {".md",".csv",".json"}:
            require(not BANNED.search(p.read_text()),"blinding preflight "+p.name)
    flags=[{"document":k,"page":p["page"],"flags":p["flags"]}
           for k,v in pages.items() for p in v if p["flags"]]
    audit={"main_words":4704,"abstract_words":185,"references":34,"SI_words":9641,"appendices":13,
           "retained_empirical_tables":17,"retained_empirical_rows":505,"gbif_dois":103,
           "excluded_B_tables":3,"excluded_B_rows":1720,"excluded_mixed_inventory_rows":66,
           "all_16_figure_bytes_preserved":True,"S1_S8_preserved":True,"old_S12_3_body_preserved":True,
           "old_S13_prediction_body_preserved_except_numbering":True,
           "parent_archive_preserved":True,"new_empirical_fit":False,
           "original_raw_inputs_replayed":False,"author_proof_complete":False,"ready_to_submit":False,
           "pages":{k:len(v) for k,v in pages.items()},"page_flags":flags}
    (bundle/"README_DO_NOT_SUBMIT.txt").write_text(
        "Article A author-editing candidate only. Article B numerical results excluded from publication files. "
        "Original evidence archived, no new fit, rights clearance, author approval or permission to submit.\n")
    (bundle/"REVIEW_MANIFEST.json").write_text(json.dumps(
        {"audit":audit,"files":{str(p.relative_to(bundle)):{"bytes":p.stat().st_size,
        "sha256":sha(p.read_bytes())} for p in sorted(bundle.rglob("*")) if p.is_file()}},indent=2)+"\n")
    (out/"PAGE_QA"/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit,"pages":pages},indent=2)+"\n")
    target=out/"Chapter1_PRSB_ARTICLE_A_SEPARATED_AUTHOR_EDITING_ONLY.zip"
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():
                z.write(p,p.relative_to(bundle.parent))
    print("PRSB_ARTICLE_A_SEPARATION_RESULT "+json.dumps(audit,allow_nan=False),flush=True)
    require(not flags,"page flags")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--renderer",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    build(a.archive,a.renderer,a.out)
