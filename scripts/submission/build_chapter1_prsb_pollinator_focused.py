"""Build the alternative Article A author-review package; no biological fits."""
from __future__ import annotations

import argparse
import csv
import io
import hashlib
import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "submission/prsb_current/article_a_pollinator_reassembly"
QA = ROOT / "research/chapter1_fd_integration_20261125/review_qa"
sys.path.insert(0, str(QA))
from verify_article_a_review_archive import INNER, OUTER, members, verify

# Exact existing anonymous panel aggregates remain in island. The companion
# records the Article B allocation without granting release permissions.
MOVED = {
    "Table_S11d_joint_prediction_all_panels.csv": {
        "rows": 120,
        "sha": "d555269f572e065eeb51a5e87550da310dfb3b484d5090cb5bba015937694516"
    },
    "Table_S11e_external_prediction_all_panels.csv": {
        "rows": 30,
        "sha": "ecf7e8cb2e11e7e65d02d03ed80a35326bf8d188a04c55616efff5eb5492781b"
    }
}
PREDICTION_PREFIX = "BLINDED_WORKING/AGGREGATE_RESULTS/"
MOVED_PATHS = {PREDICTION_PREFIX + name for name in MOVED}
FOCUSED_MAIN = "MANUSCRIPT_POLLINATOR_FOCUSED_20261207.md"
FOCUSED_SI = "SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261207.md"


def sha(b):
    return hashlib.sha256(b).hexdigest()

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def archive_files(archive):
    raw = archive.read_bytes()
    if sha(raw) == OUTER:
        raw = next(iter(members(raw).values()))
    require(sha(raw) == INNER, "pinned inner archive")
    return {k.split("/", 1)[1]: v for k, v in members(raw).items()}

def build(archive, renderer, out):
    parent = verify(archive)
    f = archive_files(archive)
    bundle = out / "PRSB_ARTICLE_A_FOCUSED_AUTHOR_REVIEW_ONLY"
    blind = bundle / "BLINDED_WORKING"
    author = bundle / "AUTHOR_ONLY"
    work = out / "working"
    for p in (blind, author, work):
        p.mkdir(parents=True, exist_ok=False)
    for n, b in f.items():
        if n in MOVED_PATHS:
            continue
        if n.startswith(("BLINDED_WORKING/AGGREGATE_RESULTS/", "BLINDED_WORKING/SUPPLEMENTARY_FIGURES/", "AUTHOR_ONLY/")) or n == "BLINDED_WORKING/Table_GBIF_download_citations.csv":
            p = bundle / n
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b)
    for n in ("README.md", "EDITORIAL_SOURCE_VERIFICATION_20261206.md", "THEORY_AND_PRIOR_ART_AUDIT_20261206.md", "EVIDENCE_CHAIN_AND_STOP_RULE_20261206.md", "PUBLICATION_REALLOCATION_20261207.md"):
        shutil.copy2(SOURCE / n, author / n)
    (author / "PARENT_VERIFICATION.json").write_text(json.dumps(parent, indent=2, ensure_ascii=False) + "\n")
    main = SOURCE / FOCUSED_MAIN
    si = SOURCE / FOCUSED_SI
    for p in (main, si):
        shutil.copy2(p, blind / p.name)
    shutil.copy2(SOURCE / "H4_MATCHED_LINK_PANELS.json", blind / "H4_MATCHED_LINK_PANELS.json")
    panels = json.loads((blind / "H4_MATCHED_LINK_PANELS.json").read_text())
    require(len(panels["panels"]) == 28 and len(panels["matched_geography_without_plant_filter"]) == 6, "panel roster")
    require(sum(p["status"] == "fit" for p in panels["panels"]) == 26, "fit roster")
    text = main.read_text()
    abstract = text.split("## Abstract\n",1)[1].split("**Keywords:**",1)[0]
    body = text.split("## Introduction",1)[1].split("## References",1)[0]
    refs = list(dict.fromkeys(int(v) for m in re.finditer(r"\[(\d+(?:\s*,\s*\d+)*)\]",body) for v in m[1].split(",")))
    require(refs == list(range(1,36)), "reference order")
    require(len(abstract.split()) <= 200, "abstract limit")
    require(re.findall(r"^# Appendix S(\d+)\.",si.read_text(),re.MULTILINE) == [str(i) for i in range(1,16)], "appendix roster")
    require("H3a" in text and "H3b" in text and "H4: matched pollinator-side" in text, "hypothesis map")
    mf = blind / "MAIN_FIGURES"
    sf = blind / "SUPPLEMENTARY_FIGURES"
    mf.mkdir()
    for i in range(1,5):
        (mf / f"Figure_{i}.pdf").write_bytes(f[f"BLINDED_WORKING/MAIN_FIGURES/Figure_{i}.pdf"])
    (mf / "Figure_5.pdf").write_bytes(f["BLINDED_WORKING/MAIN_FIGURES/Figure_6.pdf"])
    shutil.copy2(SOURCE / "FIGURE_6_POLLINATOR.svg", mf / "Figure_6.svg")
    import cairosvg
    import fitz
    cairosvg.svg2pdf(url=str(mf/"Figure_6.svg"),write_to=str(work/"figure6.pdf"))
    with fitz.open(work/"figure6.pdf") as doc, fitz.open() as outfig:
        require(len(doc) == 1, "figure 6 page")
        outfig.insert_pdf(doc,links=False,annots=False)
        outfig.set_metadata({"author":"Anonymous","creator":"Figure renderer","title":"Figure 6"})
        outfig.save(mf/"Figure_6.pdf",garbage=4,deflate=True)
    # Preserve retained tables and figures byte-for-byte.
    for n,b in f.items():
        if n in MOVED_PATHS:
            continue
        if n.startswith(("BLINDED_WORKING/AGGREGATE_RESULTS/", "BLINDED_WORKING/SUPPLEMENTARY_FIGURES/")) or n == "BLINDED_WORKING/Table_GBIF_download_citations.csv":
            require((bundle/n).read_bytes()==b,"retained aggregate/figure bytes "+n)
    require(len(list(mf.glob("*.pdf")))==6 and len(list(sf.glob("*.pdf")))==10,"figure roster")
    captions = f["BLINDED_WORKING/FIGURE_CAPTIONS_REVIEW.md"].decode()
    # Map pinned PR377 citation groups to the alternate bibliography.
    def parent_cites(match):
        ns = [int(v.strip()) for v in match[1].split(",")]
        require(all(1 <= n <= 34 for n in ns), "parent caption citation")
        require(not any(23 <= n <= 25 for n in ns), "transferred reference in retained caption")
        return "[" + ",".join(str(n if n <= 8 else n + 2 if n <= 22 else n + 1) for n in ns) + "]"
    groups = {}
    for part in re.split(r"(?=^## (?:Supplementary )?Figure (?:[1-6]|S(?:10|[1-9])) \|)",captions,flags=re.MULTILINE):
        match=re.match(r"^## (?:Supplementary )?Figure ([1-6]|S(?:10|[1-9])) \|",part)
        if match:
            groups[match[1]]=part.strip()
    require(set(groups)==set("123456")|{"S3","S4","S8","S9","S10"},"parent caption roster")
    groups.pop("5")
    groups={k:re.sub(r"\[(\d+(?:\s*,\s*\d+)*)\]", parent_cites, v) for k,v in groups.items()}
    old6=groups.pop("6")
    def legacy_labels(t):
        return re.sub(r"\bH4\b","H3b",re.sub(r"\bH3\b","H3a",t))
    groups={k:legacy_labels(v) for k,v in groups.items()}
    groups["5"]=legacy_labels(re.sub(r"^## Figure 6 \|","## Figure 5 |",old6))
    groups["S10"]+="\n\nLegacy numbering in the unchanged diagram: its H3 and H4 correspond to current H3a and H3b; the new pollinator comparison is Figure 6."
    groups["6"]=(
        "## Figure 6 | Matched bee richness and floral depth\n\n"
        "(A) Native bee richness and isolation on identical depth cohorts; distance is standardised within cohort. "
        "(B) Shallow/open-tube prevalence against log10(native bee richness + 1), conditional on distance, area, climate and effort, before and after assemblage self-compatibility adjustment (SC). "
        "(C) Marginal and bee-adjusted distance–depth slopes; nominal P values. "
        "(D) Descriptive northern genus-reference composition, species loading and residual. Intervals are pointwise spatial-cluster 95% intervals; "
        "no inferential intervals on the additive components. Holm families are the original two-test upstream, 14-test endpoint and eight-test SC-conditioned families. "
        "Direct regional contrasts unsupported; no mediated effect or measured service. Retrospective comparison."
    )
    cap_order=[str(i) for i in range(1,7)]+[f"S{i}" for i in range(1,11)]
    (blind/"FIGURE_CAPTIONS_REVIEW.md").write_text("\n\n".join(groups[k] for k in cap_order if k in groups)+"\n")
    # Original plot JSON is provenance; preserve its original identifiers rather than pretending re-rendering.
    (author/"PARENT_FIGURE_SOURCE_DATA.json").write_bytes(f["BLINDED_WORKING/FIGURE_SOURCE_DATA.json"])
    sys.path.insert(0,str(renderer/"scripts/submission"))
    from build_chapter1_geb_integrated_candidate import (
        BANNED,
        check_docx,
        convert_review_pdfs,
        raster_qa,
        save_blind_doc,
    )
    from present_chapter1_geb_comprehensive import restart_si_lists
    for p in blind.rglob("*"):
        if p.suffix in {".md",".csv",".json",".svg"}:
            require(not BANNED.search(p.read_text()),"identity token "+p.name)
    mainfigs=[(str(i),mf/f"Figure_{i}.pdf") for i in range(1,7)]
    suppfigs=[(f"S{i}",sf/f"Figure_S{i}.pdf") for i in range(1,11)]
    mdoc=blind/"Manuscript_PRSB_ARTICLE_A_FOCUSED_AUTHOR_REVIEW.docx"
    sdoc=blind/"Supporting_Information_PRSB_ARTICLE_A_FOCUSED_AUTHOR_REVIEW.docx"
    save_blind_doc(blind/main.name,mdoc,"PRSB manuscript",mainfigs,work,groups)
    save_blind_doc(blind/si.name,sdoc,"PRSB supporting information",suppfigs,work,groups)
    restart_si_lists(sdoc)
    convert_review_pdfs(blind)
    pages={}
    for p in (mdoc,sdoc):
        check_docx(p,True)
        pages[p.stem]=raster_qa(p.with_suffix(".pdf"),out/"PAGE_QA"/p.stem,True)
    # Render standalone new figure too, for separate author visual proof.
    with fitz.open(mf/"Figure_6.pdf") as fig:
        fig[0].get_pixmap(matrix=fitz.Matrix(2,2),alpha=False).save(out/"PAGE_QA"/"Figure_6.png")
        ft=fig[0].get_text()
        require(all(x in ft for x in ("Holm","Tropical","Genus","Residual")),"figure text")
    with fitz.open(mdoc.with_suffix(".pdf")) as doc:
        t=" ".join(p.get_text() for p in doc)
        for val in ("0.09191","0.22031","0.02463","0.02089","0.047819","0.044626","0.163814"):
            require(val in t,"main number "+val)
    flags=[{"doc":k,"page":p["page"],"flags":p["flags"]} for k,v in pages.items() for p in v if p["flags"]]
    audit={"main_words":len(body.split()),"abstract_words":len(abstract.split()),"references":35,"appendices":15,
           "retained_empirical_tables":15,"retained_empirical_rows":355,"moved_panel_tables":2,"moved_panel_rows":150,"matched_link_slots":28,"prefilter_slots":6,
           "main_figure_pdfs":6,"supplementary_figure_pdfs":10,"retained_parent_aggregate_bytes_preserved":True,
           "pages":{k:len(v) for k,v in pages.items()},"page_flags":flags,"new_fit":False,
           "human_visual_proof":False,"rights_cleared":False,"ready_to_submit":False}
    require(all(not (bundle / n).exists() for n in MOVED_PATHS), "prediction tables excluded")
    require(not (sf / "Figure_S11.pdf").exists(), "prediction figure excluded")
    (bundle/"README_DO_NOT_SUBMIT.txt").write_text("Alternative author-review package. No submission approval or complete reviewer access. Human scientific and visual proof pending.\n")
    (bundle/"REVIEW_MANIFEST.json").write_text(json.dumps({"audit":audit,"files":{str(p.relative_to(bundle)):{"bytes":p.stat().st_size,"sha256":sha(p.read_bytes())} for p in sorted(bundle.rglob("*")) if p.is_file()}},indent=2)+"\n")
    (out/"PAGE_QA"/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit,"pages":pages},indent=2)+"\n")
    target=out/"Chapter1_PRSB_ARTICLE_A_FOCUSED_AUTHOR_REVIEW_ONLY.zip"
    with zipfile.ZipFile(target,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():
                z.write(p,p.relative_to(bundle.parent))
    companion = out / "B_PREDICTION_AGGREGATES_AUTHOR_ONLY.zip"
    companion_files = {}
    for name, spec in MOVED.items():
        raw = f[PREDICTION_PREFIX + name]
        rows = list(csv.reader(io.StringIO(raw.decode("utf-8-sig"))))
        require(sha(raw) == spec["sha"] and len(rows) - 1 == spec["rows"], "moved table " + name)
        require(all(len(row) == len(rows[0]) for row in rows[1:]), "moved schema " + name)
        companion_files[name] = raw
    companion_files["Former_A_Figure_5.pdf"] = f["BLINDED_WORKING/MAIN_FIGURES/Figure_5.pdf"]
    companion_files["README.txt"] = (
        "Existing aggregate-only evidence, Article B publication allocation. "
        "Source island parent run 47579752353, artifact 15957901264. "
        "Stored within island; no cross-repository permissions, raw-input release, "
        "new fit or submission approval. External nested semantics incomplete.\n"
    ).encode()
    companion_files["MANIFEST.json"] = (json.dumps({
        "parent_inner_sha256": INNER, "moved_panel_rows": 150,
        "files": {k: {"bytes": len(v), "sha256": sha(v)} for k,v in sorted(companion_files.items())},
        "cross_repo_release_approved": False, "new_fit": False,
    }, indent=2) + "\n").encode()
    with zipfile.ZipFile(companion, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for name, raw in sorted(companion_files.items()):
            z.writestr(name, raw)
    require(members(companion.read_bytes()) == companion_files, "companion exact readback")
    print("ARTICLE_A_FOCUSED_REVIEW_RESULT "+json.dumps(audit),flush=True)
    require(not flags,"automated page flags")

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("archive","renderer","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    build(a.archive,a.renderer,a.out)
