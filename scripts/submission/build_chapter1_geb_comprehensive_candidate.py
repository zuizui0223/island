"""Separate comprehensive author-review render; no refit or submission promotion."""
import argparse
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import cairosvg
import fitz
from build_chapter1_geb_integrated_candidate import (
    BANNED,
    NEW_TABLES,
    ORIGINAL_TABLES,
    ROOT,
    P,
    R,
    _add_markdown,
    _setup_document,
    check_docx,
    configure,
    convert_review_pdfs,
    counts,
    legend_groups,
    raster_qa,
    read,
    render_geb,
    safe_pdf_copy,
    save_blind_doc,
    sha,
)
from present_chapter1_geb_comprehensive import present_legends, restart_si_lists


def build(out,commit):
    manuscript="MANUSCRIPT_BLINDED_REVIEW_COMPREHENSIVE_20261128.md"
    cover="COVER_LETTER_COMPREHENSIVE_20261128.md"
    version="Comprehensive"
    subprocess.run([sys.executable,str(P/"verify_review_package.py")],check=True)
    subprocess.run([sys.executable,str(R/"check_geb_candidate.py")],check=True)
    out.mkdir(parents=True,exist_ok=True)
    bundle=out/f"GEB_{version.upper()}_AUTHOR_REVIEW_ONLY";blind=bundle/"BLINDED_REVIEW";ident=bundle/"IDENTIFYING_ONLY";work=out/"working"
    for p in (blind,ident,work):p.mkdir(parents=True,exist_ok=True)
    main_fig=blind/"MAIN_FIGURES";supp_fig=blind/"SUPPLEMENTARY_FIGURES";tables=blind/"AGGREGATE_RESULTS"
    for p in (main_fig,supp_fig,tables):p.mkdir()
    g=render_geb(ROOT,work/"main")
    assert g["figure1_equal_area"] is True and g["scientific_refit"] is False
    manifest=json.loads(read(work/"main/FIGURE_MANIFEST.json"))
    assert len(manifest["figures"])==6
    mains=[]
    for i,r in enumerate(manifest["figures"],1):
        source = work / "main" / r["pdf"]
        if i == 2:
            source = work / "Figure_2_comprehensive_workflow.pdf"
            cairosvg.svg2pdf(url=str(R / "Figure_2_comprehensive_workflow.svg"), write_to=str(source))
        dst = main_fig / f"Figure_{i}.pdf"
        safe_pdf_copy(source, dst)
        mains.append((str(i), dst))
    supp=[]
    for i in range(1,8):
        paths=list((ROOT/"submission/chapter1_current/supplement/figures").glob(f"Figure_S{i}_*.pdf"))
        assert len(paths)==1
        dst=supp_fig/f"Figure_S{i}.pdf";safe_pdf_copy(paths[0],dst);supp.append((f"S{i}",dst))
    svg=read(R/"Figure_S8.svg");assert not BANNED.search(svg)
    cairosvg.svg2pdf(bytestring=svg.encode(),write_to=str(work/"S8_raw.pdf"))
    dst=supp_fig/"Figure_S8.pdf";safe_pdf_copy(work/"S8_raw.pdf",dst);supp.append(("S8",dst))
    legends = present_legends(legend_groups(read(R / "FIGURE_CAPTIONS_REVIEW.md")))
    main_doc=blind/f"Manuscript_GEB_{version}_REVIEW.docx"
    si_doc=blind/f"Supporting_Information_GEB_{version}_REVIEW.docx"
    save_blind_doc(R/manuscript,main_doc,"GEB manuscript",mains,work,legends)
    save_blind_doc(R/"SUPPLEMENTARY_INFORMATION_BLINDED_REVIEW_COMPREHENSIVE_20261128.md",si_doc,"GEB supporting information",supp,work,legends)
    restart_si_lists(si_doc)
    # Metadata placeholders remain segregated and are never inferred.
    for source,filename in [(R/cover,"Cover_Letter_UNAPPROVED.docx"),(ROOT/"submission/geb_current/TITLE_PAGE_IDENTIFYING_TEMPLATE.md","Title_Page_IDENTIFYING_INCOMPLETE.docx")]:
        d=configure(_setup_document("GEB author-only",source.name),"Author-only",False)
        _add_markdown(d,read(source));d.save(ident/filename)
    for name in (manuscript,"SUPPLEMENTARY_INFORMATION_BLINDED_REVIEW_COMPREHENSIVE_20261128.md"):
        shutil.copy2(R/name,blind/name)
    caption_order = ("1", "2", "3", "4", "5", "6", "S3", "S4", "S8")
    caption_text = "\n\n".join(legends[key] for key in caption_order)
    (blind / "FIGURE_CAPTIONS_REVIEW.md").write_text(caption_text + "\n", encoding="utf-8")
    for name in (cover,"README.md","EDITORIAL_ACCESS_INQUIRY_COMPREHENSIVE_UNSENT.md"):
        shutil.copy2(R/name,ident/name)
    for name in ("TITLE_PAGE_IDENTIFYING_TEMPLATE.md","DATA_CODE_AVAILABILITY.md","SUBMISSION_CHECKLIST_GEB.md"):
        shutil.copy2(ROOT/"submission/geb_current"/name,ident/name)
    for name in ORIGINAL_TABLES:shutil.copy2(ROOT/"submission/chapter1_current/supplement"/name,tables/name)
    for name in NEW_TABLES:shutil.copy2(P/"supplement"/name,tables/name)
    subprocess.run([sys.executable,str(R/"check_transport_candidate.py"),"--out",str(tables)],check=True)
    subprocess.run([sys.executable,str(R/"check_comprehensive_candidate.py"),"--out",str(tables)],check=True)
    subprocess.run([sys.executable,str(R/"check_s13_aggregates.py"),"--out",str(tables)],check=True)
    assert len(list(tables.glob("*.csv")))==22
    convert_review_pdfs(bundle)
    page_audit={}
    for docx in sorted(bundle.rglob("*.docx")):
        anon=docx.parent==blind;check_docx(docx,anon)
        pdf=docx.with_suffix(".pdf");assert pdf.is_file()
        page_audit[docx.stem]=raster_qa(pdf,out/"PAGE_QA"/docx.stem,anon)
    # Validate the actual rendered text includes the new result and SI.
    with fitz.open(main_doc.with_suffix(".pdf")) as d:
        t=" ".join(p.get_text() for p in d)
        for marker in ("0.02762","0.01967","0.02463","0.02089","0.000221","0.00397","0.00371","0.06981","0.06057","0.03669","0.02003","0.13458","0.01296"):assert marker in t,marker
    with fitz.open(si_doc.with_suffix(".pdf")) as d:
        text=" ".join(p.get_text() for p in d)
        for marker in ("S8.7","S8.8","S8.9","0.05087","0.01298","0.01066","S9.1","S10.2","S11.3","S12.4","S13.5","0.129073"):assert marker in text,marker
    # Only put anonymous aggregate derivatives in the reviewer-facing tree.
    for p in blind.rglob("*"):
        if p.suffix in {".md",".csv",".txt"} and p.is_file():assert not BANNED.search(read(p)),p.name
    flags=[{"document":k,"page":p["page"],"flags":p["flags"]} for k,a in page_audit.items() for p in a if p["flags"]]
    aw,bw=counts(read(R/manuscript))
    audit={"source_commit":commit,"review_version":version,"manuscript_source":manuscript,"manuscript_sha256":sha(R/manuscript),"cover_source":cover,"ready_to_submit":False,"raw_restricted_cells_exported":False,"original_science_selector_changed":False,"new_H4_fit":False,"figure1_equal_area":True,"main_figures":6,"supplementary_figures":8,"aggregate_tables":22,"s13_panel_counts":[60,120,30],"s13_aggregate_checks_passed":True,"historical_inventory_records":53,"later_families":13,"archived_repertoire_panels":[12,14,7],"full_historical_panel_verification":False,"transport_table_rows":20,"source_receipts_replayed":True,"abstract_words":aw,"body_words":bw,"page_counts":{k:len(v) for k,v in page_audit.items()},"page_flags":flags,"all_pages_rasterized":True,"human_all_page_visual_proof":False,"automated_anonymity_scan_passed":True}
    (out/"PAGE_QA"/"PAGE_AUDIT.json").write_text(json.dumps({"summary":audit,"pages":page_audit},indent=2)+"\n")
    shutil.copy2(P/"MORPHOLOGY_ADOPTION_TRANSPORT_20261128.md",ident/"MORPHOLOGY_ADOPTION_TRANSPORT_20261128.md")
    shutil.copy2(R/"COMPREHENSIVE_REVIEW_STATUS_20261128.md",ident/"COMPREHENSIVE_REVIEW_STATUS_20261128.md")
    shutil.copy2(R/"FD_MIGRATION_PUBLICATION_COVERAGE_20261128.md",ident/"FD_MIGRATION_PUBLICATION_COVERAGE_20261128.md")
    (bundle/"README_DO_NOT_SUBMIT.txt").write_text(f"GEB {version.lower()} candidate — author review only. Do not send or submit. Separate BLINDED_REVIEW and IDENTIFYING_ONLY. Rights, anonymous access, coauthor approvals, archive authorization and visual proof remain open. No raw restricted data included.\n")
    (bundle/"REVIEW_MANIFEST.json").write_text(json.dumps({"audit":audit,"files":{str(p.relative_to(bundle)):{"sha256":sha(p),"bytes":p.stat().st_size} for p in sorted(bundle.rglob("*")) if p.is_file()}},indent=2)+"\n")
    z=out/f"Chapter1_GEB_{version}_AUTHOR_REVIEW_ONLY.zip"
    with zipfile.ZipFile(z,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as a:
        for p in sorted(bundle.rglob("*")):
            if p.is_file():a.write(p,p.relative_to(bundle.parent))
    print("GEB_COMPREHENSIVE_RENDER_RESULT "+json.dumps(audit,allow_nan=False),flush=True)
    if flags:raise ValueError("Page structural preflight flags; candidate not verified")
    return audit

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",required=True,type=Path);p.add_argument("--commit",required=True)
    a=p.parse_args();build(a.out,a.commit)
