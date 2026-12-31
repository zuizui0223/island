"""Bounded normal public access to the European expert checklist.

Only aggregate feasibility. The workbook itself is not committed, uploaded, or
redistributed. Missing cells and source A are not biological absence.
"""
import collections as C
import hashlib
import io
import json
import re
import unicodedata
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import openpyxl

OUT=Path("european-preflight")
OUT.mkdir(exist_ok=True)
URL="https://resjournals.onlinelibrary.wiley.com/doi/suppl/10.1111/icad.12680/supinfo/icad12680-sup-0003-SupinfoS2.xlsx"
DOI="10.1111/icad.12680"
def retrieve(url,cap):
    req=urllib.request.Request(url,headers={"User-Agent":"Island academic checklist feasibility/1.0"})
    with urllib.request.urlopen(req,timeout=35) as f:
        data=f.read(cap+1)
        info={"status":f.status,"content_type":f.headers.get("Content-Type"),"url":f.geturl()}
    assert len(data)<=cap,"bounded download exceeded"
    return data,info
def norm(v):
    return " ".join(str(v or "").strip().casefold().split())
def header(v):
    return re.sub("[^a-z0-9]","",unicodedata.normalize("NFKD",norm(v)).encode("ascii","ignore").decode())
def main():
    result={"doi":DOI,"file_url":URL,"scope":"aggregate inspection only; no workbook redistribution; article CC BY-NC, separate supplement rights not verified","plant_outcomes_opened":False}
    try:
        raw,_=retrieve("https://api.crossref.org/works/"+DOI,2_000_000)
        meta=json.loads(raw)["message"]
        assert meta["DOI"].lower()==DOI
        result["article_title"]=meta.get("title")
        result["article_licence_metadata"]=meta.get("license")
    except Exception as e:
        result["article_metadata_error"]=type(e).__name__+": "+str(e)[:150]
    try:
        raw,info=retrieve(URL,5_000_000)
        result["http"]=info
        assert zipfile.is_zipfile(io.BytesIO(raw)),"not an XLSX ZIP"
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            assert "[Content_Types].xml" in z.namelist() and "xl/workbook.xml" in z.namelist()
            assert sum(x.file_size for x in z.infolist())<=70_000_000
            assert z.testzip() is None
        result["bytes"]=len(raw)
        result["sha256"]=hashlib.sha256(raw).hexdigest()
        book=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True,keep_links=False)
        sheets=[]
        # Print metadata and header cells only, no taxon-by-place records.
        for sheet in book:
            if (sheet.max_row or 0)>5000 or (sheet.max_column or 0)>300:
                raise ValueError("unexpected worksheet dimensions")
            dimensions={"sheet":sheet.title,"rows":sheet.max_row,"columns":sheet.max_column}
            vals=list(sheet.iter_rows(values_only=True))
            # Locate candidate taxonomic and geographical matrix headers.
            heads=[]
            for i,row in enumerate(vals[:12],1):
                normalized=[header(x) for x in row]
                hit=sum(any(t in x for t in ("mainland","corsica","azores","sardegna","sardinia","canary","balearic","crete","aland","aegean","madeira","sicily")) for x in normalized)
                if hit>=3:
                    heads.append({"row":i,"headers":[str(v) for v in row if v is not None]})
            dimensions["candidate_headers"]=heads
            dimensions["bombus_binomial_cell_count"]=sum(bool(re.fullmatch(r"bombus [a-z-]+",norm(v))) for row in vals for v in row if isinstance(v,str))
            dimensions["source_state_cell_counts"]=dict(C.Counter(norm(v) for row in vals for v in row if norm(v) in ("p","a","re","pe","nn")))
            sheets.append(dimensions)
        result["sheets"]=sheets
        result["status"]="workbook_schema_observed"
        result["decision"]="Exact matrix headers and row identity must be reviewed before the fixed pair comparison; no inferred origin or absence."
    except Exception as e:
        result["status"]="workbook_unavailable_or_schema_unresolved"
        result["error"]=type(e).__name__+": "+str(e)[:250]
        result["decision"]="No source rows obtained or certified; do not construct biological negatives from this."
    print("EUROPEAN_PREFLIGHT",json.dumps(result,ensure_ascii=True),flush=True)
    (OUT/"SUMMARY.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
if __name__=="__main__":
    main()
