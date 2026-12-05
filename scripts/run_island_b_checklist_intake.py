"""Public checklist intake only. No protected island or taxon data are accessed.
Fetch official bulk objects, verify basic format and published MD5, report schema.
No status promotion or inference. No raw downloaded tables exported."""
from pathlib import Path
import argparse,csv,hashlib,io,json,zipfile,re
from collections import Counter
import pandas as pd
import openpyxl

SOURCES={
 "caribbean":dict(file="caribbean.xlsx",url="https://zenodo.org/records/16414460/files/Native%20trees.xlsx?download=1",provider="Bedair et al. 2026",doi="10.5281/zenodo.16414460",md5="74e6a8b811f4b21a54cd361708a1a467"),
 "hawaii":dict(file="hawaii.xlsx",url="https://editedimages.s3.us-east-1.amazonaws.com/Imadaetal.2025Hawaiianvascularplants.xlsx",provider="Bishop Museum, Imada et al. 2025",doi=None),
 "galapagos":dict(file="galapagos.csv",url="https://datazone.darwinfoundation.org/media/pdf/checklist/2018Jan10_Jaramillo-Diaz_et_al_Galapagos_Magnoliophyta_Checklist.csv",provider="Charles Darwin Foundation, 2018-01-10",license="CC BY-NC-SA 4.0 (website); archive-specific reuse still review")
}
def text(x):return str(x).strip() if x is not None else ""
def schema(name,p):
    b=p.read_bytes();assert 100<len(b)<100_000_000
    meta=dict(SOURCES[name],bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    if "md5" in meta:
        assert hashlib.md5(b).hexdigest()==meta["md5"]
        meta["provider_md5_verified"]=True
    if p.suffix==".xlsx":
        with zipfile.ZipFile(p) as z:assert z.testzip() is None and "xl/workbook.xml" in z.namelist()
        w=openpyxl.load_workbook(p,read_only=True,data_only=True)
        sheets=[]
        for sh in w:
            # Some provider workbooks omit the optional worksheet dimensions.
            if sh.max_row is None or sh.max_column is None:
                sh.calculate_dimension(force=True)
            # Report only candidate header rows, not biological data cells.
            top=list(sh.iter_rows(min_row=1,max_row=min(sh.max_row,8),values_only=True))
            candidates=[]
            for i,r in enumerate(top,1):
                v=[text(x) for x in r]
                signal=sum(bool(re.search(r'\b(species|taxon|scientific|family|genus|island|distribution|origin|status|native|endemic|name)\b',x,re.I)) for x in v)
                candidates.append((signal,-i,v))
            score,ni,cols=max(candidates,key=lambda t:(t[0],t[1]))
            d=dict(sheet=sh.title,rows=sh.max_row,columns=sh.max_column,header_candidate_row=-ni,header_candidate=cols if score>=2 else [],header_candidate_score=score)
            if score>=2:
                for j,c in enumerate(cols):
                    if re.fullmatch(r'(?i)(origin|status|origin status|taxon status|establishment means|nativity|native status|native|endemic|naturalized|introduced)',c):
                        cc=Counter(text(r[j]) if j<len(r) else "" for r in sh.iter_rows(min_row=-ni+1,values_only=True))
                        if len(cc)<=20:d.setdefault("candidate_status_vocabularies",{})[c]=dict(cc)
            sheets.append(d)
        meta["sheets"]=sheets;w.close()
    else:
        try:
            raw=b.decode("utf-8-sig",errors="strict");encoding="utf-8-sig"
        except UnicodeDecodeError:
            raw=b.decode("cp1252",errors="strict");encoding="cp1252"
        meta["encoding"]=encoding
        assert not raw.lstrip().lower().startswith(("<!doctype","<html"))
        dialect=csv.Sniffer().sniff(raw[:16000],delimiters=",;\t")
        d=pd.read_csv(io.StringIO(raw),sep=dialect.delimiter,dtype=str,keep_default_na=False)
        assert len(d)>0 and len(d.columns)>2
        meta.update(rows=len(d),columns=list(d.columns),delimiter=dialect.delimiter)
        for c in d.columns:
            if re.search(r'(?i)(origin|status|establishment|nativity)',str(c)):
                cc=d[c].value_counts().to_dict()
                if len(cc)<=20:meta.setdefault("candidate_status_vocabularies",{})[str(c)]={str(k):int(v) for k,v in cc.items()}
    meta["status"]="download_and_schema_verified_manual_scope_review_required"
    meta["no_origin_labels_promoted"]=True
    return meta
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",choices=SOURCES,required=True);p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    m=schema(a.source,a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(m,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
    print("Official public checklist received; schema receipt written; no protected join")
