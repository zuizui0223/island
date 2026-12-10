"""Retrieve the published Williams et al. taxonomic reference, not occurrence data.

Only official open-access supplementary files; no access-control workarounds.
Retain the actual schema and stop if the accepted-name field is ambiguous.
"""
import hashlib
import io
import json
import re
import urllib.request
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parent
OUT=Path("taxonomy-preflight")
OUT.mkdir(exist_ok=True)
LIMIT=35_000_000
PMC="PMC13300377"
DOI="10.3390/insects17060540"

def get(url):
    req=urllib.request.Request(url,headers={"User-Agent":"Island Bombus taxonomic reference audit/1.0"})
    with urllib.request.urlopen(req,timeout=35) as res:
        raw=res.read(LIMIT+1)
    assert len(raw)<=LIMIT,"bounded download"
    return raw

# Identify exact article, licence, and supplementary names using OA full text.
xml=get("https://www.ebi.ac.uk/europepmc/webservices/rest/"+PMC+"/fullTextXML")
tree=ET.fromstring(xml)
assert any((el.text or "").strip().lower()==DOI for el in tree.findall(".//article-id"))
licences=[ET.tostring(el,encoding="unicode") for el in tree.findall(".//license")]
print("ARTICLE_LICENCE",json.dumps(licences),flush=True)
# JATS often puts the CC licence link on a nested ext-link, not the parent.
cc=any("https://creativecommons.org/licenses/by/4.0/" in s and "Creative Commons Attribution (CC BY)" in s for s in licences)
assert cc,"Require explicit CC BY licence"
supp=[]
for el in tree.findall(".//supplementary-material"):
    for item in el.iter():
        for k,v in item.attrib.items():
            if k.endswith("}href"):
                supp.append(v)
print("SUPPLEMENT_LINKS",json.dumps(supp),flush=True)
# Retrieve supplementary files through the official Europe PMC OA API.
raw=get("https://www.ebi.ac.uk/europepmc/webservices/rest/"+PMC+"/supplementaryFiles")
print("SUPPLEMENT_ZIP",len(raw),hashlib.sha256(raw).hexdigest(),flush=True)

def read_docx(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        t=ET.fromstring(z.read("word/document.xml"))
        ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
        return [[["".join(x.text or "" for x in c.findall(".//w:t",ns)).strip() for c in tr.findall("w:tc",ns)] for tr in tbl.findall("w:tr",ns)] for tbl in t.findall(".//w:tbl",ns)]

def read_xlsx(raw):
    import openpyxl
    book=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    return [[[str(v or "") for v in row] for row in sheet.iter_rows(values_only=True)] for sheet in book.worksheets]

with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert len(z.infolist())<500
    members=[m for m in z.infolist() if not m.is_dir()]
    print("SUPPLEMENT_ROSTER",json.dumps([(m.filename,m.file_size) for m in members]),flush=True)
    for m in members:
        name=Path(m.filename).name
        ext=Path(name).suffix.lower()
        if ext not in (".docx",".xlsx",".zip"):continue
        assert m.file_size<LIMIT
        data=z.read(m)
        if ext==".zip":
            with zipfile.ZipFile(io.BytesIO(data)) as inner:
                print("INNER_SUPPLEMENT_ROSTER",json.dumps([(k.filename,k.file_size) for k in inner.infolist()]),flush=True)
                assert name=="insects-17-00540-s001.zip" and len(data)==233442 and inner.testzip() is None
                (OUT/name).write_bytes(data)
                print("INNER_SUPPLEMENT_SHA256",hashlib.sha256(data).hexdigest(),flush=True)
                candidates=[(Path(k.filename).name,inner.read(k)) for k in inner.infolist() if not k.is_dir() and Path(k.filename).suffix.lower() in (".docx",".xlsx") and k.file_size<LIMIT]
        else:
            candidates=[(name,data)]
        for name,data in candidates:
            tabs=read_docx(data) if name.lower().endswith(".docx") else read_xlsx(data)
            for idx,table in enumerate(tabs):
                print("TABLE_SCHEMA",json.dumps({"file":name,"sha256":hashlib.sha256(data).hexdigest(),"table":idx,"rows":len(table),"first_rows":table[:5]},ensure_ascii=True),flush=True)
                if 285<=len(table)<=350:
                    # Only extract tabular values for local schema inspection.
                    # No automatic synonym or accepted-species mapping at this stage.
                    (OUT/(f"candidate_{idx}_{Path(name).stem}.json")).write_text(json.dumps(table,ensure_ascii=False)+"\n")
print("TAXONOMY_SCHEMA_PREFLIGHT_ONLY",flush=True)
