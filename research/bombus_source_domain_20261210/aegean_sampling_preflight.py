"""Lazaro et al. 2021 Aegean standardized field survey: public-data schema gate.

Do not treat 41 sites as 41 islands or any missing Bombus row as island absence.
Read official dataset metadata/files only; no access-control workaround.
"""
import collections as C
import hashlib
import io
import json
import re
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import openpyxl
OUT=Path("aegean-preflight")
OUT.mkdir(exist_ok=True)
DOI="10.5061/dryad.ns1rn8psn"
BASE="https://datadryad.org"
LIMIT=5_000_000
def read(url,cap=LIMIT):
    req=urllib.request.Request(url,headers={"User-Agent":"Island academic source feasibility/1.0"})
    with urllib.request.urlopen(req,timeout=35) as f:
        raw=f.read(cap+1)
    assert len(raw)<=cap,"response exceeded cap"
    return raw
def meta(url):return json.loads(read(url))
def url(href):
    u=urllib.parse.urljoin(BASE,href)
    assert urllib.parse.urlparse(u).hostname=="datadryad.org","unexpected host"
    return u
def norm(v):return " ".join(str(v or "").strip().casefold().split())
result={"doi":DOI,"published_design":{"sites":41,"islands":13},"plant_outcomes_opened":False}
try:
    dc=meta("https://api.datacite.org/dois/"+DOI)["data"]["attributes"]
    assert dc["doi"].lower()==DOI
    result["datacite"]={k:dc.get(k) for k in ("doi","titles","publicationYear","rightsList","version","dates")}
    rights=dc.get("rightsList",[])
    cc0=any("creativecommons.org/publicdomain/zero/" in str(r.get("rightsUri","")) or str(r.get("rightsIdentifier","")).casefold()=="cc0-1.0" for r in rights)
    ds=meta(BASE+"/api/v2/datasets/"+urllib.parse.quote("doi:"+DOI,safe=""))
    assert str(ds.get("identifier","")).lower() in (DOI,"doi:"+DOI)
    result["dataset_id"]=ds.get("id")
    result["dataset_title"]=ds.get("title")
    result["license"]=ds.get("license")
    # Exact CC0 evidence in deposit metadata or the version's declared licence.
    cc0=cc0 or str(ds.get("license","")).casefold() in ("cc0","cc0-1.0","https://creativecommons.org/publicdomain/zero/1.0/")
    assert cc0,"explicit permissive licence not resolved"
    link=ds.get("_links",{}).get("stash:version",{}).get("href")
    assert link,"No exact version endpoint"
    v=meta(url(link))
    result["version"]={k:v.get(k) for k in ("versionNumber","versionStatus","publicationDate","id","identifier")}
    fpath=v.get("_links",{}).get("stash:files",{}).get("href")
    assert fpath,"No exact files link"
    fs=meta(url(fpath))
    files=fs.get("_embedded",{}).get("stash:files",[])
    result["file_roster"]=[{k:f.get(k) for k in ("path","size","digest","digestType","mimeType")} for f in files]
    targets=[f for f in files if Path(str(f.get("path",""))).name=="Data_Dryad.xlsx"]
    assert len(targets)==1,"exact named workbook not found"
    f=targets[0]
    n=int(f["size"])
    assert 0<n<=LIMIT
    link=f.get("_links",{}).get("stash:download",{}).get("href")
    assert link,"no official file download link"
    raw=read(url(link),n)
    assert len(raw)==n
    algo=str(f.get("digestType","")).casefold().replace("-","")
    if algo in ("md5","sha1","sha256") and f.get("digest"):
        assert hashlib.new(algo,raw).hexdigest().lower()==str(f["digest"]).lower()
        result["declared_digest_verified"]=True
    else:
        result["declared_digest_verified"]=False
    assert zipfile.is_zipfile(io.BytesIO(raw))
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert "xl/workbook.xml" in z.namelist() and sum(x.file_size for x in z.infolist())<40_000_000
        assert z.testzip() is None
    result["workbook_sha256"]=hashlib.sha256(raw).hexdigest()
    book=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True,keep_links=False)
    sheets=[]
    for ws in book:
        assert (ws.max_row or 0)<50000 and (ws.max_column or 0)<1000
        rows=list(ws.iter_rows(values_only=True))
        hit=sum("bombus" in norm(v) for row in rows for v in row if isinstance(v,str))
        heads=[]
        for row in rows[:5]:
            heads.append([str(v)[:120] for v in row[:25] if v is not None])
        sheets.append({"sheet":ws.title,"rows":ws.max_row,"columns":ws.max_column,"header_preview":heads,"bombus_containing_cells":hit})
    result["sheets"]=sheets
    result["status"]="schema_observed"
    result["decision"]="Verify field and sampling semantics before using species-by-site values; not island-wide absence."
except Exception as e:
    result["status"]="source_unavailable_or_unresolved"
    result["error"]=type(e).__name__+": "+str(e)[:300]
    if hasattr(e,"url"):
        u=urllib.parse.urlsplit(e.url)
        result["failed_endpoint"]=u.scheme+"://"+u.netloc+u.path
    result["decision"]="No biological inference or absence assignment."
print("AEGEAN_PREFLIGHT",json.dumps(result,ensure_ascii=True),flush=True)
(OUT/"SUMMARY.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
