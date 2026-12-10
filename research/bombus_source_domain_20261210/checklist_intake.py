"""Bounded exact-version intake of BeeBDC country checklist file 60945823."""
import hashlib
import json
import urllib.request
from pathlib import Path

ARTICLE=21709757
FILE=60945823
LIMIT=100_000_000
BASE="https://api.figshare.com/v2"
OUT=Path("checklist-source")
OUT.mkdir(exist_ok=True)

def req(url):
    return urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Island Bombus country checklist audit/1.0","Accept":"application/json, */*"}),timeout=45)
def get(url):
    try:
        with req(url) as r:
            return json.load(r)
    except Exception as exc:
        print("METADATA_UNAVAILABLE",url,type(exc).__name__,str(exc)[:200],flush=True)
        return {}

current=get(f"{BASE}/articles/{ARTICLE}")
versions=get(f"{BASE}/articles/{ARTICLE}/versions")
assert isinstance(versions,list) and versions,"Cannot establish version history"
assert current.get("id")==ARTICLE
ordered=sorted({int(x["version"]) for x in versions},reverse=True)
assert 1<=len(ordered)<=40
exact=None
for version in ordered:
    info=get(f"{BASE}/articles/{ARTICLE}/versions/{version}")
    if info.get("id")!=ARTICLE or info.get("version")!=version:
        continue
    hit=[f for f in info.get("files",[]) if f.get("id")==FILE]
    if len(hit)==1:
        exact=info
        f=hit[0]
        break
assert exact is not None,"Exact file not found in version history"
doi=exact.get("doi")
assert doi and doi.lower().endswith(f".v{version}"),doi
dc=get("https://api.datacite.org/dois/"+doi).get("data",{}).get("attributes",{})
rights=dc.get("rightsList",[]) if str(dc.get("doi","")).lower()==doi.lower() else []
licence=exact.get("license") or {}
licences=[str(licence.get("url",""))]+[str(x.get("rightsUri","")) for x in rights]
allowed=any(("creativecommons.org/licenses/by/" in x or "creativecommons.org/publicdomain/zero/" in x) for x in licences)
meta={"article_id":ARTICLE,"file_id":FILE,"version":version,"doi":doi,"title":exact.get("title"),
      "published_date":exact.get("published_date"),"file":{"name":f.get("name"),"bytes":f.get("size"),"md5":f.get("computed_md5"),"download_url":f.get("download_url")},
      "figshare_licence":licence,"exact_datacite_rights":rights,"licence_gate":allowed}
print("CHECKLIST_METADATA",json.dumps(meta,ensure_ascii=True),flush=True)
assert allowed,"No verified explicit permissive exact-version licence"
size=int(f["size"])
assert 0<size<=LIMIT
expected=f.get("computed_md5") or f.get("supplied_md5")
assert isinstance(expected,str) and len(expected)==32
# The official documented file endpoint, not an unverified mutable latest filename.
url=f["download_url"]
assert url.startswith(("https://ndownloader.figshare.com/files/","https://api.figshare.com/v2/file/download/","https://open.flinders.edu.au/ndownloader/files/")) and url.rstrip("/").endswith(str(FILE)),url
with req(url) as res:
    raw=res.read(size+1)
assert len(raw)==size and hashlib.md5(raw).hexdigest()==expected
(OUT/"checklist.rds").write_bytes(raw)
meta["source_sha256"]=hashlib.sha256(raw).hexdigest()
meta["source_md5_verified"]=True
(OUT/"RECEIPT.json").write_text(json.dumps(meta,indent=2)+"\n")
print("CHECKLIST_DOWNLOAD_VERIFIED",json.dumps(meta,ensure_ascii=True),flush=True)
