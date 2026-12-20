"""Public-only source metadata preflight. No protected flora or occurrence data."""
import json
import urllib.request
from pathlib import Path

def read(url):
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"Island source-domain metadata audit","Accept":"application/json"})
        with urllib.request.urlopen(req,timeout=25) as resp:
            return json.load(resp)
    except Exception as exc:
        print("UNAVAILABLE",url,type(exc).__name__,str(exc)[:200],flush=True)
        return {}
rows=[]
for rid in (20525239,20525240):
    z=read(f"https://zenodo.org/api/records/{rid}")
    a=z.get("metadata",{})
    dc=read(f"https://api.datacite.org/dois/10.5281/zenodo.{rid}").get("data",{}).get("attributes",{})
    item={
      "requested_id":rid,"zenodo_id":z.get("id"),"doi":z.get("doi"),
      "conceptdoi":z.get("conceptdoi"),"title":a.get("title"),"version":a.get("version"),
      "publication_date":a.get("publication_date"),"access_right":a.get("access_right"),
      "license":a.get("license"),"datacite_doi":dc.get("doi"),"rights":dc.get("rightsList"),
      "datacite_titles":dc.get("titles"),"related_identifiers":dc.get("relatedIdentifiers"),
      "files":[{k:f.get(k) for k in ("key","size","checksum","type")} for f in z.get("files",[])],
      "description":str(a.get("description",""))[:6000]}
    print("SOURCE_METADATA",json.dumps(item,ensure_ascii=True),flush=True)
    rows.append(item)
print("PREFLIGHT_ONLY",json.dumps({"records_returned":sum(bool(x["zenodo_id"]) for x in rows),"raw_data_downloaded":False,"outcomes_opened":False}),flush=True)
Path("source_metadata.json").write_text(json.dumps(rows,indent=2)+"\n")

# Inspect only declared small documentation/script files; do not execute them.
import hashlib
exact=read("https://zenodo.org/api/records/20525240")
assert exact.get("doi")=="10.5281/zenodo.20525240"
assert exact.get("metadata",{}).get("license",{}).get("id")=="cc-by-4.0"
pins={"readme.txt":(2653,"5bc019789f321b6a94d8baad24f585c2"),"3_Bee_generate_PA_mat.r":(4536,"a0e6fa162bc89f983b5c278352661abb"),"4_Bee_bioregion_analysis_data_export.r":(14671,"9dd9d647685c8ce684b429dd650fcb8c"),"2_Bee_process_range_estimates.r":(4220,"59f70a206ed56a6e6e516ea50dc60ab2")}
files={f["key"]:f for f in exact["files"]}
for name,(size,md5) in pins.items():
    f=files[name]
    assert f["size"]==size and f["checksum"]=="md5:"+md5
    with urllib.request.urlopen(f["links"]["self"],timeout=40) as resp:
        raw=resp.read(size+1)
    assert len(raw)==size and hashlib.md5(raw).hexdigest()==md5
    decoded=raw.decode("utf-8-sig")
    print("DOC_START",name,hashlib.sha256(raw).hexdigest(),flush=True)
    if name=="readme.txt":
        print(decoded,flush=True)
    else:
        for line in decoded.splitlines():
            if any(x in line.lower() for x in ("read","write","save","load","\.rds","\.rdata","\.csv","\.gpkg","\.shp","\.tif","pa_mat","pa.mat","presence","taxon","species","native","introduced","exotic")):
                print(line,flush=True)
    print("DOC_END",name,flush=True)
