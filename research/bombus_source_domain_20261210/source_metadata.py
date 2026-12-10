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
