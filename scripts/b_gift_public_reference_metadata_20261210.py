"""Transport only the public GIFT bibliographic/list metadata projection.

No focal IDs, species-level checklist, protected endpoint, private archive,
credentials, or original biological results are used. The complete public
metadata is retrieved without target IDs and joined only owner-locally.
This is not a redistribution license or provider approval.
"""
import argparse, hashlib, json, collections
from pathlib import Path
FIELDS={
 "lists":("list_ID","entity_ID","ref_ID","taxon_ID","type","subset","geo_entity","restricted"),
 "references":("ref_ID","ref_long","restricted"),
}
PRIOR={
 "lists":"7fc5cd6e1375c99a5ced62093247388d8fa2b5d091c2eec9235a1b6f7c386a33",
 "references":"98da2d6cdc5af8e2ea193bc56b01eec90d9acf707138bca6ba090cb14c4f9894",
}
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
 p=argparse.ArgumentParser()
 p.add_argument("--input",type=Path,required=True)
 p.add_argument("--output",type=Path,required=True)
 a=p.parse_args();a.output.mkdir(exist_ok=False)
 manifest={"gift_version_requested":"3.2","public_endpoints_only":True,
           "focal_ids_sent":False,"species_records_retrieved":False,
           "rights_cleared":False,"files":{}}
 for name,fields in FIELDS.items():
  raw=(a.input/(name+".json")).read_bytes()
  rows=json.loads(raw);assert isinstance(rows,list) and rows
  assert all(isinstance(row,dict) for row in rows)
  keys=set().union(*(row.keys() for row in rows))
  assert set(fields)<=keys, "public metadata missing required field"
  fields=fields+tuple(k for k in ("taxon_ID","ref_short") if k in keys and k not in fields)
  projection=[{k:row.get(k) for k in fields} for row in rows]
  b=(json.dumps(projection,ensure_ascii=False,separators=(",",":"))+"\n").encode()
  (a.output/(name+".json")).write_bytes(b)
  manifest["files"][name+".json"]={
   "rows":len(rows),"fields":list(fields),"public_endpoint":"https://gift.uni-goettingen.de/api/extended/index3.2.php?query="+name,
   "original_response_sha256":sha(raw),"prior_20261206_sha256":PRIOR[name],
   "prior_response_exact":sha(raw)==PRIOR[name],"sha256":sha(b),"bytes":len(b),
   "restriction_field_present":sum("restricted" in row for row in rows),
  }
 (a.output/"transport-manifest.json").write_text(json.dumps(manifest,sort_keys=True,indent=2)+"\n")
 print("GIFT_PUBLIC_METADATA_TRANSPORT "+json.dumps(manifest,sort_keys=True))
if __name__=="__main__":main()
