"""Public pre-existing GBIF archives only; streaming hash, never submit new downloads."""
import csv, pathlib, sys, hashlib, json, time, collections, concurrent.futures
import requests
from urllib.parse import quote
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
shard=int(sys.argv[2]); here=pathlib.Path(__file__).resolve().parent
rows=list(csv.DictReader((here/"gbif_archive_manifest.tsv").open(),delimiter="\t"))
assert len(rows)==103
# Fixed large archive in own shard, remaining greedily distributed by bytes.
buckets=[[],[],[],[]];totals=[0]*4
for i,row in enumerate(sorted(rows,key=lambda x:-int(x["size"]))):
 k=0 if i==0 else min(range(1,4),key=lambda k:totals[k]);buckets[k].append(row);totals[k]+=int(row["size"])
def one(row):
 key=row["key"]
 rec={"key":key,"doi":row["doi"],"expected_sha256":row["sha256"],"bytes":0,"exact_sha_match":False}
 try:
  url="https://api.gbif.org/v1/occurrence/download/request/"+quote(key,safe="")+".zip"
  with requests.get(url,stream=True,timeout=(20,120),headers={"User-Agent":"island-source-exact-replay/1.0 (academic reproducibility; zuizui0223/island)"}) as r:
   rec["http_status"]=r.status_code;r.raise_for_status()
   h=hashlib.sha256()
   for b in r.iter_content(2*1024*1024):
    if not b:continue
    h.update(b);rec["bytes"]+=len(b)
    if rec["bytes"]>int(row["size"])+10_000_000:raise ValueError("byte cap exceeded")
   rec["sha256"]=h.hexdigest();rec["exact_sha_match"]=rec["sha256"]==row["sha256"];rec["size_match"]=rec["bytes"]==int(row["size"])
 except Exception as e:rec["error"]=str(e)[:280]
 print("GBIF RECEIPT",json.dumps(rec),flush=True);return rec
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(one,buckets[shard]))
s={"shard":shard,"requested":len(results),"hash_matches":sum(r["exact_sha_match"] for r in results),"bytes":sum(r["bytes"] for r in results),"scope":"archive integrity only; island flora reconstruction not tested"}
(out/"gbif_receipts.json").write_text(json.dumps(results,indent=2)+"\n");(out/"gbif_summary.json").write_text(json.dumps(s,indent=2)+"\n");print("GBIF SHARD SUMMARY",json.dumps(s),flush=True)
