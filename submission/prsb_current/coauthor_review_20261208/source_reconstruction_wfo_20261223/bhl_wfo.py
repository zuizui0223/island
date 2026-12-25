"""Exact public BHL OCR retrieval and treatment extraction. No raw text emitted."""
import csv,gzip,hashlib,collections,concurrent.futures,pathlib,sys,json,re
import xml.etree.ElementTree as ET
from urllib.parse import quote
import requests
from segment import segments,tests
from taxonomy import load
from syn_segments import segments_wfo,tests as syn_tests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
here=pathlib.Path(__file__).resolve().parent
BASE="https://bhl-open-data.s3.us-east-2.amazonaws.com/"
with gzip.open(sys.argv[2],"rt") as f: known={x["name_sha256"] for x in csv.DictReader(f,delimiter="\t")}
assert len(known)>250000
tests();syn_tests()
mapping,ambiguous,wfo=load(out)
(out/"_DwC_backbone_R.zip").unlink()
def get_one(r):
    page,item=int(r["page_id"]),int(r["item_id"])
    rec={"page_id":page,"item_id":item,"status":"unresolved","ocr_sha256":None,"n_candidates":0}
    group=f"item-{item:06d}"; prefix=f"ocr/{group}/{group}-{page:08d}-"
    try:
        # List only the exact public page prefix: real sequence suffix varies.
        q=requests.get(BASE,params={"list-type":"2","prefix":prefix,"max-keys":5},timeout=(8,18))
        if q.status_code!=200:rec["status"]=f"list_http_{q.status_code}";return rec,[]
        root=ET.fromstring(q.content)
        keys=[i.text for i in root.findall(".//{*}Contents/{*}Key") if i.text and i.text.endswith(".txt")]
        if len(keys)!=1:rec["status"]="no_item_ocr" if not keys else "ambiguous_item_ocr";return rec,[]
        q=requests.get(BASE+quote(keys[0],safe="/"),timeout=(8,18));rec["status"]=f"get_http_{q.status_code}"
        if q.status_code!=200:return rec,[]
        raw=q.content
        if not raw.strip() or len(raw)>2_000_000:rec["status"]="empty_or_oversize";return rec,[]
        rec.update(status="ocr_retrieved",key=keys[0],ocr_sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))
        cand,counts=segments_wfo(raw.decode("utf-8",errors="replace"),known,mapping,ambiguous);rec.update(n_candidates=len(cand),boundary_counts=counts)
        return rec,[(page,*a) for a in cand]
    except (requests.RequestException,ET.ParseError) as e:rec["status"]=type(e).__name__;return rec,[]

rows=list(csv.DictReader((here/"bhl_public_domain_sample.tsv").open(),delimiter="\t"))
assert len(rows)==512 and all("public domain" in r["copyright_status"].lower() or "not_in_copyright"==r["copyright_status"].lower() or r["copyright_status"].lower().startswith("not in copyright.") for r in rows)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool: result=list(pool.map(get_one,rows))
receipts=[r for r,c in result];candidates=[x for r,c in result for x in c]
(out/"bhl_treatment_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
with (out/"bhl_treatment_candidates.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["page_id","name_sha256","trait_name","candidate_state","heading_type"]);w.writerows(candidates)
counts=collections.Counter()
for r in receipts:counts.update(r.get("boundary_counts",{}))
s={"sample":len(rows),"statuses":dict(collections.Counter(x["status"] for x in receipts)),"pages_with_candidates":sum(x["n_candidates"]>0 for x in receipts),"candidates_by_trait":dict(collections.Counter(x[2] for x in candidates)),"boundaries":dict(counts),"canonical_traits_reconstructed":False}
(out/"bhl_treatment_summary.json").write_text(json.dumps(s,indent=2)+"\n");print("BHL TREATMENT SUMMARY",json.dumps(s),flush=True)
