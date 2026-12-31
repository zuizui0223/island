"""Paired baseline/WFO extraction on development and title-disjoint holdout pages."""
import csv,gzip,hashlib,collections,concurrent.futures,pathlib,sys,json
import xml.etree.ElementTree as ET
from urllib.parse import quote
import requests
from segment import segments,tests
from syn_segments import segments_wfo,tests as syn_tests
from taxonomy import load
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
here=pathlib.Path(__file__).resolve().parent
BASE="https://bhl-open-data.s3.us-east-2.amazonaws.com/"
with gzip.open(sys.argv[2],"rt") as f: known={x["name_sha256"] for x in csv.DictReader(f,delimiter="\t")}
assert len(known)>250000
tests();syn_tests()
mapping,ambiguous,wfo=load(out)
def get_one(r):
    page,item=int(r["page_id"]),int(r["item_id"])
    rec={"page_id":page,"item_id":item,"status":"unresolved","ocr_sha256":None}
    group=f"item-{item:06d}";prefix=f"ocr/{group}/{group}-{page:08d}-"
    try:
        q=requests.get(BASE,params={"list-type":"2","prefix":prefix,"max-keys":5},timeout=(8,25))
        if q.status_code!=200:rec["status"]=f"list_http_{q.status_code}";return rec,[],[]
        keys=[i.text for i in ET.fromstring(q.content).findall(".//{*}Contents/{*}Key") if i.text and i.text.endswith(".txt")]
        if len(keys)!=1:rec["status"]="no_item_ocr" if not keys else "ambiguous_item_ocr";return rec,[],[]
        q=requests.get(BASE+quote(keys[0],safe="/"),timeout=(8,25));rec["status"]=f"get_http_{q.status_code}"
        if q.status_code!=200:return rec,[],[]
        raw=q.content
        if not raw.strip() or len(raw)>2_000_000:rec["status"]="empty_or_oversize";return rec,[],[]
        rec.update(status="ocr_retrieved",key=keys[0],ocr_sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw))
        txt=raw.decode("utf-8",errors="replace")
        a,ac=segments(txt,known);b,bc=segments_wfo(txt,known,mapping,ambiguous)
        rec.update(baseline_n=len(a),wfo_n=len(b),baseline_boundaries=ac,wfo_boundaries=bc)
        return rec,[(page,*x) for x in a],[(page,*x) for x in b]
    except (requests.RequestException,ET.ParseError) as e:rec["status"]=type(e).__name__;return rec,[],[]
prev=json.load(open(sys.argv[3]))
old_hash={r["page_id"]:r["ocr_sha256"] for r in prev}
for cohort,fn in [("development","bhl_public_domain_sample.tsv"),("holdout","bhl_holdout.tsv")]:
    rows=list(csv.DictReader((here/fn).open(),delimiter="\t"))
    assert len(rows)==512 and all("public domain" in r["copyright_status"].lower() or "not_in_copyright"==r["copyright_status"].lower() or r["copyright_status"].lower().startswith("not in copyright.") for r in rows)
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool: result=list(pool.map(get_one,rows))
    receipts=[r for r,a,b in result]
    if cohort=="development":
        assert {r["page_id"] for r in receipts}==set(old_hash)
        assert all(not r["ocr_sha256"] or r["ocr_sha256"]==old_hash[r["page_id"]] for r in receipts),"Changed OCR bytes"
    else:assert not set(old_hash)&{r["page_id"] for r in receipts}
    summary={"cohort":cohort,"sample":len(rows),"statuses":dict(collections.Counter(r["status"] for r in receipts))}
    if cohort=="development":summary["prior_ocr_hash_matches"]=sum(r["ocr_sha256"]==old_hash[r["page_id"]] for r in receipts if r["ocr_sha256"])
    for method,i in [("baseline",1),("wfo",2)]:
        d=out/cohort/method;d.mkdir(parents=True,exist_ok=True)
        cand=[v for r in result for v in r[i]]
        (d/"bhl_treatment_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
        with (d/"bhl_treatment_candidates.tsv").open("w") as f:
            w=csv.writer(f,delimiter="\t");w.writerow(["page_id","name_sha256","trait_name","candidate_state","heading_type"]);w.writerows(cand)
        summary[method]={"candidates_by_trait":dict(collections.Counter(x[2] for x in cand)),"pages_with_candidates":len({x[0] for x in cand}),"heading_types":dict(collections.Counter(x[4] for x in cand))}
    (out/(cohort+"_summary.json")).write_text(json.dumps(summary,indent=2)+"\n")
    print("PAIRED REPLAY",json.dumps(summary),flush=True)
