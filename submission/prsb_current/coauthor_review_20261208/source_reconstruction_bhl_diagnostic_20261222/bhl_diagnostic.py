"""Sample publicly marked PD pages from the official BHL OCR bucket. No raw OCR output.
Lexical candidates are explicitly not taxonomic evidence or valid trait records."""
import csv, hashlib, collections, concurrent.futures, pathlib, sys, json, re, unicodedata
import xml.etree.ElementTree as ET
from urllib.parse import quote
import requests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
here=pathlib.Path(__file__).resolve().parent
BASE="https://bhl-open-data.s3.us-east-2.amazonaws.com/"
def norm(x):return " ".join(unicodedata.normalize("NFKC",x).split()).lower()
def h(x):return hashlib.sha256(norm(x).encode()).hexdigest()
COLOR={"white":r"white|whitish|alb(?:us|a|um|i|ae|is|os|as)|blanc(?:he)?","yellow_orange":r"yellow|yellowish|orange|lut(?:eus|ea|eum|ei|eae|eis)|flav(?:us|a|um|i|ae)|jaune","blue_purple":r"blue|bluish|purple|purplish|violet|caerule(?:us|a|um|i|ae)|purpure(?:us|a|um|i|ae)|bleu","red_pink":r"red|reddish|pink|rose|rubr(?:us|a|um|i|ae)|rose(?:us|a|um|i|ae)|rouge","green_brown_inconspicuous":r"green|brown|greenish|brownish|virid(?:is|es|e|ia)|brun|vert"}
flower=r"(?:flowers?|petals?|corolla|flor(?:es|ibus|um|is|e)?|coroll[a-z]*|petal[a-z]*|p[eé]tales|fleurs?)"
# Candidate name presence is separate from colour signal presence; near-name is NOT attribution.
binom=re.compile(r"\b([A-Z][A-Za-z-]{1,}|[A-Z]\.)\s+([a-z][a-z-]{2,})\b")
def features(text):
    text=" ".join(text.split());names=set();signals=set();near=set()
    nm=[(h(x.group(1)+" "+x.group(2)),x.start(),x.end()) for x in binom.finditer(text)]
    names.update(x[0] for x in nm)
    for state,pat in COLOR.items():
        rx=re.compile(r"\b(?:"+flower+r")\b[^.;]{0,40}\b(?:"+pat+r")\b|\b(?:"+pat+r")\b[^.;]{0,35}\b(?:"+flower+r")\b",re.I)
        for x in rx.finditer(text):
            signals.add(state)
            for key,st,en in nm:
                if st<=x.end()+350 and en>=x.start()-350:near.add((key,state))
    return sorted(names),sorted(signals),sorted(near)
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
        names,signals,near=features(raw.decode("utf-8",errors="replace"));rec.update(n_candidates=len(near),name_hash_count=len(names),color_signals=signals)
        return rec,[(page,key,"name_present","") for key in names]+[(page,key,"near_flower_colour",state) for key,state in near]
    except (requests.RequestException,ET.ParseError) as e:rec["status"]=type(e).__name__;return rec,[]
rows=list(csv.DictReader((here/"bhl_public_domain_sample.tsv").open(),delimiter="\t"))
assert len(rows)==512 and all("public domain" in r["copyright_status"].lower() or "not_in_copyright"==r["copyright_status"].lower() or r["copyright_status"].lower().startswith("not in copyright.") for r in rows)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool: result=list(pool.map(get_one,rows))
receipts=[r for r,c in result];candidates=[x for r,c in result for x in c]
(out/"bhl_ocr_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
with (out/"bhl_diagnostic_features.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["page_id","name_sha256","feature","state"]);w.writerows(candidates)
s={"sample":len(rows),"eligible_pd_pages":13053,"selection":"SHA256 deterministic sample across PD pages","statuses":dict(collections.Counter(x["status"] for x in receipts)),"pages_with_candidates":sum(x["n_candidates"]>0 for x in receipts),"diagnostic_features":len(candidates),"pages_with_explicit_flower_colour":sum(bool(x.get("color_signals")) for x in receipts),"canonical_traits_reconstructed":False}
(out/"bhl_ocr_summary.json").write_text(json.dumps(s,indent=2)+"\n");print("BHL DIAGNOSTIC SUMMARY",json.dumps(s),flush=True)
