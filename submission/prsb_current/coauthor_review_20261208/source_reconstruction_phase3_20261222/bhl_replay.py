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
COLOR={"white":r"white|albus|alba|album|alb[ao]e|blanc(?:he)?","yellow_orange":r"yellow|orange|lute[au]s?|flav[au]s?|jaune","blue_purple":r"blue|purple|violet|caerule[au]s?|purpure[au]s?|bleu","red_pink":r"red|pink|rose|rubr[au]s?|rose[au]s?|rouge","green_brown_inconspicuous":r"green|brown|greenish|brownish|virid[ei]s?|brun|vert"}
# Require explicit floral context immediately preceding color, do not infer from absent characters.
flower=r"(?:flowers?|petals?|corolla|flor(?:es|ibus|um)?|coroll[ae]|p[eé]tales|fleurs?)"
binom=re.compile(r"\b([A-Z][a-z]{2,} [a-z][a-z-]{2,})\b")
def candidate(text):
    text=" ".join(text.split());result=set()
    # Explicit same-clause evidence within a bounded 130-character window after a possible binomial.
    for x in binom.finditer(text):
        window=text[x.end():x.end()+130]
        # Intervening apparent binomial or stop terminates the window (conservative).
        window=re.split(r"[;.!?]|\b[A-Z][a-z]{2,} [a-z][a-z-]{2,}\b",window,maxsplit=1)[0]
        for state,pat in COLOR.items():
            if re.search(r"\b"+flower+r"\b[^.;]{0,26}\b(?:"+pat+r")\b",window,re.I):
                result.add((h(x.group(1)),"flower_primary_color",state))
    return sorted(result)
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
        c=candidate(raw.decode("utf-8",errors="replace"));rec["n_candidates"]=len(c)
        return rec,[(page,*a) for a in c]
    except (requests.RequestException,ET.ParseError) as e:rec["status"]=type(e).__name__;return rec,[]
rows=list(csv.DictReader((here/"bhl_public_domain_sample.tsv").open(),delimiter="\t"))
assert len(rows)==512 and all("public domain" in r["copyright_status"].lower() or "not_in_copyright"==r["copyright_status"].lower() or r["copyright_status"].lower().startswith("not in copyright.") for r in rows)
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool: result=list(pool.map(get_one,rows))
receipts=[r for r,c in result];candidates=[x for r,c in result for x in c]
(out/"bhl_ocr_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
with (out/"bhl_lexical_candidates.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["page_id","name_sha256","trait_name","candidate_state"]);w.writerows(candidates)
s={"sample":len(rows),"eligible_pd_pages":13053,"selection":"SHA256 deterministic sample across PD pages","statuses":dict(collections.Counter(x["status"] for x in receipts)),"pages_with_candidates":sum(x["n_candidates"]>0 for x in receipts),"lexical_candidates":len(candidates),"canonical_traits_reconstructed":False}
(out/"bhl_ocr_summary.json").write_text(json.dumps(s,indent=2)+"\n");print("BHL OCR SUMMARY",json.dumps(s),flush=True)
