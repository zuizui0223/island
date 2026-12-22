"""Replay provider-documented eFloras Darwin Core Archives via WFO (not scraped pages).
Source-derived lexical candidates only; no descriptions or private canonical mapping emitted."""
import csv, hashlib, io, json, collections, pathlib, re, sys, tempfile, zipfile, unicodedata
import xml.etree.ElementTree as ET
import requests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
flora=sys.argv[2]; here=pathlib.Path(__file__).resolve().parent
URL={"1":"https://files.worldfloraonline.org/files/eFloras/FNA/FNA.zip","2":"https://files.worldfloraonline.org/files/eFloras/Flora_Of_China/Flora_Of_China.zip"}[flora]
wanted={r["taxon_id"] for r in csv.DictReader((here/"efloras_public_treatment_ids.tsv").open(),delimiter="\t") if r["flora_id"]==flora}
assert len(wanted)=={"1":2259,"2":4905}[flora]
s={"flora_id":flora,"url":URL,"requested":len(wanted),"historical_version_verified":False,"canonical_ledger_rebuilt":False}
def field(n):return n.rsplit("/",1)[-1].rsplit("#",1)[-1].lower()
def term_id(v):
 v=v.strip()
 if v in wanted:return v
 if "eflora" in v.lower():
  tail=re.search(r"[:/_-](\d+)$",v)
  if tail and tail.group(1) in wanted:return tail.group(1)
 m=re.search(r"taxon_id=(\d+)(?:[^0-9]|$)",v,re.I)
 return m.group(1) if m and m.group(1) in wanted else None
def norm(x):return " ".join(unicodedata.normalize("NFKC",x).split()).lower()
def h(x):return hashlib.sha256(norm(x).encode()).hexdigest()
color={"white":r"white","yellow_orange":r"yellow|orange","blue_purple":r"blue|violet|purple","red_pink":r"red|pink|rose","green_brown_inconspicuous":r"green(?:ish)?|brown(?:ish)?"}
flower=r"(?:flowers?|petals?|corolla|perianth)"
def candidates(text):
 t=" ".join(re.sub(r"<[^>]+>"," ",text).split()); c=set()
 for state,p in color.items():
  if re.search(r"\b"+flower+r"\b[^.;]{0,32}\b(?:"+p+r")\b",t,re.I):c.add(("flower_primary_color",state))
 for state,p in {"actinomorphic":r"actinomorphic|radially symmetric|radially symmetrical","zygomorphic":r"zygomorphic|bilaterally symmetric|bilaterally symmetrical"}.items():
  if re.search(r"\b"+flower+r"\b[^.;]{0,30}\b(?:"+p+r")\b",t,re.I):c.add(("floral_symmetry",state))
 return c
def table(z,node):
 attrs=node.attrib; loc=node.find(".//{*}location").text
 fs={int(x.attrib["index"]):field(x.attrib["term"]) for x in node.findall("{*}field") if "index" in x.attrib}
 ix=node.find("{*}id")
 if ix is None:ix=node.find("{*}coreid")
 i=int(ix.attrib["index"]) if ix is not None else 0
 enc=attrs.get("encoding","UTF-8")
 sep=attrs.get("fieldsTerminatedBy","\t").replace("\\t","\t")
 quote=attrs.get("fieldsEnclosedBy","")
 skip=int(attrs.get("ignoreHeaderLines",0))
 with z.open(loc) as raw,io.TextIOWrapper(raw,encoding=enc,errors="replace",newline="") as f:
  rr=csv.reader(f,delimiter=sep,quotechar=quote or None,quoting=csv.QUOTE_MINIMAL if quote else csv.QUOTE_NONE)
  for _ in range(skip):next(rr,None)
  for row in rr:
   if len(row)>i:yield row[i],{k:row[j] for j,k in fs.items() if j<len(row)}
def alias(cid,d):
 # Exact numeric source IDs or explicit eFloras query parameter only. Never fuzzy ID matches.
 for v in [cid]+[x for k,x in d.items() if k in {"taxonid","identifier","source","references","taxonconceptid","scientificnameid"}]:
  a=term_id(v)
  if a:return a
 return None
try:
 with tempfile.TemporaryDirectory() as td:
  p=pathlib.Path(td)/"archive.zip"; sha=hashlib.sha256(); total=0
  with requests.get(URL,stream=True,timeout=(20,120)) as r:
   s["http_status"]=r.status_code;r.raise_for_status()
   with p.open("wb") as f:
    for b in r.iter_content(1024*1024):
     total+=len(b)
     if total>1_500_000_000:raise ValueError("archive exceeds bounded cap")
     f.write(b);sha.update(b)
  s.update(bytes=total,sha256=sha.hexdigest())
  with zipfile.ZipFile(p) as z:
   s["members"]=z.namelist()
   meta=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="meta.xml"];assert len(meta)==1
   root=ET.fromstring(z.read(meta[0]));core=root.find("{*}core");ext=root.findall("{*}extension")
   s["schema"]=[{"rowtype":n.attrib.get("rowType"),"fields":[x.attrib for x in n.findall("{*}field")]} for n in [core]+ext]
   names={};core_ids={};matched=set();desc=collections.Counter();rights=collections.Counter();outrows=set();rowcount=0
   for cid,d in table(z,core):
    rowcount+=1; a=alias(cid,d)
    if rowcount<=3:s.setdefault("public_core_id_examples",[]).append({"core_id":cid,"identifier_fields":{k:v for k,v in d.items() if k in {"taxonid","identifier","source","references","taxonconceptid","scientificnameid"}}})
    if a:
     matched.add(a);core_ids[cid]=a;names[a]=d.get("scientificname","")
   s["core_rows"]=rowcount
   for n in ext:
    if "description" not in n.attrib.get("rowType","").lower():continue
    for cid,d in table(z,n):
     a=core_ids.get(cid) or alias(cid,d)
     if not a:continue
     matched.add(a)
     text=d.get("description","")
     if not text.strip():continue
     desc[a]+=1
     rights[d.get("license") or d.get("rights") or "not_recorded_in_row"]+=1
     name=names.get(a,"")
     # Description is at exact treatment ID; exact binomial if provided, not taxonomic synonym resolution.
     m=re.match(r"^([A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+)\b",name)
     nh=h(m.group(1)) if m else ""
     for trait,state in candidates(text):outrows.add((a,nh,trait,state))
   s.update(matched_ids=len(matched),matched_with_description=len(desc),description_rows=sum(desc.values()),description_rights=rights,candidates=len(outrows),candidate_treatment_ids=len({r[0] for r in outrows}))
   with (out/"efloras_candidates.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["taxon_id","name_sha256","trait_name","candidate_state"]);w.writerows(sorted(outrows))
   with (out/"efloras_id_status.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["taxon_id","matched_id","description_count"]);w.writerows((i,i in matched,desc[i]) for i in sorted(wanted))
except Exception as e:s["error"]=str(e)[:350]
(out/"efloras_summary.json").write_text(json.dumps(s,indent=2)+"\n")
print("EFLORAS SUMMARY",json.dumps({k:v for k,v in s.items() if k not in ("members","schema")}),flush=True)
