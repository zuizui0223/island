"""Public rights-filtered ledger only; exact hash and row count before comparisons."""
import csv, gzip, hashlib, io, json, pathlib, sys, collections, re
import requests
from segment import namehash
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
wangpath=pathlib.Path(sys.argv[2]); bhlpath=pathlib.Path(sys.argv[3])
digest="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
res={"public_subset_doi":"10.5281/zenodo.22704973","expected_sha256":digest,"full_ledger_rebuilt":False,"scope":"Published rights-filtered cells only; source-lineage membership at axis level, not certified source-level attribution or independent scientific model refit."}
def scores(expected,cand):
 c=collections.Counter()
 for k,states in expected.items():
  p=cand.get(k,set());c["eligible"]+=1
  if not p:c["no_candidate"]+=1
  elif p==states:c["exact_state_set"]+=1
  elif p&states:c["partial_overlap"]+=1
  else:c["disjoint"]+=1
 return dict(c)
def parse(s):
 result={}
 for item in s.split("|"):
  trait,sep,value=item.partition("=")
  if not sep:continue
  try:parsed=json.loads(value)
  except json.JSONDecodeError:continue
  if isinstance(parsed,list):result[trait.strip()]={str(a) for a in parsed}
 return result
try:
 r=requests.get("https://zenodo.org/api/records/22704973",timeout=(15,60));r.raise_for_status();d=r.json()
 assert d.get("doi")==res["public_subset_doi"]
 fs=[x for x in d["files"] if x["key"]=="species_axis_coverage.public.csv.gz"]
 assert len(fs)==1
 x=fs[0];q=requests.get((x["links"].get("content") or x["links"]["self"]),timeout=(15,90));q.raise_for_status()
 raw=q.content;res["received_sha256"]=hashlib.sha256(raw).hexdigest();assert res["received_sha256"]==digest
 rows=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(raw)))))
 assert len(rows)==46274;res["public_cells"]=len(rows)
 wang=collections.defaultdict(set);bhl=collections.defaultdict(set)
 for a in csv.DictReader(gzip.open(wangpath,"rt"),delimiter="\t"):wang[(a["name_sha256"],"floral_symmetry")].add(a["state"])
 for a in csv.DictReader(bhlpath.open(),delimiter="\t"):bhl[(a["page_id"],a["name_sha256"],a["trait_name"])].add(a["candidate_state"])
 receipt=json.load(open(bhlpath.parent/"bhl_treatment_receipts.json"));sample={str(r["page_id"]) for r in receipt}
 ew={};eo={};eb=collections.defaultdict(set);eb_by_quality=collections.defaultdict(lambda:collections.defaultdict(set))
 for a in rows:
  st=parse(a["trait_composition"]);nh=namehash(a["accepted_species"])
  if "floral_symmetry" in st:
   key=(nh,"floral_symmetry")
   if "wang" in a["source_groups"].lower() or "ghx3ffbrh" in a["source_lineages"].lower():ew[key]=st["floral_symmetry"]
   else:eo[key]=st["floral_symmetry"]
  for pid in set(re.findall(r"bhl:page:(\d+)",a["source_lineages"]))&sample:
   for trait in ("flower_primary_color","floral_symmetry","floral_form"):
    if trait in st:
     key=(pid,nh,trait);eb[key].update(st[trait]);eb_by_quality[a["quality"]][key].update(st[trait])
 res["wang_linked_symmetry"]=scores(ew,wang);res["other_source_symmetry"]=scores(eo,wang)
 res["bhl_linked_public_cells"]=scores(eb,bhl)
 res["bhl_by_trait"]={t:scores({k:v for k,v in eb.items() if k[2]==t},bhl) for t in ("flower_primary_color","floral_symmetry","floral_form")}
 res["bhl_by_quality"]={q:scores(a,bhl) for q,a in eb_by_quality.items()}
except Exception as e:res["error"]=str(e)[:350]
(out/"public_comparison.json").write_text(json.dumps(res,indent=2)+"\n");print("PUBLIC COMPARISON",json.dumps(res),flush=True)
