"""Compare public-source candidates against original frozen direct ledger locally.
No per-cell source links or private data leave this process; summary only."""
import argparse,csv,collections,gzip,hashlib,io,json,pathlib,re,unicodedata,zipfile
p=argparse.ArgumentParser();p.add_argument("--frozen",required=True,type=pathlib.Path);p.add_argument("--inputs",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args()
def nh(s):return hashlib.sha256(" ".join(unicodedata.normalize("NFKC",s).split()).lower().encode()).hexdigest()
def read(path):
 op=gzip.open if path.suffix==".gz" else open
 with op(path,"rt",newline="") as f:yield from csv.DictReader(f,delimiter="\t")
with zipfile.ZipFile(a.frozen) as z:
 with z.open("trait-source/direct_species_trait_ledger.csv.gz") as f:
  ledger=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=f))))
def score(expected,candidates):
 # expected and candidates keys identify source and species/trait, values sets.
 counts=collections.Counter()
 for key,values in expected.items():
  counts["eligible_keys"]+=1
  cand=candidates.get(key,set())
  if not cand:counts["no_candidate"]+=1
  elif cand==values:counts["exact_state_set"]+=1
  elif cand & values:counts["partial_overlap"]+=1
  else:counts["disjoint_state_set"]+=1
 return dict(counts)
s={}
wang=list(a.inputs.rglob("wang_public_namehash_symmetry.tsv.gz"))
if wang:
 actual=collections.defaultdict(set)
 for r in read(wang[0]):actual[(r["name_sha256"],"floral_symmetry")].add(r["state"])
 expected=collections.defaultdict(set)
 for r in ledger:
  if "wang" in r["source_groups"].lower() or "ghx3ffbrh" in r["source_lineages"].lower():
   if r["trait_name"]=="floral_symmetry":expected[(nh(r["accepted_species"]),r["trait_name"])].update(r["normalized_value"].split("|"))
 s["wang_exact_accepted_binomial"]=score(expected,actual)
bhl=list(a.inputs.rglob("bhl_lexical_candidates.tsv"))
if bhl:
 actual=collections.defaultdict(set)
 for r in read(bhl[0]):actual[(r["page_id"],r["name_sha256"],r["trait_name"])].add(r["candidate_state"])
 receipt=json.load(open(bhl[0].parent/"bhl_ocr_receipts.json"));sample={str(r["page_id"]) for r in receipt};retrieved={str(r["page_id"]) for r in receipt if r["status"]=="ocr_retrieved"}
 expected=collections.defaultdict(set)
 for r in ledger:
  if r["trait_name"]!="flower_primary_color":continue
  for pid in re.findall(r"bhl:page:(\d+)",r["source_lineages"]):
   if pid in sample:expected[(pid,nh(r["accepted_species"]),r["trait_name"])].update(r["normalized_value"].split("|"))
 s["bhl_sample_page_species_colour"]=score(expected,actual)
 s["bhl_retrieved_page_species_colour"]=score({k:v for k,v in expected.items() if k[0] in retrieved},actual)
ef=list(a.inputs.rglob("efloras_candidates.tsv"))
if ef:
 s["efloras"]={}
 for f in ef:
  status=json.load(open(f.parent/"efloras_summary.json"));flora=status["flora_id"]
  actual=collections.defaultdict(set)
  for r in read(f):actual[(r["taxon_id"],r["trait_name"])].add(r["candidate_state"])
  eligible={r["taxon_id"] for r in read(f.parent/"efloras_id_status.tsv")}
  expected=collections.defaultdict(set)
  for r in ledger:
   if r["trait_name"] not in ("flower_primary_color","floral_symmetry"):continue
   for lin in r["source_lineages"].split("|"):
    if "efloras" not in lin.lower():continue
    # Only explicitly paired original flora/taxon query IDs; hashed/opaque provider IDs are excluded.
    m=re.search(r"efloras-treatment:(\d+):(\d+)$",lin,re.I)
    if m:fl,tx=m.groups()
    else:
     fmatch=re.search(r"flora_id=(\d+)",lin,re.I);tmatch=re.search(r"taxon_id=(\d+)",lin,re.I)
     if not fmatch or not tmatch:continue
     fl,tx=fmatch.group(1),tmatch.group(1)
    if fl==flora and tx in eligible:expected[(tx,r["trait_name"])].update(r["normalized_value"].split("|"))
  s["efloras"][flora]=score(expected,actual)
s["caveat"]="Agreement with an existing resolved state is not independent proof of correctness or source-level reproduction. Lexical candidates are incomplete, and source aggregation may produce multistate traits. No H1-H4 refit."
a.out.write_text(json.dumps(s,indent=2)+"\n");print(json.dumps(s,indent=2))
