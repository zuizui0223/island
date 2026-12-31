"""Offline verification only. Do not run with private data in GitHub Actions.
Outputs aggregate tallies, never original rows or private name-page relationships."""
import argparse, csv, collections, gzip, hashlib, io, json, pathlib, re, zipfile
from segment import namehash
p=argparse.ArgumentParser();p.add_argument("--frozen",required=True,type=pathlib.Path);p.add_argument("--wang",required=True,type=pathlib.Path);p.add_argument("--bhl",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args()
with a.frozen.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()=="b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999"
wang=collections.defaultdict(set);bhl=collections.defaultdict(set)
for r in csv.DictReader(gzip.open(a.wang,"rt"),delimiter="\t"):wang[(r["name_sha256"],"floral_symmetry")].add(r["state"])
for r in csv.DictReader(a.bhl.open(),delimiter="\t"):
 bhl[(r["page_id"],r["name_sha256"],r["trait_name"])].add(r["candidate_state"])
sample={str(x["page_id"]) for x in json.load(open(a.bhl.parent/"bhl_treatment_receipts.json"))}
expected_w=collections.defaultdict(set);expected_b=collections.defaultdict(set)
with zipfile.ZipFile(a.frozen) as z:
 with z.open("trait-source/direct_species_trait_ledger.csv.gz") as f:
  for r in csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=f))):
   trait=r["trait_name"];nh=namehash(r["accepted_species"]);states=set(r["normalized_value"].split("|"))
   if trait=="floral_symmetry" and ("wang" in r["source_groups"].lower() or "ghx3ffbrh" in r["source_lineages"].lower()):expected_w[(nh,trait)].update(states)
   if trait in ("flower_primary_color","floral_symmetry","floral_form"):
    for pid in set(re.findall(r"bhl:page:(\d+)",r["source_lineages"]))&sample:expected_b[(pid,nh,trait)].update(states)
def score(expected,candidate):
 c=collections.Counter()
 for k,v in expected.items():
  c["eligible"]+=1; x=candidate.get(k,set())
  if not x:c["no_candidate"]+=1
  elif x==v:c["exact_state_set"]+=1
  elif x&v:c["partial_overlap"]+=1
  else:c["disjoint"]+=1
 return dict(c)
s={"wang":score(expected_w,wang),"bhl_by_trait":{t:score({k:v for k,v in expected_b.items() if k[2]==t},bhl) for t in ("flower_primary_color","floral_symmetry","floral_form")},"scope":"resolved direct-state comparison, not independent attribution or model refit"}
if a.out.exists():raise FileExistsError(a.out)
a.out.write_text(json.dumps(s,indent=2)+"\n");print(json.dumps(s,indent=2))
