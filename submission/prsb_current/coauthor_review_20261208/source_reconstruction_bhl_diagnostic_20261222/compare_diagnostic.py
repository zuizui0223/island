"""Offline aggregate diagnosis, reads original private ledger but emits no row-level information."""
import argparse,csv,collections,gzip,hashlib,io,json,pathlib,re,unicodedata,zipfile
p=argparse.ArgumentParser();p.add_argument("--frozen",required=True,type=pathlib.Path);p.add_argument("--artifact",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args()
def h(x):return hashlib.sha256(" ".join(unicodedata.normalize("NFKC",x).split()).lower().encode()).hexdigest()
receipts={str(x["page_id"]):x for x in json.load(open(a.artifact/"bhl_ocr_receipts.json"))}
names=collections.defaultdict(set);near=collections.defaultdict(set)
for x in csv.DictReader(open(a.artifact/"bhl_diagnostic_features.tsv"),delimiter="\t"):
 if x["feature"]=="name_present":names[x["page_id"]].add(x["name_sha256"])
 else:near[(x["page_id"],x["name_sha256"])].add(x["state"])
scores=collections.Counter();seen=set()
with zipfile.ZipFile(a.frozen) as z:
 for r in csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=z.open("trait-source/direct_species_trait_ledger.csv.gz")))):
  if r["trait_name"]!="flower_primary_color":continue
  species=r["accepted_species"];parts=species.split();key=h(species);abbr=h(parts[0][0]+". "+parts[1]) if len(parts)==2 else key
  states=set(r["normalized_value"].split("|"))
  for pid in set(re.findall(r"bhl:page:(\d+)",r["source_lineages"])) & receipts.keys():
   if (pid,key) in seen:continue
   seen.add((pid,key));scores["frozen_page_species_colour_keys"]+=1
   exact=key in names[pid];abbrev=abbr in names[pid]
   page=set(receipts[pid].get("color_signals",[]));close=near[(pid,key)]|near[(pid,abbr)]
   scores["exact_name_detected"]+=exact;scores["abbreviated_or_exact_name_detected"]+=exact or abbrev
   scores["any_flower_colour_phrase_on_page"]+=bool(page);scores["page_colour_overlaps_resolved_state"]+=bool(page&states)
   scores["name_and_matching_page_colour"]+=(exact or abbrev) and bool(page&states)
   scores["near_name_colour_overlaps_resolved_state"]+=bool(close&states)
s={"counts":dict(scores),"scope":"diagnostic associations only, not species-level trait attribution; original resolved values may combine multiple sources"}
a.out.write_text(json.dumps(s,indent=2)+"\n");print(json.dumps(s,indent=2))
