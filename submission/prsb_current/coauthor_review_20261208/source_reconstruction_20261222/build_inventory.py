"""Offline de-linked bibliography/coverage inventory. Never emits species, traits, states or row keys."""
import argparse,collections,csv,gzip,hashlib,io,json,re,zipfile
from pathlib import Path
from urllib.parse import urlsplit,parse_qs
p=argparse.ArgumentParser();p.add_argument("archive",type=Path);p.add_argument("--out",type=Path,default=Path(__file__).parent);a=p.parse_args()
with zipfile.ZipFile(a.archive) as z: raw=z.read("trait-source/species_axis_coverage.csv.gz")
lock="a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a"
assert hashlib.sha256(raw).hexdigest()==lock
T=set();cells=collections.Counter();groups=collections.Counter();axis=collections.defaultdict(collections.Counter);n=0
doi=re.compile(r"doi:10\.\d{4,9}/\S+",re.I)
def group(x):
 k=x.split(":",1)[0]
 if k=="url":
  try:
   h=urlsplit(x[4:]).hostname
   if h and re.fullmatch(r"[a-z0-9.-]+",h):return "url:"+h
  except ValueError:pass
  return "url:unresolved"
 if k=="provider_treatment":
  v=x.split(":")[1]
  return "provider_treatment:"+v if re.fullmatch(r"[a-z0-9_-]+",v) else "provider_treatment:unresolved"
 return k
with gzip.open(io.BytesIO(raw),"rt",newline="") as f:
 for r in csv.DictReader(f):
  if not r["source_lineages"]:continue
  n+=1;ts=set(r["source_lineages"].split("|"));T.update(ts)
  d=any(doi.fullmatch(x) for x in ts);other=any(not doi.fullmatch(x) for x in ts);typ="mixed" if d and other else "doi_only" if d else "non_doi_only"
  cells[typ]+=1;axis[r["axis"]][typ]+=1
  groups.update({group(x) for x in ts})
assert n==222688 and len(T)==95835
uniq=collections.Counter(group(x) for x in T)
with (a.out/"non_doi_group_inventory.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["group","unique_tokens","cells_with_group_nonadditive","route"])
 for k,v in sorted(uniq.items(),key=lambda kv:(-kv[1],kv[0])):
  if k=="doi":continue
  route="public_page_identifier" if k.startswith("url:") or k in ["bhl","efloras-treatment","grassbase","florabase"] else "provider_or_version_mapping" if k.startswith("provider_treatment:") or k in ["biolflor","floraweb","baseflor","pladias","ecoflora","dataset"] else "lineage_crosswalk_required"
  w.writerow([k,v,groups[k],route])
# These are already public page IDs, not citation-to-species or trait links.
bhl=sorted({int(x.split(":")[-1]) for x in T if re.fullmatch(r"bhl:page:[0-9]+",x)})
flora=set()
for x in T:
 if re.fullmatch(r"efloras-treatment:[0-9]+:[0-9]+",x):
  _,fl,tx=x.split(":");flora.add((int(fl),int(tx)))
 if x.startswith("url:"):
  u=urlsplit(x[4:])
  if u.hostname in ["efloras.org","www.efloras.org"]:
   q=parse_qs(u.query); fl=q.get("flora_id",[""])[0];tx=q.get("taxon_id",[""])[0]
   if fl.isdigit() and tx.isdigit():flora.add((int(fl),int(tx)))
with (a.out/"bhl_public_page_ids.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["page_id"]);w.writerows((x,) for x in bhl)
with (a.out/"efloras_public_treatment_ids.tsv").open("w") as f:
 w=csv.writer(f,delimiter="\t");w.writerow(["flora_id","taxon_id"]);w.writerows(sorted(flora))
(a.out/"inventory_receipt.json").write_text(json.dumps({"ledger_sha256":lock,"resolved_cells":n,"unique_lineage_tokens":len(T),"cells_by_doi_lineage":cells,"axis_by_doi_lineage":axis,"groups":len(uniq)-1,"url_hosts":sum(k.startswith("url:") for k in uniq),"bhl_page_ids":len(bhl),"efloras_treatment_ids":len(flora),"group_counts_overlap":True,"source_rows_or_traits_exported":False},indent=2)+"\n")
