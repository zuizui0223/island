"""Header-only census of the previously ineligible historical packet formats.

No B inputs or selected taxa loaded. Only fixed historical filenames, column
headers, counts and Git hashes are emitted. Not an evidence or rights decision.
"""
import collections,csv,gzip,hashlib,json,re,subprocess
from pathlib import Path
from run_island_b_historical_trait_packet_audit import HIST,ROOTS,EVID,AUDIT,EXCLUDE,blob
root=Path("work/historical")
assert subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD"],text=True).strip()==HIST
raw=subprocess.check_output(["git","-C",str(root),"ls-tree","-r","-z","HEAD"])
groups=collections.defaultdict(list)
manifest=hashlib.sha256()
paths=[]
for item in raw.split(b"\0"):
    if not item:continue
    fields,rel=item.decode().split("\t",1)
    if not rel.startswith(ROOTS) or not rel.endswith((".csv",".csv.gz",".tsv",".tsv.gz")):continue
    name=Path(rel).name.lower()
    audit="audit" in name and not EXCLUDE.search(name)
    evidence=bool(re.search(r"evidence|curated|reviewed_records",name)) and "audit" not in name and not EXCLUDE.search(name)
    if evidence or audit:paths.append((rel,fields.split()[2],audit))
for rel,h,audit in sorted(paths):
    p=root/rel;assert blob(p)==h
    manifest.update((rel+"\t"+h+"\n").encode())
    op=gzip.open if p.name.endswith(".gz") else open
    with op(p,"rt",encoding="utf-8-sig",newline="") as f:
        head=next(csv.reader(f,delimiter="\t" if p.name.endswith((".tsv",".tsv.gz")) else ","))
        if (AUDIT if audit else EVID)<=set(head):continue
        # Headers are schema fields, never first data rows.
        assert all(re.fullmatch(r"[A-Za-z0-9_ .()/:%-]{0,150}",x) for x in head)
        n=sum(1 for _ in csv.reader(f,delimiter="\t" if p.name.endswith((".tsv",".tsv.gz")) else ","))
    groups[("audit" if audit else "evidence",tuple(head))].append({"path":rel,"rows":n,"blob":h})
assert len(paths)==263 and manifest.hexdigest()=="19954a277a4b311106e7a65fd52de839e29b9ae3b62af263a06b84c9ab4d4865"
assert sum(len(v) for (k,h),v in groups.items() if k=="evidence")==44
assert sum(len(v) for (k,h),v in groups.items() if k=="audit")==57
q={"status":"historical_schema_census_only","protected_inputs_loaded":False,"groups":[{"kind":k,"columns":list(h),"files":v,"rows":sum(x["rows"] for x in v)} for (k,h),v in sorted(groups.items())]}
Path("/tmp/historical_packet_schemas.json").write_text(json.dumps(q,indent=2,sort_keys=True)+"\n")
# Condensed stdout: full per-file inventory is an authenticated artifact.
print(json.dumps({"status":q["status"],"groups":[{"kind":g["kind"],"columns":g["columns"],"files":len(g["files"]),"rows":g["rows"],"examples":[x["path"] for x in g["files"][:3]]} for g in q["groups"]]},indent=2))
