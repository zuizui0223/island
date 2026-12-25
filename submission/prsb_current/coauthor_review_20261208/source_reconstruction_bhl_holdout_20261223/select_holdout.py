"""Deterministic title-disjoint sample from BHL public bibliography metadata."""
import csv,hashlib,collections,sys
from pathlib import Path
here=Path(__file__).resolve().parent
rows=list(csv.DictReader(open(sys.argv[1]),delimiter="\t"))
old={r["page_id"] for r in csv.DictReader((here/"bhl_public_domain_sample.tsv").open(),delimiter="\t")}
titles={r["title_id"] for r in rows if r["page_id"] in old}
g=collections.defaultdict(list)
def key(s):return hashlib.sha256(("article-A-BHL-title-holdout-20261223:"+s).encode()).hexdigest()
for r in rows:
    status=r["copyright_status"].lower()
    if r["title_id"] not in titles and (status=="not_in_copyright" or "public domain" in status or status.startswith("not in copyright.")) and r["match_status"]=="page_item_title_matched":
        g[r["title_id"]].append(r)
for group in g.values():group.sort(key=lambda r:key(r["page_id"]))
ts=sorted(g,key=key)
selected=[]
for i in range(max(map(len,g.values()))):
    for t in ts:
        if i<len(g[t]):selected.append(g[t][i])
        if len(selected)==512:break
    if len(selected)==512:break
assert len(selected)==512 and not old&{r["page_id"] for r in selected}
with open(sys.argv[2],"w") as f:
    w=csv.DictWriter(f,fieldnames=["page_id","item_id","title_id","copyright_status"],delimiter="\t",extrasaction="ignore",lineterminator="\n");w.writeheader();w.writerows(selected)
print("holdout",len(selected),"titles",len({r["title_id"] for r in selected}),"pool",sum(map(len,g.values())),"dev titles",len(titles))
