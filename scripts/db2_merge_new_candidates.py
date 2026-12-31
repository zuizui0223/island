"""Merge source candidates while retaining conflicting source sets, then emit public refit state table."""
import json,sys,pathlib
P=pathlib.Path;work=P(sys.argv[1])
base=json.loads((work/"source_sets_web.json").read_text())
idx={(a["species"],a["trait"]):a for a in base}
assert len(idx)==len(base)
for path in sys.argv[2:]:
 for a in json.loads(P(path).read_text()):
  key=(a["species"],a["trait"])
  curr=idx.setdefault(key,dict(species=key[0],trait=key[1],sets=[],sources=[]))
  for v in a["sets"]:
   if v not in curr["sets"]:curr["sets"].append(v)
  for src in a["sources"]:
   if src not in curr["sources"]:curr["sources"].append(src)
rows=sorted(idx.values(),key=lambda a:(a["species"],a["trait"]))
(work/"source_sets_web.json").write_text(json.dumps(rows))
states=[dict(accepted_species=a["species"],trait_name=a["trait"],canonical_signature="|".join(a["sets"][0]),resolved_for_primary=True) for a in rows if len(a["sets"])==1]
(work/"states.json").write_text(json.dumps(states))
print("source keys",len(rows),"unambiguous states",len(states))
