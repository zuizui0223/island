"""Lanuza raw-data source extraction: exact species only; no genus proxy or imputed matrix."""
import collections as C,hashlib,json,pathlib,re,sys,math
import pandas as pd
P=pathlib.Path
raw,roster,work,out=map(P,sys.argv[1:5])
work.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
assert hashlib.sha256(raw.read_bytes()).hexdigest()=="2d1d33d6b929bd4e80e2d469a213c3b710d74d47d7ff302e0e55fef6d4b9703c"
names=set(pd.read_csv(roster,usecols=["accepted_species"],dtype=str).accepted_species)
assert len(names)==106295
def val(a,k):return str(a.get(k,"")).strip()
def num(x,hi):
 try:
  n=float(x)
  return n if math.isfinite(n) and 0<=n<=hi else None
 except ValueError:return None
d=pd.read_excel(raw,sheet_name="Final_Data",dtype=str).fillna("")
states=C.defaultdict(set);ledger=[];ext=[];stats=C.Counter();matched=set()
for a in d.to_dict("records"):
 n=" ".join(val(a,"Species_all").split())
 if not n:continue
 stats["named_rows"]+=1
 if n not in names or n.split()[0]!=val(a,"Genus_all") or val(a,"Subspecies"):continue
 matched.add(n);stats["matched_rows"]+=1
 ref=val(a,"Self_compatible_author");citation=val(a,"Self_compatible_reference");doi=val(a,"Self_compatible_selfing_level_doi")
 info=val(a,"Compatibility_system")
 def add(t,v):
  states[n,t].add(v)
  ledger.append(dict(species=n,trait=t,state=v,source_record=val(a,"Row_id"),underlying_author=ref,underlying_reference=citation,underlying_doi=doi,source_dataset_doi="10.5281/zenodo.6705621"))
 cited=bool(ref and citation and ref.lower() not in {"na","n/a","unknown","none"})
 if val(a,"Compatibility_system_species_level").lower()=="yes" and cited:
  if info in ("self_compatible","self_incompatible"):add("self_incompatibility",{"self_compatible":"SC","self_incompatible":"SI"}[info])
  elif info=="partially_self_compatible":stats["partial_rows_retained_separately"]+=1
 fruit=num(val(a,"Autonomous_selfing_level_fruit_set"),100);seed=num(val(a,"Autonomous_selfing_level_seed_set"),100)
 level=val(a,"Autonomous_selfing_level")
 # Quantitative data and species-level flag. Positive seed set takes precedence over fruit.
 # Explicit apomixis mentions are not sexual selfing.
 if val(a,"Selfing_species_level").lower()=="yes" and cited and val(a,"Autonomous_selfing_level_data_type")=="quantitative" and not re.search("apomix|agamosperm",ref+" "+citation,re.I):
  measure=seed if seed is not None else fruit
  if measure is not None and (level=="none") == (measure==0) and level in {"none","low","medium","high"}:
   # No assumption of SC from a positive bagging result.
   if val(a,"Breeding_system")!="dioecious":add("autonomous_selfing_capacity","autonomous" if measure>0 else "absent")
  else:stats["quantitative_missing_or_inconsistent"]+=1
 if val(a,"Breeding_system") or info or level:
  ext.append(dict(species=n,source_record=val(a,"Row_id"),sexual_system=val(a,"Breeding_system"),compatibility=info,compatibility_species_level=val(a,"Compatibility_system_species_level"),selfing_level=level,selfing_species_level=val(a,"Selfing_species_level"),selfing_method=val(a,"Autonomous_selfing_level_data_type"),fruit_set_raw=val(a,"Autonomous_selfing_level_fruit_set"),seed_set_raw=val(a,"Autonomous_selfing_level_seed_set"),underlying_author=ref,underlying_reference=citation,underlying_doi=doi))
c=[dict(species=n,trait=t,sets=[[v] for v in sorted(vs)],sources=["Lanuza_2023_raw_species_level"]) for (n,t),vs in sorted(states.items())]
(work/"lanuza_candidates.json").write_text(json.dumps(c))
(work/"lanuza_evidence.json").write_text(json.dumps(ledger))
(work/"lanuza_extended.json").write_text(json.dumps(ext))
receipt={"source_doi":"10.5281/zenodo.6705621","raw_rows":len(d),"raw_unique_named_species":d.Species_all.replace("",pd.NA).nunique(),"matched_fixed_species":len(matched),"core_source_rows":len(ledger),"core_atomic_keys":len(c),"core_candidate_species":len({n for n,t in states}),"per_trait":dict(C.Counter(t for n,t in states)),"conflicting_keys":sum(len(v)>1 for v in states.values()),"extended_records":len(ext),"stats":dict(stats),"policy":"Only exact accepted species, original species-level flag, cited source; SC/SI explicit, autonomous measured and category-consistent. No imputed/cross-species labels; partial and sex system remain extended, not comparable coverage."}
(out/"lanuza_receipt.json").write_text(json.dumps(receipt,indent=2,default=int))
print(receipt)
