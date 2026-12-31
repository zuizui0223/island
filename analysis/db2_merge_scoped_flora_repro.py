"""Merge alternate flora exact-species records only into previously empty atomics.
Keep numeric ranges and all overlaps in separate audit; do not replace existing source decisions.
"""
import collections as C, json, pathlib as P,sys,hashlib,re
import pandas as pd
axis,prior,previous,candidates,flora,roster,work,receipt=map(P.Path,sys.argv[1:])
work.mkdir(parents=True,exist_ok=True);receipt.mkdir(parents=True,exist_ok=True)
db=pd.read_csv(axis,dtype=str).fillna('')
ro=set(db.accepted_species);assert len(ro)==106295
quality={(x.accepted_species,x.axis):x.quality for x in db.itertuples()}
old=json.loads(previous.read_text());oldkey={(x['accepted_species'],x['trait_name']):set(x['canonical_signature'].split('|')) for x in old}
p=json.loads(prior.read_text());by={(x['species'],x['trait']):x for x in p}
raw=json.loads(candidates.read_text())
raw_n=len(raw)
excluded=C.Counter()
def eligible(a):
 f=a['fragment'].lower()
 if re.search(r'\b(?:ray|disc|disk|outer floret|inner floret|female|male|staminate|pistillate)\b',f):
  excluded['sex_or_floret_context']+=1;return False
 if a['trait']=='flower_primary_color' and re.search(r'\b(?:rarely|sometimes|occasionally|later|becoming|turning|or|variable|varying|markings|marked|spots|streaks)\b',f):
  excluded['variable_colour_context']+=1;return False
 return True
raw=[a for a in raw if eligible(a)]
ax={'self_incompatibility':'reproductive_assurance','autonomous_selfing_capacity':'reproductive_assurance','mating_system':'reproductive_assurance','flower_primary_color':'flower_colour','floral_form':'floral_structural_complexity','floral_symmetry':'floral_structural_complexity','tube_depth_class':'floral_structural_complexity','flower_size_class':'floral_structural_complexity'}
rows=[];keys=C.defaultdict(list);counts=C.Counter();sourcecounts=C.defaultdict(C.Counter)
for a in raw:
 n,t=a['species'],a['trait']
 if n not in ro:continue
 assert t in ax
 a['matched_roster']=True;rows.append(a)
 keys[(n,t)].append(a)
 if a['measurement']:sourcecounts[a['source']]['numeric_records']+=1
 sourcecounts[a['source']]['matched_rows']+=1
new=set();blank=set();overlap=C.Counter();new_by_trait=C.Counter();numerics=C.Counter();numeric_species=C.defaultdict(set);source_new=C.defaultdict(set)
for a in rows:
 if a['measurement']:
  numerics[a['trait']]+=1;numeric_species[a['trait']].add(a['species'])
for k,g in keys.items():
 n,t=k
 if any(a['measurement'] and not a['measurement']['single_class'] for a in g):
  counts['range_crosses_class_boundary']+=1;continue
 vals={tuple(a['values']) for a in g if a['values']}
 if not vals:continue
 if len(vals)!=1:
  counts['conflicting_flora_records']+=1;continue
 val=set(next(iter(vals)))
 if k in oldkey:
  counts['existing_atomic_exact_agreement' if val==oldkey[k] else 'existing_atomic_disagreement']+=1
  overlap[t]+=1;continue
 if k in by:
  counts['existing_unresolved_candidate_not_replaced']+=1;continue
 by[k]=dict(species=n,trait=t,sets=[sorted(val)],sources=sorted({'new_source_'+a['source'] for a in g}))
 new.add(k);new_by_trait[t]+=1
 if not quality[n,ax[t]]:blank.add((n,ax[t]))
 for a in g:source_new[a['source']].add(k)
(work/'source_sets_web.json').write_text(json.dumps(sorted(by.values(),key=lambda x:(x['species'],x['trait']))))
(work/'scoped_exact_matched_ledger.json').write_text(json.dumps(rows))
f=pd.read_csv(flora,usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(set(roster.read_text().splitlines()))];assert f.island_id.nunique()==4379
nf=f[f.species.isin({n for n,t in new})];bs=f[f.species.isin({n for n,a in blank})]
report={'raw_candidate_rows':raw_n,'excluded_before_matching':dict(excluded),'roster_species':len(ro),'exact_matched_rows':len(rows),'exact_matched_species':len({x['species'] for x in rows}),'numeric_records':dict(numerics),'numeric_species':{k:len(v) for k,v in numeric_species.items()},'new_atomic_keys':len(new),'new_atomic_species':len({n for n,t in new}),'new_by_trait':dict(new_by_trait),'new_original_blank_axis_cells':len(blank),'new_blank_axis_by_axis':dict(C.Counter(a for n,a in blank)),'existing_overlap':dict(overlap),'other_dispositions':dict(counts),'source_read':{k:dict(v) for k,v in sourcecounts.items()},'source_new_keys':{k:len(v) for k,v in source_new.items()},'new_island_species_pairs':len(nf),'new_species_islands':nf.island_id.nunique(),'original_blank_axis_species_islands':bs.island_id.nunique(),'policy':'Explicit species descriptions; entire observed measurement range must lie in one existing class; conflicting source states not promoted; only missing atomic keys augmented; numeric ranges retained separately; no automated historical confidence promotion.'}
(receipt/'scoped_merge_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
