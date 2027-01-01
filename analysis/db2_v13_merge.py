"""Merge reviewed species-specific DB2 v12 sources, preserving prior classifications."""
import pathlib as P, pandas as pd, json,collections as C
p=P.Path('run24')
base=json.load(open('run22/work/source_sets_web.json'));by={(r['species'],r['trait']):r for r in base}
old=pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species','axis','quality']).fillna('')
names=set(old.accepted_species);priority=set(pd.read_csv(p/'priority3000_private.csv').species)
prev={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open('run22/work/owner_all_candidate.json'))}
dirs={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open('run22/work/owner_direct_plus_source.json'))}
v=pd.read_csv(P.Path('run22/priority_private.csv'));freq=dict(zip(v.species,v.n))
rows=[]; cand=C.defaultdict(list)
for filename in ['reviewed_morphology.json','reviewed_reproduction.json']:
 f=p/filename
 if not f.exists():continue
 for r in json.load(open(f)):
  rows.append(r);target=r['species'];t=r['trait'];state=r['state']
  if target not in names:r['disposition']='unmatched'
  elif not state:r['disposition']='quantitative_only'
  elif not r.get('reviewed',False):r['disposition']='pending_review'
  else:cand[(target,t)].append(r)
new=[]
for k,rr in cand.items():
 states={r['state'] for r in rr};before=prev.get(k);direct=dirs.get(k)
 if len(states)>1:disp='conflicting_source_states_retained'
 else:
  state=next(iter(states))
  if before and before!=state:disp='conflict_existing_retained'
  elif k in by and by[k]['sets']!=[[state]]:disp='conflict_source_sets_retained'
  else:
   disp='new_atomic' if not before else ('corroborates_direct' if direct==state else 'corroborates_non_direct')
   citations=sorted({r['citation'] for r in rr})
   if k not in by:
    r=dict(species=k[0],trait=k[1],sets=[[state]],sources=citations);base.append(r);by[k]=r
   else:by[k]['sources']=sorted(set(by[k]['sources'])|set(citations))
   if not before:new.append((k[0],k[1],state))
 for r in rr:r.update(disposition=disp,previous=before,previous_direct=direct)
(p/'work/source_sets_web.json').write_text(json.dumps(base))
(p/'receipt/new_evidence_ledger.json').write_text(json.dumps(rows,indent=2))
stats=dict(rows=len(rows),new_atomic=len(new),new_species=len({r[0] for r in new}),new_by_trait=dict(C.Counter(r[1] for r in new)),new_priority_species=len({r[0] for r in new if r[0] in priority}),new_northern_species=len({r[0] for r in new if r[0] in freq}),new_northern_occurrences=sum(freq.get(n,0) for n in {r[0] for r in new}),disposition=dict(C.Counter(r['disposition'] for r in rows)))
(p/'receipt/v13_summary.json').write_text(json.dumps(stats,indent=2));print(stats)
