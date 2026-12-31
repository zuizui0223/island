"""Owner-only exact flora source reconciliation, two nested source scopes.
Usage: backup_dir candidates.json output_dir [prior_source_sets_web.json].
The prior file is optional; without it outputs are explicitly DB1-only.
No rows are written to public results; owner work subdirectories stay private.
"""
import collections as C,hashlib,json,pathlib as P,re,sys,os,subprocess
import pandas as pd
backup,raw_path,out=map(P.Path,sys.argv[1:4]);prior_path=P.Path(sys.argv[4]) if len(sys.argv)>4 else None
prior=json.loads(prior_path.read_text()) if prior_path else []
assert len({(r['species'],r['trait']) for r in prior})==len(prior)
axis_path=backup/'species_axis_coverage.csv.gz'
assert hashlib.sha256(axis_path.read_bytes()).hexdigest()=='a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a'
a=pd.read_csv(axis_path,dtype=str).fillna('')
assert len(a)==318885 and a.accepted_species.nunique()==106295
ro=set(a.accepted_species)
original={}
for row in a.itertuples():
 for token in row.trait_composition.split('|'):
  t,sep,v=token.partition('=')
  if sep:original[(row.accepted_species,t.strip())]=set(json.loads(v))
assert len(original)==288211
raw=json.loads(raw_path.read_text())
assert all(r['corpus_confidence'] in ('High','Medium') for r in raw)
prior_keys={(r['species'],r['trait']):r for r in prior}
assert all(r['species'] in ro for r in prior)
def admissible(r):
 f=r['fragment'].lower()
 if re.search(r'\b(?:ray|disc|disk|outer floret|inner floret|female|male|staminate|pistillate)\b',f):return False
 if r['trait']=='flower_primary_color' and re.search(r'\b(?:rarely|sometimes|occasionally|later|becoming|turning|or|variable|varying|markings|marked|spots|streaks)\b',f):return False
 return True
def scan(labels,name):
 d=out/name;work=d/'owner';receipt=d/'receipt';work.mkdir(parents=True,exist_ok=True);receipt.mkdir(parents=True,exist_ok=True)
 rows=[r for r in raw if r['corpus_confidence'] in labels]
 matched=[r for r in rows if r['species'] in ro and admissible(r)]
 groups=C.defaultdict(list)
 for r in matched:groups[r['species'],r['trait']].append(r)
 # Keep all existing source decisions unchanged even if new source disagrees.
 result=dict(prior_keys);counts=C.Counter();bytrait=C.defaultdict(C.Counter);raw_audit=[]
 for k,g in groups.items():
  flags=bytrait[k[1]]
  if any(r.get('measurement') and not r['measurement'].get('single_class') for r in g):
   disposition='range_crosses_canonical_class'
  else:
   sets={tuple(sorted(set(r['values']))) for r in g if r['values']}
   if len(sets)!=1:disposition='conflicting_or_empty'
   else:
    value=set(next(iter(sets)))
    old=original.get(k)
    prev=prior_keys.get(k)
    if prev:
     prevsets={tuple(sorted(set(x))) for x in prev['sets']}
     disposition='agreement_prior' if prevsets==sets else 'prior_decision_retained'
    elif old and old!=value:
     disposition='partial_original' if old&value else 'disagreement_original'
    else:
     disposition='exact_original' if old else 'new_atomic'
     result[k]={'species':k[0],'trait':k[1],'sets':[sorted(value)],'sources':sorted({'flora_v5_'+r['source']+'_'+r['corpus_confidence'] for r in g})}
  counts[disposition]+=1;flags[disposition]+=1
  raw_audit.append({'species':k[0],'trait':k[1],'disposition':disposition,'records':g})
 (work/'source_sets_web.json').write_text(json.dumps(sorted(result.values(),key=lambda r:(r['species'],r['trait'])),ensure_ascii=False))
 (work/'flora_source_audit.json').write_text(json.dumps(raw_audit,ensure_ascii=False))
 report=dict(scope=name,prior_scope='supplied_prior' if prior_path else 'DB1_only_not_cumulative_DB2',raw_rows=len(rows),matched_rows=len(matched),matched_species=len({r['species'] for r in matched}),matched_keys=len(groups),dispositions=dict(counts),by_trait={k:dict(v) for k,v in bytrait.items()},prior_keys=len(prior_keys),candidate_keys=len(result),source_metadata_tier_not_historical_confidence=True)
 (receipt/'flora_merge.json').write_text(json.dumps(report,indent=2))
 reconcile=P.Path(os.environ.get('DB2_OWNER_RECONCILE', 'analysis/db2_owner_reconcile.py'))
 subprocess.run([sys.executable,str(reconcile),str(backup),str(work),str(receipt)],check=True)
 return report
print(json.dumps([scan({'High'},'high_only'),scan({'High','Medium'},'high_and_medium')],indent=2))
