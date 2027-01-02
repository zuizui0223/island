"""Owner-side candidate triage, never changes a trait state automatically.
Usage: python review.py V16_WORK_DIR OUT_DIR CANDIDATE_JSONL_GZ...
"""
import collections as C,gzip,json,pathlib as P,sys
work,out=P.Path(sys.argv[1]),P.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def state(file):
 return {(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open(work/file))}
A=state('owner_all_candidate.json');D=state('owner_direct_plus_source.json')
# Source snapshots include only accepted species with >=1 trait; roster-only species are retained separately.
names={n for n,t in A}
groups=C.defaultdict(dict);articles={};counts=C.Counter()
for f in sys.argv[3:]:
 with gzip.open(f,'rt') as stream:
  for line in stream:
   r=json.loads(line)
   if 'species' in r:
    k=(r['species'],r['trait']);ident=(r['source_archive'],r['source_member'],r['state'],r.get('minimum_mm'),r.get('maximum_mm'),r.get('fragment'))
    groups[k][ident]=r
   elif r.get('pmcid') or r.get('doi'):articles[r.get('pmcid') or r['doi']]=r
rows=[]
for (n,t),dedup in groups.items():
 rr=list(dedup.values());states=set(r['state'] for r in rr);pending={'dimension_pending','range_crosses_class','experiment_pending'};resolved=states-pending
 old=A.get((n,t));direct=D.get((n,t))
 if len(resolved)>1:status='candidate_conflict'
 elif not resolved:status='measurement_or_experiment_review'
 elif n not in names:status='roster_only_name_join_review'
 elif old is None:status='all_missing'
 elif old not in resolved:status='conflict_existing'
 elif direct is None:status='direct_missing'
 else:status='corroborates'
 counts[t,status]+=1
 rows.append(dict(species=n,trait=t,status=status,previous_all=old,previous_direct=direct,states=sorted(states),occurrences=max(r.get('occurrences',0) for r in rr),evidence=rr))
pri={'all_missing':0,'direct_missing':1,'measurement_or_experiment_review':2,'candidate_conflict':3,'conflict_existing':4,'roster_only_name_join_review':5,'corroborates':6}
rows.sort(key=lambda r:(pri[r['status']],-r['occurrences'],r['species'],r['trait']))
(out/'flora_review.json').write_text(json.dumps(rows,ensure_ascii=False))
(out/'article_review.json').write_text(json.dumps(list(articles.values()),ensure_ascii=False))
s={'flora_candidate_keys':len(rows),'by_trait_status':{t:{s:n for (tt,s),n in counts.items() if t==tt} for t in sorted({t for t,s in counts})},'articles':len(articles),'tables':sum(len(a.get('tables',[])) for a in articles.values()),'paragraphs':sum(len(a.get('paragraphs',[])) for a in articles.values()),'policy':'Review only. Pending ranges and ambiguous identity are not integrated.'}
(out/'review_summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
