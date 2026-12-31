import json,pandas as pd,collections as C,pathlib,hashlib,sys
P=pathlib.Path
raw,refp,roster,work,out=map(P,sys.argv[1:6])
assert hashlib.sha256(raw.read_bytes()).hexdigest()=="5bd17c2bc15b5d073745f424f6a07f51739ed1e0e348792228ad6cb0e017b820"
r=json.loads(raw.read_text());refs={str(a['ref_ID']):a for a in json.loads(refp.read_text())}
names=set(pd.read_csv(roster,usecols=['accepted_species'],dtype=str).accepted_species);assert len(names)==106295
m=C.defaultdict(set);data=[];counts=C.Counter()
for a in r:
 n=' '.join(str(a.get(k) or '').strip() for k in ['genus','species_epithet'])
 if n not in names or a.get('subtaxon') or a.get('cf_genus') or a.get('cf_species') or a.get('aff_species') or a.get('derived') or not a.get('resolved'):continue
 ref=refs.get(str(a.get('ref_ID')))
 if ref is None or ref.get('restricted')!=0:continue
 t={'3.1.1':'gift_self_fertilization','3.4.1':'gift_sexual_system'}.get(a.get('trait_ID'))
 if not t:continue
 v=a.get('trait_value')
 if not v:continue
 m[(n,t)].add(v)
 data.append({'species':n,'trait':t,'state':v,'source_record':a['trait_derived_ID'],'reference_ID':a['ref_ID'],'reference':ref['ref_long'],'doi':'10.1111/jbi.13623'})
 counts[t]+=1
(work/'gift_reproductive_extended.json').write_text(json.dumps(data))
receipt={'raw_rows':len(r),'matched_raw_rows':len(data),'matched_species':len({n for n,t in m}),'unique_species_trait':dict(C.Counter(t for n,t in m)),'source_rows_by_trait':dict(counts),'conflicting_species_trait':dict(C.Counter(t for (n,t),v in m.items() if len(v)>1)),'unrestricted_reference_count':len({a['reference_ID'] for a in data}),'policy':'GIFT raw species-level records, exact binomial, resolved, non-derived, no uncertain ID, unrestricted source only. Keep self fertilization and sexual system distinct from H1 SC/SI and H3 autonomy. Exclude from comparable DB1 coverage.'}
(out/'gift_extended_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt)
