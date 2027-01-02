"""Integrate independently published trait tables with the frozen V24 candidate.
No LLM API, no genus imputation, no result-dependent decisions."""
import csv,gzip,json,collections as C,pathlib as P,re,math,hashlib
import pandas as pd
B=P.Path('run40/integrated'); O=P.Path('run40/independent');O.mkdir(exist_ok=True)
SRC=P.Path('run40/v24_art/sources')
def read(p):return json.load(open(p))
def save(n,x):(O/(n+'.json')).write_text(json.dumps(x,ensure_ascii=False))
def key(r):return r['accepted_species'],r['trait_name']
a={key(r):r for r in read(B/'owner_all_candidate.json')};d={key(r):r for r in read(B/'owner_direct_plus_source.json')}
s={(r['species'],r['trait']):r for r in read(B/'source_sets_web.json')}
bad={(r['species'],r['trait']) for r in read(B/'repair_audit.json')}
occ=pd.read_csv('run38/replay/owner/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['species'])
def norm(x):return ' '.join(str(x).replace('_',' ').split()).casefold()
names=C.defaultdict(set)
for n in set(occ.species.dropna())|{k[0] for k in a}:
 if len(n.split())>=2:names[norm(n)].add(n)
def match(n):
 v=names.get(norm(n),set())
 return next(iter(v)) if len(v)==1 else None
claims=C.defaultdict(list); raw=C.Counter(); matched=C.Counter()
def add(n,t,v,source,row,ref,value=None):
 raw[(source,t)]+=1
 n=match(n)
 if not n:return
 matched[(source,t)]+=1
 claims[n,t].append(dict(state=v,source=source,row=str(row),reference=str(ref),measurement_mm=value))
f=SRC/'17157828_Flower_trait_lookup.csv';x=pd.read_csv(f,encoding='cp1252')
def tube(v):return 'absent_or_open' if v<=1 else 'shallow' if v<=5 else 'intermediate' if v<=15 else 'deep'
for i,r in x.iterrows():
 ref=r.Source if pd.notna(r.Source) else 'author-coded dataset; row reference unavailable'
 if pd.notna(r.Tube_length) and r.Tube_length>=0 and pd.notna(r.Source):add(r.Species,'tube_depth_class',tube(r.Tube_length),'Keasar_Bodner',i+2,ref,float(r.Tube_length))
 m={'Radial':'actinomorphic','Bilateral':'zygomorphic','Asymmetric':'asymmetric'}
 if r.Symmetry in m:add(r.Species,'floral_symmetry',m[r.Symmetry],'Keasar_Bodner',i+2,ref)
 m={'Dish':'open_radial','Tube':'tubular','Funnel':'funnel_trumpet','Bell':'bell_campanulate'}
 if r.Floral_shape_class in m:add(r.Species,'floral_form',m[r.Floral_shape_class],'Keasar_Bodner',i+2,ref)
g=SRC/'rs-traitspace/data/qryDiveRS_Data_2024-11-21.csv';p=pd.read_csv(g,low_memory=False)
maps={'82':('autonomous_selfing_capacity',{0:'autonomous',1:'mixed_or_variable',2:'absent'}),'83':('self_incompatibility',{0:'SC',1:'SI',2:'SI',3:'SI'}),'80':('mating_system',{0:'predominantly_selfing',1:'predominantly_outcrossing',2:'mixed_mating'}),'207':('floral_symmetry',{0:'actinomorphic',1:'actinomorphic',2:'zygomorphic',4:'asymmetric',5:'actinomorphic',6:'actinomorphic'})}
for _,r in p.iterrows():
 code=str(r.NChrDat).split('.')[0]
 if code not in maps or r.DeleteDat or r.PseudoDat or pd.notna(r.DupDat) or pd.isna(r.NRefDat):continue
 m=re.search(r': \((\d+)\)',str(r.NCstDat))
 if not m:continue
 t,states=maps[code];v=states.get(int(m.group(1)))
 if v:add(r.NTaxDat,t,v,'PROTEUS',r.NDat,r.NRefDat)
def state(r):return set(r['canonical_signature'].split('|'))
def record(k,vs):return dict(accepted_species=k[0],trait_name=k[1],canonical_signature='|'.join(sorted(vs)),resolved_for_primary=True,repair_tier='independent_published_species_table')
aug=dict(d); audit=[]; c=C.Counter(); new=C.Counter();repair=C.Counter();augcounts=C.Counter();conf=C.Counter()
for k,ev in sorted(claims.items()):
 vs={r['state'] for r in ev};old=a.get(k);prior=s.get(k)
 prior_sets={tuple(sorted(q)) for q in prior['sets']} if prior else set()
 # Keep source conflicts against independently compiled history visible; do not select by hypothesis.
 conflict_prior=bool(prior_sets and prior_sets!={tuple(sorted(vs))})
 status=''
 if k in d:status='direct_corroborated' if state(d[k])==vs else 'direct_conflict_preserved'
 elif conflict_prior:status='historical_source_conflict_preserved'
 elif k in bad:
  status='source_backed_repair';a[k]=record(k,vs);repair[k[1]]+=1
 elif not old:
  status='new_cell';a[k]=record(k,vs);new[k[1]]+=1
 else:status='existing_corroborated' if state(old)==vs else 'existing_conflict_preserved'
 if k not in d and not conflict_prior and (not old or k in bad or state(old)==vs):
  aug[k]=record(k,vs);augcounts[k[1]]+=1
 c[(k[1],status)]+=1
 audit.append(dict(species=k[0],trait=k[1],state='|'.join(sorted(vs)),status=status,prior=old['canonical_signature'] if old else None,source_claims=ev))
strict={k:r for k,r in a.items() if r.get('repair_tier')!='provisional_ontology_permutation_not_species_measurement'}
assert all(a[k]['canonical_signature']==r['canonical_signature'] for k,r in d.items())
AX={'flower_primary_color':'colour',**dict.fromkeys(['floral_symmetry','floral_form','tube_depth_class','flower_size_class','inflorescence_display','reward_type'],'structure'),**dict.fromkeys(['self_incompatibility','autonomous_selfing_capacity','mating_system','cleistogamy'],'repro')}
def axes(x):return len({(k[0],AX[k[1]]) for k in x if k[1] in AX})
def flatten(x):return {':'.join(k):v for k,v in x.items()}
for n,v in [('v24_independent_all',a),('v24_independent_strict',strict),('v24_public_augmented',aug)]:save(n,list(v.values()))
save('audit',audit)
summary=dict(source_raw_claims=flatten(raw),source_matched_claims=flatten(matched),matched_unique_keys=len(claims),matched_species=len({n for n,t in claims}),new_cells_by_trait=dict(new),source_backed_repairs_by_trait=dict(repair),source_augmented_by_trait=dict(augcounts),dispositions=flatten(c),remaining_provisional=len(a)-len(strict),all_count=len(a),strict_count=len(strict),source_augmented_count=len(aug),all_axes=axes(a),strict_axes=axes(strict),source_augmented_axes=axes(aug),axis_denominator=318885,source_sha256={str(z.name):hashlib.sha256(z.read_bytes()).hexdigest() for z in [f,g]},policy='Exact normalized species name; source rows retained, variable states set-valued; historical direct unchanged; conflicts held, no hypothesis-based selection. Tube measurement mm verified in DOI 10.1002/ajb2.70125 Fig 1. Author-coded floral form and symmetry not asserted as primary measurement.')
save('summary',summary);print(json.dumps(summary,indent=2))
