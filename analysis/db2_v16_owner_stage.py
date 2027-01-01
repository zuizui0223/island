"""V16 provisional source ledger, exact species matching; preserve V15 and all conflicts.
AusTraits perianth symmetry = species-level author scoring, not direct experimental measurements.
Orchid SC/SI = explicit author classifications. Combined autogamy/apomixis held as auxiliary.
"""
import pathlib as P, pandas as pd, json, hashlib, collections as C, zipfile, re, glob
p=P.Path('run31');names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
fl=pd.read_csv('run15/repo/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['species','island_id'],dtype=str);ids=set(P.Path('run15/repo/config/db2_frozen_h1_islands.txt').read_text().splitlines());fl=fl[fl.island_id.isin(ids)];freq=fl.species.value_counts()
a=json.load(open('run26/work/owner_all_candidate.json'));d=json.load(open('run26/work/owner_direct_plus_source.json'));A={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in a};D={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in d};src=json.load(open('run26/work/source_sets_web.json'));by={(r['species'],r['trait']):r for r in src}
rows=[];aux=[]
z=glob.glob('run31/regional/files/austraits*')[0];sha=hashlib.sha256(P.Path(z).read_bytes()).hexdigest();df=pd.read_csv(p/'austraits_candidates.csv.gz',dtype=str)
lookup={'actinomorphic_general':'actinomorphic','actinomorphic_strictly_polysymmetric':'actinomorphic','zygomorphic':'zygomorphic','asymmetric':'asymmetric'}
for _,r in df[df.trait_name.eq('flower_perianth_symmetry')].iterrows():
 n=r.taxon_name;state=lookup.get(r.value)
 if not state or n not in names or r.basis_of_record!='literature' or r.basis_of_value!='expert_score':continue
 # The record identifies either a cited source_id or the explicit eFLOWER_Dun_2022 primary scored-species dataset.
 if pd.isna(r.source_id) and r.dataset_id!='eFLOWER_Dun_2022':continue
 rows.append(dict(species=n,trait='floral_symmetry',state=state,citation='https://doi.org/10.5281/zenodo.15718081#'+str(r.dataset_id)+'-'+str(r.observation_id),source_sha256=sha,source='AusTraits_v7',evidence='species-level literature expert score; perianth symmetry',source_fields={k:str(r[k]) for k in ['dataset_id','source_id','observation_id','value','basis_of_record','basis_of_value','taxon_name']}))
# prefer newest retrieved edition, not two observations of same literature.
latest=glob.glob('run31/reproductive/files/orchids_2025__*.xlsx')
f=latest[0] if latest else glob.glob('run31/morphology/files/orchids__*.xlsx')[0]
oid='18208949' if latest else '6350596'
sha=hashlib.sha256(P.Path(f).read_bytes()).hexdigest()
book=pd.ExcelFile(f);sheet=next(s for s in book.sheet_names if s.casefold() in ['database','species']);q=pd.read_excel(f,sheet_name=sheet,dtype=str).fillna('').rename(columns={'autonomous selfing/agagamospermy':'autogamy_apomixis','evidence for selfing':'evidence_for_selfing','Mixed mating':'Mixed_mating'})
# Latest edited table uses blank genus cells within contiguous genus groups.
# Confirm the interpretation against thousands of old exact pairs before using inherited labels.
if latest:
 oldfile=glob.glob('run31/morphology/files/orchids__*.xlsx')[0]
 oldq=pd.read_excel(oldfile,sheet_name='DATABASE',dtype=str).fillna('')
 oldpairs=set((oldq.genus.str.strip()+' '+oldq.species.str.strip()))
 q['original_genus_cell']=q.genus
 inherited=q.genus.replace('',pd.NA).ffill().fillna('')
 pairs=(inherited.str.strip()+' '+q.species.str.strip())
 checked=int((q.genus.eq('')&pairs.isin(oldpairs)).sum())
 assert checked>=2000, checked
 q['genus']=inherited
else:q['original_genus_cell']=q.genus
# V1 schema checked; newer schema must pass explicit fields.
assert {'genus','species','SI','SC','references','autogamy_apomixis','evidence_for_selfing'}<=set(q)
def yes(s):return str(s).strip() in ['1','1.0']
for j,r in q.iterrows():
 n=(r['genus'].strip()+' '+r['species'].strip()).strip();ref=r['references'].strip()
 if n not in names or not ref or not re.fullmatch('[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+',n):continue
 c,i=yes(r.SC),yes(r.SI)
 if c^i:
  rows.append(dict(species=n,trait='self_incompatibility',state='SC' if c else 'SI',citation=f'https://doi.org/10.5281/zenodo.{oid}#{sheet}-row-{j+2}',source_sha256=sha,source='Ackerman_orchids_'+oid,evidence='author SC/SI experimental categories; not individual raw measurements',source_fields={k:r[k] for k in ['genus','original_genus_cell','species','SI','SC','references','evidence_for_selfing']}))
 if yes(r.autogamy_apomixis) or yes(r.get('Mixed_mating','')):
  aux.append(dict(species=n,source='Ackerman_orchids_'+oid,row=int(j+2),references=ref,autogamy_apomixis=r.autogamy_apomixis,evidence_for_selfing=r.evidence_for_selfing,mixed_mating=r.get('Mixed_mating',''),decision='not mapped to autonomous capacity: selfing versus apomixis unresolved'))
# Meyer 2025 study: two input sheets, explicit SC/SI only; no inference from tm, quant, population, genus or uncertain codes.
meyer=glob.glob('run31/reproductive/files/meyer__Input_Data_MS.xlsx')
if meyer:
 mf=meyer[0];ms=hashlib.sha256(P.Path(mf).read_bytes()).hexdigest()
 for sh in ['Data 2017-2022','Data from large reviews']:
  m=pd.read_excel(mf,sheet_name=sh,dtype=str).fillna('');m.columns=m.columns.str.strip()
  for j,r in m.iterrows():
   n=r.genus_species.strip();st=r.mating_system.strip();ref=r.ref.strip();orig=str(r.get('citation','')).strip()
   if n not in names or not ref or not re.fullmatch('[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+',n) or st not in ['SC','SI']:continue
   # only individual literature-backed source rows; large review references without individual citation retained separately.
   if sh=='Data from large reviews' and not orig:
    aux.append(dict(species=n,source='Meyer_large_reviews',row=int(j+2),reference=ref,author_category=st,decision='review-level citation only; pending lineage audit'));continue
   rows.append(dict(species=n,trait='self_incompatibility',state=st,citation=f'https://doi.org/10.5061/dryad.cc2fqz6hr#{sh.replace(" ","_")}-row-{j+2}',source_sha256=ms,source='Meyer_2025',evidence='literature compilation explicit species SC/SI author category (not raw experiment)',source_fields=dict(genus_species=n,mating_system=st,reference=ref,original_citation=orig,sheet=sh)))
candidates=C.defaultdict(list)
for r in rows:candidates[(r['species'],r['trait'])].append(r)
new=[];adddirect=[];counts=C.defaultdict(C.Counter)
for k,rr in candidates.items():
 st={r['state'] for r in rr};old=A.get(k);oldD=D.get(k)
 if len(st)!=1:status='source_conflict'
 else:
  state=next(iter(st))
  if old and old!=state:status='conflict_existing_retained'
  elif k in by and by[k]['sets']!=[[state]]:status='conflict_source_sets_retained'
  else:
   # provisional source-supported layer, not a reassignment of historical evidence grades.
   status='new_atomic' if old is None else ('corroborates_direct' if oldD==state else 'corroborates_non_direct')
   citations=sorted({r['citation'] for r in rr})
   if k not in by:
    entry=dict(species=k[0],trait=k[1],sets=[[state]],sources=citations);src.append(entry);by[k]=entry
   else:by[k]['sources']=sorted(set(by[k]['sources'])|set(citations))
   if old is None:new.append(k);A[k]=state
   if oldD is None:adddirect.append(k);D[k]=state
 for r in rr:r.update(disposition=status,previous=old,previous_direct=oldD);counts[r['source']][status]+=1
# New provisional candidate state snapshots, preserve every V15 row. Exact axis coverage measured from original baseline species-axis list.
axes={'floral_symmetry':'floral_structural_complexity','self_incompatibility':'reproductive_assurance'}
ax=pd.read_csv('private-db1/species_axis_coverage.csv.gz',dtype=str).fillna('');covered={(r.accepted_species,r.axis) for r in ax.itertuples() if r.quality}
# Compare V15 atomic keys and axis coverage directly using full ontology.
AX={'flower_primary_color':'flower_colour',**dict.fromkeys(['floral_symmetry','floral_form','tube_depth_class','flower_size_class','inflorescence_display','reward_type'],'floral_structural_complexity'),**dict.fromkeys(['self_incompatibility','autonomous_selfing_capacity','mating_system','herkogamy','dichogamy','cleistogamy','sex_system'],'reproductive_assurance')}
v15={(r['accepted_species'],AX[r['trait_name']]) for r in a if r['trait_name'] in AX};v16=v15|{(k[0],AX[k[1]]) for k in new}
summary=dict(orchid_version=oid,orchid_rows=len(q),orchid_blank_genus_crosscheck=checked if latest else None,austraits_all_relevant_rows=len(df),source_candidate_rows=len(rows),distinct_candidate_keys=len(candidates),auxiliary_held_rows=len(aux),new_atomic=len(new),new_species=len({k[0] for k in new}),new_atomic_by_trait=dict(C.Counter(k[1] for k in new)),new_4_379_island_occurrences=int(sum(freq.get(n,0) for n in {k[0] for k in new})),provisional_direct_additions=len(adddirect),v15_axis_cells=len(v15),v16_axis_cells=len(v16),axis_gain=len(v16)-len(v15),denominator=len(ax),dispositions={k:dict(v) for k,v in counts.items()})
# Export owner-only evidence, source sets, and all candidate snapshot. Historical quality unchanged.
(p/'work/source_sets_web.json').write_text(json.dumps(src))
for name,m in [('owner_all_candidate',A),('owner_direct_plus_source',D)]:
 (p/'work'/f'{name}.json').write_text(json.dumps([dict(accepted_species=n,trait_name=t,canonical_signature=v,resolved_for_primary=True) for (n,t),v in sorted(m.items())]))
(p/'receipt/private_evidence.json').write_text(json.dumps(rows,indent=2));(p/'receipt/private_auxiliary.json').write_text(json.dumps(aux,indent=2));(p/'receipt/stage_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
