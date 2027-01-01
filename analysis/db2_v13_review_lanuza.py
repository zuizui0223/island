import pandas as pd, pathlib as P,json,re,collections as C,hashlib
p=P.Path('run24');a=pd.read_excel(p/'lanuza.xlsx').fillna('')
names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
h=hashlib.sha256((p/'lanuza.xlsx').read_bytes()).hexdigest()
doi='https://doi.org/10.5281/zenodo.6705621'
morph=json.load(open(p/'reviewed_morphology.json'));repro=[]
def add(r,out,t,s,kind,fields):
 out.append(dict(species=r.Species_all,trait=t,state=s,citation=doi+'#raw-row-'+str(r.Row_id),source_sha256=h,source_fields={k:str(r[k]) for k in fields},derivation=kind,reviewed=True))
bad=re.compile(r'close relative|congener|genus level|family level|cultivar|hybrid|related species|similar species',re.I)
m={'dish':'open_radial','tube':'tubular','campanulate':'bell_campanulate','papilionaceous':'papilionaceous','brush':'brush_puff','funnelform':'funnel_trumpet'}
for _,r in a.iterrows():
 if r.Species_all not in names:continue
 if r.Subspecies or bad.search(str(r.Reference_info)+' '+str(r.Self_compatible_reference)+' '+str(r.Breeding_system_info)):continue
 if r.Self_compatible_reference or r.Self_compatible_selfing_level_doi:
  s={'self_compatible':'SC','self_incompatible':'SI'}.get(r.Compatibility_system)
  if s and r.Compatibility_system_species_level=='yes':
   add(r,repro,'self_incompatibility',s,'species-specific published classification',['Compatibility_system','Compatibility_system_species_level','Self_compatible_reference','Self_compatible_selfing_level_doi'])
  # No automatic zero from dioecy/monoecy or SI; retain only explicit coded observations with own source.
  if r.Selfing_species_level=='yes' and r.Compatibility_system not in ['dioecious','monoecious'] and r.Autonomous_selfing_level in ['high','none']:
   typ=r.Autonomous_selfing_level_data_type
   if typ=='quantitative':
    vals=[]
    for c,maximum in [('Autonomous_selfing_level_fruit_set',100),('Autonomous_selfing_level_seed_set',1)]:
     if r[c]!='':
      try:
       v=float(r[c]); vals.append(v/maximum if 0<=v<=maximum else float('nan'))
      except (ValueError,TypeError):vals.append(float('nan'))
    # Exclude mixed/ambiguous reported numerical scales; do not infer a percentage from category.
    ok=bool(vals) and all(v==0 if r.Autonomous_selfing_level=='none' else v>=.8 for v in vals)
   else:ok=typ=='qualitative'
   if ok:add(r,repro,'autonomous_selfing_capacity','absent' if r.Autonomous_selfing_level=='none' else 'autonomous','source-backed '+typ+' category; no imputation',['Autonomous_selfing_level','Autonomous_selfing_level_data_type','Autonomous_selfing_level_fruit_set','Autonomous_selfing_level_seed_set','Selfing_species_level','Self_compatible_reference','Self_compatible_selfing_level_doi'])
 if r.Reference_info or r.References or r.DOI:
  if r.Info_level=='flower':
   if r.Flower_symmetry in ['actinomorphic','zygomorphic']:add(r,morph,'floral_symmetry',r.Flower_symmetry,'published species morphology category',['Info_level','Flower_symmetry','Reference_info','References'])
   s=m.get(r.Flower_morphology)
   if s and (s!='open_radial' or r.Flower_symmetry=='actinomorphic'):add(r,morph,'floral_form',s,'published species morphology category',['Info_level','Flower_morphology','Flower_symmetry','Reference_info','References'])
  elif r.Info_level=='capitulum' and r.Flower_morphology=='capitulum':add(r,morph,'floral_form','composite_head','published inflorescence display category',['Info_level','Flower_morphology','Reference_info','References'])
(p/'reviewed_reproduction.json').write_text(json.dumps(repro,indent=2));(p/'reviewed_morphology.json').write_text(json.dumps(morph,indent=2))
print('Lanuza',C.Counter((r['trait'],r['derivation']) for r in repro+morph if r['citation'].startswith(doi)))
