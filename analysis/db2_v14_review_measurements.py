"""Review raw published floral data; maintain all conflicting states, no aggregation across disputed bins."""
import json,pandas as pd,hashlib,pathlib as P,collections as C,re,math
p=P.Path('run25');m=json.load(open(p/'reviewed_morphology.json'));names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
f=p/'secondary/files/keasar_meta_Flower_trait_lookup.csv';z=p/'secondary/files/flores_6963646_Data.zip';fr=p/'flores/Data/0_Raw_data.csv'
assert hashlib.md5(f.read_bytes()).hexdigest()=='a1ed24e2509be4293b90bf95c5d6c786'
assert hashlib.md5(z.read_bytes()).hexdigest()=='7104cd572505ab1d12a5b33a16d6f0b2'
a=pd.read_csv(f,encoding='latin1').fillna('');b=pd.read_csv(fr,encoding='latin1').fillna('')
def bin(v):return 'absent_or_open' if v<=1 else 'shallow' if v<=5 else 'intermediate' if v<=15 else 'deep'
def add(n,t,state,citation,h,kind,fields):m.append(dict(species=n,trait=t,state=state,citation=citation,source_sha256=h,derivation=kind,source_fields=fields,reviewed=True))
sha=hashlib.sha256(f.read_bytes()).hexdigest();fsha=hashlib.sha256(fr.read_bytes()).hexdigest()
mapshape={'Dish':'open_radial','Tube':'tubular','Funnel':'funnel_trumpet','Bell':'bell_campanulate'}
bad=re.compile(r'genus level|family level|congener|close relative|unpublished|personal comm|inferred|cultivar',re.I)
for i,r in a.iterrows():
 n=str(r.Species).replace('_',' ').strip();src=str(r.Source).strip()
 if n not in names or not src or bad.search(src):continue
 citation='https://doi.org/10.5281/zenodo.17157828#row-'+str(i+2)
 fields={k:str(r[k]) for k in ['Species','Family','Tube_length','Floral_shape_class','Symmetry','Source']}
 if r.Tube_length!='':
  try:
   v=float(r.Tube_length)
   if 0<=v<=500:add(n,'tube_depth_class',bin(v),citation,sha,'published corolla tube length (mm), author-compiled source value including reported zero',fields)
  except ValueError:pass
 if r.Symmetry in ['Radial','Bilateral']:
  add(n,'floral_symmetry',{'Radial':'actinomorphic','Bilateral':'zygomorphic'}[r.Symmetry],citation,sha,'published corolla symmetry with cited source row',fields)
 if r.Floral_shape_class in mapshape and (r.Floral_shape_class!='Dish' or r.Symmetry=='Radial'):
  add(n,'floral_form',mapshape[r.Floral_shape_class],citation,sha,'explicit published floral class; dish requires radial symmetry',fields)
for i,r in b.iterrows():
 n=str(r.species).strip();orig=str(r.species_name_reference).strip();src=str(r.corolla_references).strip()
 if n not in names or orig!=n or r.corolla_unit!='mm' or not src or bad.search(src):continue
 vals=[]
 for v in (r.corolla,r.corolla_MIN,r.corolla_MAX):
  if v!='':
   try:vals.append(float(v))
   except ValueError:vals.append(-1)
 if not vals or not all(0<=v<=500 for v in vals):continue
 states={bin(v) for v in vals}
 if len(states)!=1:continue
 add(n,'tube_depth_class',next(iter(states)),'https://doi.org/10.5281/zenodo.6963646#raw-row-'+str(i+2),fsha,'raw corolla depth (mm), exact source species, range confined to original category',{k:str(r[k]) for k in ['species_name_reference','species','corolla','corolla_MIN','corolla_MAX','corolla_unit','corolla_references']})
(p/'reviewed_morphology.json').write_text(json.dumps(m,indent=2))
print('Keasar rows',len(a),'matched exact names',sum(a.Species.str.replace('_',' ').isin(names)),'FloRes rows',len(b))
print(C.Counter((r['citation'].split('#')[0],r['trait']) for r in m))
