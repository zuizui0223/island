"""Species-exact Minnesota DNR codes. No derived depth from corolla length."""
import pandas as pd,json,pathlib as P,re,hashlib,collections as C
p=P.Path('run25');f=p/'acq/files/004_pollination-guide.xlsx';a=pd.read_excel(f).fillna('')
names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
d={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open('run24/work/owner_direct_plus_source.json'))}
sha=hashlib.sha256(f.read_bytes()).hexdigest()
url='https://files.dnr.state.mn.us/eco/mcbs/pollinators/pollination-guide.xlsx'
morph=[];repro=[]
excluded={'Asteraceae','Apiaceae','Araceae','Cyperaceae','Poaceae','Juncaceae','Typhaceae','Sparganiaceae','Dipsacaceae','Caprifoliaceae','Amaranthaceae','Polygonaceae','Plumbaginaceae'} # inflorescence/display ambiguity
bad_ref=re.compile(r'congener|genus level|family level|related species|personal comm|expert opinion|unpublished|inference|Minnesota Department of Natural Resources',re.I)
def add(out,row,t,state,deriv,fields):
 out.append(dict(species=row['Scientific Name'],trait=t,state=state,citation=url+'#row-'+str(row['Sort']),source_sha256=sha,source_fields={k:str(row[k]) for k in fields},derivation=deriv,reviewed=True))
for _,r in a.iterrows():
 n=r['Scientific Name']
 if n not in names or r['Fern or Fern Ally']=='x' or r['Family Name'] in ['Pinaceae','Cupressaceae','Taxaceae','Ginkgoaceae','Ephedraceae']:continue
 ref=str(r['Compatibility Reference']).strip()
 c=r['Compatibility']
 if ref and not bad_ref.search(ref):
  if c in ['SC','SI']:add(repro,r,'self_incompatibility',c,'explicit DNR species-level compatibility, literature/plant database cited',['Compatibility','Compatibility Reference'])
  if c in ['CL','CL only','CL flowers present','CH/CL','CH and CL flowers','CH and CL']:
   add(repro,r,'autonomous_selfing_capacity','autonomous','documented cleistogamous flowers; ability, not realized mating rate or quantitative autonomous fruit set',['Compatibility','Compatibility Reference'])
 # Open flat access plus independently available radial symmetry: no new symmetry inferred.
 shape=r['Flower Structure'];family=r['Family Name']
 if family not in excluded and shape=='open' and d.get((n,'floral_symmetry'))=='actinomorphic':
  add(morph,r,'floral_form','open_radial','DNR open, generally flat access; existing source-backed radial symmetry; composite displays excluded',['Flower Structure','Family Name'])
 elif shape=='bell':
  add(morph,r,'floral_form','bell_campanulate','DNR fused petals hanging downward, bell structure; not tube depth',['Flower Structure','Family Name'])
 # tube class is tube OR funnel, which are different canonical states; retain uncoded.
 # irregular is not necessarily zygomorphic; whole corolla length is not fused tube length.
(p/'reviewed_morphology.json').write_text(json.dumps(morph,indent=2));(p/'reviewed_reproduction.json').write_text(json.dumps(repro,indent=2))
print('exact names',a['Scientific Name'].isin(names).sum(),'candidates',C.Counter((r['trait'],r['state']) for r in morph+repro))
