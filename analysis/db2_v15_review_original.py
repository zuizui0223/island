"""Ishii original species/site observations; shared Keasar lineage, not independent validation."""
import pandas as pd,numpy as np,json,pathlib as P,collections as C,hashlib
p=P.Path('run26');f=p/'acq/files/ishii_DataSheet.xlsx'
a=pd.read_excel(f,sheet_name='Sheet S4');s=pd.read_excel(f,sheet_name='Sheet S1')
b=pd.read_csv('run25/secondary/files/keasar_meta_Flower_trait_lookup.csv',encoding='latin1');b=b[b.Source.eq('Ishii et al., 2025')]
a['raw_name']=a.species.str.rsplit('_',n=1).str[0];a['name']=a.raw_name.str.replace('_',' ')
z=a.merge(b,left_on='raw_name',right_on='Species',suffixes=('_raw','_compiled')).dropna(subset=['Tube_length_raw','Tube_length_compiled'])
co=z.groupby('raw_name').apply(lambda q: np.isclose(q.Tube_length_raw,q.Tube_length_compiled,atol=.011).any(),include_groups=False)
assert len(co)==536 and co.all(),'unit scale/lineage mapping needs review'
names=set(pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species']).accepted_species)
sha=hashlib.sha256(f.read_bytes()).hexdigest();out=[]
def bin(v):return 'absent_or_open' if v<=1 else 'shallow' if v<=5 else 'intermediate' if v<=15 else 'deep'
def add(i,r,t,state,deriv):
 out.append(dict(species=r['name'],trait=t,state=state,citation='https://doi.org/10.6084/m9.figshare.25303339.v1#S4-row-'+str(i+2),source_sha256=sha,reviewed=True,derivation=deriv,source_fields={x:str(r[x]) for x in ['species','Site','Tube_length','Symmetry']}))
for i,r in a.iterrows():
 if r['name'] not in names or r['species'] not in set(s.species):continue
 if r.Symmetry in ['actinomorphic','zygomorphic','asymmetric']:add(i,r,'floral_symmetry',r.Symmetry,'species/site exact observed corolla symmetry; no phylogenetic substitute')
 if pd.notna(r.Tube_length) and 0<=r.Tube_length<=500:
  add(i,r,'tube_depth_class',bin(float(r.Tube_length)),'primary numeric floral tube observation; mm scale confirmed by 536 exact taxon overlaps with published Keasar mm compilation (same source lineage, not independent)')
(p/'reviewed_morphology.json').write_text(json.dumps(out,indent=2))
(p/'reviewed_reproduction.json').write_text('[]')
# Pedicularis source file exact match coverage only; do not assume unit not explicit in supplement.
b2=pd.read_csv(p/'acq/files/pedicularis_Supplement_3.txt',sep='\t');b2['name']='Pedicularis '+b2.species
summary={'ishii_rows':len(a),'ishii_species_labels':a.raw_name.nunique(),'exact_species_rows':int(a.name.isin(names).sum()),'exact_species_unique':a.loc[a.name.isin(names),'name'].nunique(),'same_lineage_comparable_species':len(co),'same_scale_with_at_least_one_equal_measurement':int(co.sum()),'candidate_rows_by_trait':dict(C.Counter(r['trait'] for r in out)),'pedicularis_rows':len(b2),'pedicularis_exact_names':int(b2.name.isin(names).sum()),'pedicularis_disposition':'held: supplement gives tube range/mean, not explicit units, no numeric entries added'}
(p/'receipt/original_data_summary.json').write_text(json.dumps(summary,indent=2));print(summary)
