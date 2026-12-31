"""Independent full native source checklist from pinned rWCVPdata snapshot."""
import hashlib,pyreadr,pandas as pd,numpy as np
from pathlib import Path
for p,h in [('mainland_wcvp_names.rda','162f17d95d59fb1f36dbb8b2b123c65f6286db6f41a75cbc9126c69227180aad'),('mainland_wcvp_distributions.rda','bedc27fcb829c1847561fcb0d97d71d2b5e8b96d6d5e85e8a639d59fdcb71069')]:
    assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
d=pyreadr.read_r('mainland_wcvp_names.rda')['wcvp_names']
valid=d.taxon_rank.eq('Species')&d.taxon_name.str.fullmatch('[A-Z][a-z-]+ [a-z-]+').fillna(False)
n=d.loc[valid,['plant_name_id','taxon_status','taxon_name','accepted_plant_name_id']].copy()
del d
accepted=n[n.taxon_status.eq('Accepted')].set_index('plant_name_id').taxon_name.str.lower()
assert accepted.index.is_unique
# Use only unique mappings, prefer an exact accepted name over a synonym.
mapn=n[n.taxon_status.isin(['Accepted','Synonym'])].copy()
mapn['name']=mapn.taxon_name.str.lower()
mapn['accepted']=mapn.accepted_plant_name_id.map(accepted)
mapn.loc[mapn.taxon_status.eq('Accepted'),'accepted']=mapn.loc[mapn.taxon_status.eq('Accepted'),'name']
mapn=mapn.dropna(subset=['accepted'])[['name','accepted']].drop_duplicates()
ambiguous=mapn.groupby('name').accepted.nunique()
mapn=mapn[mapn.name.map(ambiguous).eq(1)]
mapn=pd.concat([pd.DataFrame({'name':accepted.values,'accepted':accepted.values}),mapn]).drop_duplicates('name')
mapn.to_csv('private_mainland_name_map.csv.gz',index=False)
print('accepted species',len(accepted),'unambiguous name map',len(mapn),flush=True)
d=pyreadr.read_r('mainland_wcvp_distributions.rda')['wcvp_distributions']
d=d[d.introduced.eq(0)&d.extinct.eq(0)&d.location_doubtful.eq(0)&d.area_code_l3.notna()].copy()
d['species']=d.plant_name_id.map(accepted)
d=d.dropna(subset=['species'])[['species','area_code_l3']].drop_duplicates()
d.to_csv('private_mainland_checklist.csv.gz',index=False)
print('native species with range',d.species.nunique(),'records',len(d),flush=True)
