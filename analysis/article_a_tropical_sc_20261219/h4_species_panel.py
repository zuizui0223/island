"""Species-specific depth reach × recorded island occurrence, fixed source candidate pools."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from wp import tree,ancestry
base=Path('work/traitwise/source')
fd=np.load('private_detect.npz');rr=np.load('private_redundancy.npz')
ids=fd['ids'];assert len(ids)==276 and np.array_equal(ids,rr['ids'])
raw=pd.read_csv(base/'fixed/canonical/input/chapter1_status_flora.csv.gz')
ranges=pd.read_csv(base.parent/'wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz')
mapping=pd.read_csv(base.parent/'status/resolved/island_tdwg_l3_mapping.csv')
m=raw[raw.island_id.isin(ids)].merge(ranges[['accepted_species','native_l3_codes']].drop_duplicates('accepted_species'),how='left').merge(mapping[['island_id','tdwg_l3_code','tdwg_match_status']].drop_duplicates('island_id'),how='left')
ok=np.array([bool(c) and c in str(x).split('|') for c,x in zip(m.tdwg_l3_code.fillna(''),m.native_l3_codes)])
m['status']=np.where(m.origin_status!='unresolved',m.origin_status,np.where((m.tdwg_match_status=='accepted')&ok,'compatible','unknown'))
m=m[['island_id','accepted_species','status']].drop_duplicates()
assert not m.duplicated(['island_id','accepted_species']).any()
assert hashlib.sha256(Path('nhm_depth.csv').read_bytes()).hexdigest()=='7548836b788ad5c9a3a6eaf382c05646ac2b0be73d889092228a3fba9dea5e0b'
d=pd.read_csv('nhm_depth.csv',low_memory=False)
a,b=[pd.to_numeric(d[k].str.extract(r'^([0-9.]+) cm$')[0],errors='coerce')*10 for k in ['corolla tube min. length [cm]','corolla tube max. length [cm]']]
depth=pd.Series(((a+b)/2).values,index=d.taxon).loc[~d.taxon.duplicated().values]
depth=depth[depth.between(1,100)&(a<=b).values[~d.taxon.duplicated().values]]
d=pd.read_csv(base/'snapshot/chapter1_trait_state_audit_direct.csv.gz')
d=d[(d.trait_name=='tube_depth_class')&d.resolved_for_primary].set_index('accepted_species').canonical_signature
y=d.map({'shallow':1,'deep':0,'intermediate':0}).dropna()
tips,par=tree('WP')
y=y[y.index.str.lower().isin(tips)&y.index.isin(raw.accepted_species)].sort_index()
depth=depth.reindex(y.index).dropna()
print('eligible numeric',len(depth))
nm=pd.DataFrame({'accepted_species':depth.index,'name':depth.index.str.lower(),'depth':depth.values,'class':d.loc[depth.index].values})
nmap=pd.read_csv('private_mainland_name_map.csv.gz')
nm['name']=nm.name.map(nmap.set_index('name').accepted)
nm=nm.dropna(subset=['name'])
# Require one plant name per accepted source taxon; no ambiguous duplicated mappings.
nm=nm[~nm.name.duplicated(keep=False)]
nmap=pd.read_csv('private_mainland_checklist.csv.gz')
r=pd.read_csv('private_mainland_regions.csv').rename(columns={'id':'island_id','tdwg':'area_code_l3'})
cand=r.merge(nmap[nmap.species.isin(set(nm.name))],on='area_code_l3').groupby(['island_id','species'],as_index=False).area_fraction.sum().merge(nm,left_on='species',right_on='name')
cand=cand.merge(m,on=['island_id','accepted_species'],how='left')
# No record is not a confirmed biological absence; documented introductions excluded from risk set.
cand=cand[cand.status.ne('introduced')].copy()
cand['record']=cand.status.notna().astype(int)
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
cand['block']=cand.island_id.map(cov.spatial_block)
cand['island_idx']=pd.Index(ids).get_indexer(cand.island_id)
assert min(cand.island_idx)>=0 and cand.block.notna().all()
cand['depth_idx']=np.rint(cand.depth).astype(int)-1
print('candidate',len(cand),cand.accepted_species.nunique(),cand.island_id.nunique(),cand.record.sum(),cand.status.value_counts().to_dict(),flush=True)
print('varying species',cand.groupby('accepted_species').record.nunique().value_counts().to_dict())
cand.to_csv('private_h4_species_panel.csv.gz',index=False)
