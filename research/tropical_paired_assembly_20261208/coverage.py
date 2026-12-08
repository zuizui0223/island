"""Private preflight, no outcome fits except fixed parent identity check."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path('/tmp/island-tropical-h2')
PINS={'chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a','direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745','geography.csv':'08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7'}
COLS=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4','log_carriers','coverage']
CATEGORIES=('Zoochory','Anemochory','Hydrochory','Autochory')
def norm(s):return ' '.join(str(s).strip().lower().split())
def fnv32(s):
 h=2166136261
 for c in s.encode('utf-8'):h=((h^c)*16777619)&0xffffffff
 return f'{h:08x}'
def prep():
 for p,h in PINS.items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h
 fl=pd.read_csv(ROOT/'chapter1_status_flora.csv.gz',dtype=str,usecols=['island_id','accepted_species','origin_status']);le=pd.read_csv(ROOT/'direct_only_trait_ledger.csv.gz',dtype=str);geo=pd.read_csv(ROOT/'geography.csv',dtype={'island_id':str,'spatial_block':str})
 assert len(fl)==1039757 and fl.island_id.nunique()==4505 and len(geo)==8264 and not fl.duplicated(['island_id','accepted_species']).any()
 traits=['floral_symmetry','tube_depth_class'];z=le.loc[le.trait_name.isin(traits)&le.evidence_scope.eq('species_direct')&le.evidence_quality.isin(['high','medium'])&le.normalized_value.notna(),['accepted_species','trait_name','normalized_value']].copy();z.normalized_value=z.normalized_value.str.strip();z=z[(z.trait_name.eq(traits[0])&z.normalized_value.isin(['actinomorphic','zygomorphic']))|(z.trait_name.eq(traits[1])&z.normalized_value.isin(['absent_or_open','shallow','deep']))];assert not z.duplicated(['accepted_species','trait_name']).any();v=z.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=traits);g=v.index.to_series().str.extract(r'^([A-Z][A-Za-z-]+)\s+[a-z][A-Za-z-]+',expand=False);v=v.loc[g.notna()].copy();v['genus']=g.loc[g.notna()];A=v[traits[0]].eq('actinomorphic').to_numpy(int);O=v[traits[1]].isin(['absent_or_open','shallow']).to_numpy(int);C=np.column_stack([A*(1-O),(1-A)*(1-O),A*O,(1-A)*O]).astype(float)
 q=fl.merge(pd.Series(np.arange(len(v)),index=v.index,name='si'),left_on='accepted_species',right_index=True,validate='many_to_one');ids=sorted(q.island_id.unique());ix=pd.Series(np.arange(len(ids)),index=ids);M=sparse.csr_matrix((np.ones(len(q)),(q.island_id.map(ix),q.si)),shape=(len(ids),len(v)));assert M.nnz==len(q) and np.all(M.data==1);counts=np.asarray(M@C);n=counts.sum(1);d=pd.DataFrame({'island_id':ids,'mi':np.arange(len(ids)),'carrier_n':n,'deep_n':counts[:,:2].sum(1),'shallow_n':counts[:,2:].sum(1)});d['coverage']=d.carrier_n/d.island_id.map(fl.groupby('island_id').size());d['log_carriers']=np.log(d.carrier_n);d=d.merge(geo[['island_id','analysis_regime','spatial_block',*COLS[:6]]],on='island_id',validate='one_to_one');d[COLS]=d[COLS].apply(pd.to_numeric,errors='coerce');d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*COLS,'spatial_block','analysis_regime']);d=d.loc[d.analysis_regime.eq('tropical')&d.spatial_block.astype(str).str.strip().ne('')&d.carrier_n.ge(10)&d.deep_n.ge(5)&d.shallow_n.ge(5)].sort_values('mi').copy();m=M[d.mi.to_numpy(int)];present=np.asarray(m.sum(0)).ravel()>0;v=v.iloc[np.flatnonzero(present)].copy();m=m[:,present];C=C[present];c=np.asarray(m@C);y=c[:,0]/c[:,:2].sum(1)-c[:,2]/c[:,2:].sum(1);x=d[COLS].to_numpy(float);sd=x.std(0);x=(x-x.mean(0))/sd;x[:,0]*=sd[0];X=np.column_stack([np.ones(len(x)),x]);beta=float(np.linalg.lstsq(X,y,rcond=None)[0][1]);assert len(d)==257 and d.spatial_block.nunique()==66 and len(v)==718 and abs(beta-.02762020672544175)<1e-10
 return fl,d,v,m,C,X,beta
if __name__=='__main__':
 fl,d,v,m,C,X,beta=prep();print('parent',len(d),d.spatial_block.nunique(),len(v),beta)
 # Hash-filter only public external source. No hash or protected names in GitHub writes.
 h=sorted(set(fnv32(norm(n)) for n in v.index));assert len(h)==len(v);print(''.join(h))
