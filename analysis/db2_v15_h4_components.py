"""H4 source provenance, same island support, all source-layer comparisons.
Numeric evidence concordance ≠ proof of primary-source origin. Legacy unknown retained.
No selection by p-value; all scenarios reported.
"""
import json,pathlib as P,pandas as pd,numpy as np,collections as C
from scipy.stats import t
p=P.Path('run26');root=P.Path('run15/repo')
g=pd.read_csv(root/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});ids=set((root/'config/db2_frozen_h1_islands.txt').read_text().splitlines());assert len(ids)==4379
flora=pd.read_csv(root/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'});flora=flora[flora.island_id.isin(ids)]
match=pd.read_csv('v5/reference/bee_match.csv',dtype={'island_id':str}).merge(g,on='island_id',validate='one_to_one');match=match[match.island_id.isin(ids)]
COV=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
def bin(v):return 'absent_or_open' if v<=1 else 'shallow' if v<=5 else 'intermediate' if v<=15 else 'deep'
def states(a,trait):
 return dict(a.loc[a.trait_name.eq(trait),['accepted_species','canonical_signature']].itertuples(index=False,name=None))
def binary(vals,pos,neg):
 return {n:int(s<=pos) for n,x in vals.items() if (s:=set(x.split('|'))) and (s<=pos or s<=neg)}
def addnum(n,vals,src):
 if vals and all(np.isfinite(v) and 0<=v<=500 for v in vals):
  c={bin(v) for v in vals}
  if len(c)==1:num[n].append((next(iter(c)),float(np.mean(vals)),src))
  else:crossing.add(n)
num=C.defaultdict(list);crossing=set();struct=C.defaultdict(set)
a=pd.read_csv('run15/basework/nhm_extended_measurements.csv.gz');a=a[a.trait.eq('tube_length_mm')]
for r in a.itertuples():
 try:addnum(r.accepted_species,[float(v) for v in json.loads(r.value)],'NHM_OCR')
 except (ValueError,TypeError):pass
# Verified original manual observations and published numeric rows; not broad regex flora extraction.
for folder in ['run22','run24','run25']:
 for r in json.load(open(folder+'/receipt/new_evidence_ledger.json')):
  if r['trait']!='tube_depth_class':continue
  n=r['species'];d=r.get('derivation','');fields=r.get('source_fields',{})
  if d.startswith('structurally'):struct[n].add(folder)
  if 'range_mm' in r:
   addnum(n,r['range_mm'],'reviewed_flora_range')
  if 'published corolla tube length (mm)' in d:
   try:addnum(n,[float(fields['Tube_length'])],'Keasar_2025')
   except (ValueError,KeyError):pass
  if 'raw corolla depth (mm)' in d:
   try:addnum(n,[float(fields[k]) for k in ['corolla','corolla_MIN','corolla_MAX'] if fields.get(k,'')!=''],'FloRes_raw')
   except (ValueError,KeyError):pass
versions={'v11':'run21','v12':'run22','v13':'run24','v14':'run25'};results=[];provenance={};deltas=[]
def aggregate(vals,name):
 d=flora[flora.accepted_species.isin(vals)].copy();d['state']=d.accepted_species.map(vals)
 return d.groupby('island_id').state.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
def join(depth,sc):
 z=match.merge(aggregate(depth,'depth'),on='island_id',how='left').merge(aggregate(sc,'sc'),on='island_id',how='left')
 z['bee']=np.log10(z.FinalRichNat+1);z['effort']=np.log10(z.coverage_adj+.01)
 return z[z.depth_n.ge(10)&z.sc_n.ge(10)].dropna(subset=COV+['effort','sc','bee','depth','spatial_block'])
def fit(d,adjust=True):
 cols=COV+['effort']+(['sc'] if adjust else [])+['bee'];G=d.spatial_block.nunique()
 if G<3 or len(d)<=len(cols)+1:return dict(n=len(d),blocks=G,status='not_testable')
 Xd=d[cols].to_numpy();sd=Xd.std(0)
 if (sd==0).any():return dict(n=len(d),blocks=G,status='constant_predictor')
 Xs=(Xd-Xd.mean(0))/sd;Xs[:,-1]*=sd[-1];X=np.column_stack([np.ones(len(d)),Xs]);y=d.depth.to_numpy();groups=d.spatial_block.to_numpy(str)
 H=np.linalg.pinv(X.T@X);b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b;u=np.array([X[groups==k].T@e[groups==k] for k in np.unique(groups)]);n,k=X.shape;V=H@u.T@u@H*G/(G-1)*(n-1)/(n-k);se=np.sqrt(V[-1,-1]);q=t.ppf(.975,G-1)
 return dict(n=n,blocks=G,status='fit',beta=float(b[-1]),se=float(se),p=float(2*t.sf(abs(b[-1]/se),G-1)),ci_low=float(b[-1]-q*se),ci_high=float(b[-1]+q*se),median_depth_species=float(d.depth_n.median()),median_sc_species=float(d.sc_n.median()))
import yaml
sy=yaml.safe_load((root/'config/chapter1_pr138_pollination_syndromes.yml').read_text())['syndromes']['generalized_accessible']['traits']
def get_sets(v):return set(v['preferred']),set(v['opposed'])
rows=[]
for scope,fn in [('all','owner_all_candidate.json'),('direct','owner_direct_plus_source.json')]:
 a=pd.DataFrame(json.load(open('run25/work/'+fn)));sc=binary(states(a,'self_incompatibility'),{'SC'},{'SI'});panels={}
 for k,v in sy.items():
  pos,neg=get_sets(v);vals=binary(states(a,k),pos,neg);panels[k]=join(vals,sc)
 common=set.intersection(*(set(d.island_id) for d in panels.values()))
 for k,d in panels.items():
  for region in ['northern_midlatitude','tropical']:
   for support in ['all_eligible','common_three_traits']:
    w=d[d.analysis_regime.eq(region)];w=w[w.island_id.isin(common)] if support=='common_three_traits' else w
    rows.append(dict(scope=scope,trait=k,region=region,support=support,**fit(w)))
 for support in ['all_eligible','common_three_traits']:
  z=[r for r in rows if r['scope']==scope and r['support']==support and r.get('p') is not None]
  if z:
   z.sort(key=lambda r:r["p"]);q=1.0
   for i in range(len(z)-1,-1,-1):q=min(q,z[i]["p"]*len(z)/(i+1));z[i]["bh6"]=q
(p/'receipt/h4_components.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
