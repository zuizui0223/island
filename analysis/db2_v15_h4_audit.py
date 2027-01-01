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
for scope,fn in [('all','owner_all_candidate.json'),('direct','owner_direct_plus_source.json')]:
 D={};S={};raw={}
 for v,f in versions.items():
  a=pd.DataFrame(json.load(open(f+'/work/'+fn)));raw[v]=states(a,'tube_depth_class');D[v]=binary(raw[v],{'absent_or_open','shallow'},{'deep'});S[v]=binary(states(a,'self_incompatibility'),{'SC'},{'SI'})
  del a
 # crossed background with all four depth versions and earlier/later SC, plus own original.
 ds={f'{v}_depth__{s}_SC':join(D[v],S[s]) for v in versions for s in ('v11','v14')};ds.update({f'{v}_native':join(D[v],S[v]) for v in versions})
 common=set.intersection(*(set(d.island_id) for d in ds.values()))
 for label,d in ds.items():
  for region in ['northern_midlatitude','tropical']:
   w=d[d.island_id.isin(common)&d.analysis_regime.eq(region)]
   for adjust in [False,True]:results.append(dict(scope=scope,kind='common_version',scenario=label,region=region,adjust_sc=adjust,**fit(w,adjust)))
 # Provenance categories defined for every eligible V14 tube state, regardless of source age.
 cls={};nv={};src_count=C.Counter()
 for n,x in raw['v14'].items():
  if n not in D['v14']:continue
  evidence=num.get(n,[]);bs={q[0] for q in evidence};agree=bs=={x} and n not in crossing
  if agree:
   cls[n]='concordant_numeric_report';nv[n]=float(np.median([q[1] for q in evidence]));src_count.update(set(q[2] for q in evidence))
  elif evidence or n in crossing:cls[n]='numeric_evidence_conflicts_or_crosses_bins'
  elif n in struct and x=='absent_or_open':cls[n]='documented_structural_absence_no_numeric'
  else:cls[n]='unresolved_legacy_provenance'
 provenance[scope]={'species_by_provenance':dict(C.Counter(cls.values())),'numeric_sources_may_overlap':dict(src_count),'numeric_positive_length_species':sum(v>0 for v in nv.values()),'numeric_zero_species':sum(v==0 for v in nv.values())}
 # Source-layer composition on the same common support; diagnostic return counts by added key.
 for v0,v1 in zip(list(versions)[:-1],list(versions)[1:]):
  add=set(D[v1])-set(D[v0]);drop=set(D[v0])-set(D[v1]);changed={n for n in set(D[v0])&set(D[v1]) if D[v0][n]!=D[v1][n]}
  delta={'scope':scope,'from':v0,'to':v1,'new_binary':len(add),'new_shallow_open':sum(D[v1][n] for n in add),'new_deep':sum(1-D[v1][n] for n in add),'dropped':len(drop),'changed_existing_binary':len(changed)}
  deltas.append(delta)
 # independently defined panels; use identical island set within panel pair (all vs subset).
 exclusions={n for n,c in cls.items() if c=='documented_structural_absence_no_numeric'}
 panels={'numeric_concordant_binary':{n:D['v14'][n] for n in nv},'documented_structural_absence_excluded':{n:x for n,x in D['v14'].items() if n not in exclusions},'numeric_positive_length_binary':{n:D['v14'][n] for n,v in nv.items() if v>0},'numeric_continuous_log1p_mm':{n:float(np.log1p(v)) for n,v in nv.items()}}
 for name,vals in panels.items():
  sub=join(vals,S['v14']);full=ds['v14_native'];co=set(sub.island_id)&set(full.island_id)
  for region in ['northern_midlatitude','tropical']:
   for label,w in [(name,sub),('full_on_'+name+'_islands',full)]:
    w=w[w.island_id.isin(co)&w.analysis_regime.eq(region)]
    results.append(dict(scope=scope,kind='provenance_panel',scenario=label,region=region,adjust_sc=True,**fit(w)))
 # Composition of H4 species occurrences on matched islands, no species names exposed.
 f=flora[flora.island_id.isin(common)&flora.accepted_species.isin(cls)].copy();f['class']=f.accepted_species.map(cls);f=f.merge(match[['island_id','analysis_regime']],on='island_id',validate='many_to_one')
 provenance[scope]['matched_species_island_occurrences_by_region']=[dict(region=a,provenance=b,n=int(c)) for (a,b),c in f.groupby(['analysis_regime','class']).size().items()]
out={'definition':'concordant numeric report available, not verified selected-record lineage; NHM OCR not manual field verification. all known structural absence audited; unknown provenance retained. continuous restricted to binary eligible species, exploratory.','provenance':provenance,'version_deltas':deltas,'models':results}
(p/'receipt/h4_provenance_audit.json').write_text(json.dumps(out,indent=2))
print(json.dumps(provenance,indent=2));print('models',len(results))
