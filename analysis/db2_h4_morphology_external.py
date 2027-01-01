"""Source-separated numeric depth evidence; exact names only, no conflict resolution by outcome."""
import json,collections as C,pathlib as P,numpy as np,pandas as pd
from scipy.stats import t
from hashlib import md5
p=P.Path('run29');geo=pd.read_csv('run15/repo/results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});ids=set(open('run15/repo/config/db2_frozen_h1_islands.txt').read().splitlines());fl=pd.read_csv('run15/repo/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);match=pd.read_csv('run26/refit_work/bee_match.csv',dtype={'island_id':str}).merge(geo,on='island_id');match=match[match.island_id.isin(ids)].copy();fl=fl[fl.island_id.isin(match.island_id)];match['bee']=np.log10(match.FinalRichNat+1);match['effort']=np.log10(match.coverage_adj+.01)
sc={r['accepted_species']:int(r['canonical_signature']=='SC') for r in json.load(open('run15/basework/states.json')) if r['trait_name']=='self_incompatibility' and r['canonical_signature'] in ['SC','SI'] and r['resolved_for_primary']}
def agg(vals,name):
 q=fl[fl.species.isin(vals)].copy();q['x']=q.species.map(vals);return q.groupby('island_id').x.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
base=match.merge(agg(sc,'sc'),on='island_id');COV=['log_distance_to_continent_km','log_island_area_km2',*['climate_pc'+str(k) for k in range(1,5)],'effort','sc','bee']
S=C.defaultdict(lambda:C.defaultdict(set));values=C.defaultdict(lambda:C.defaultdict(list))
for folder in ['run25','run26']:
 for r in json.load(open(folder+'/reviewed_morphology.json')):
  if r['trait']!='tube_depth_class':continue
  source=r['citation'].split('#')[0]
  if not any(q in source for q in ['17157828','6963646','25303339']):continue
  S[source][r['species']].add(r['state'])
  f=r.get('source_fields',{})
  for k in ['Tube_length','corolla','corolla_MIN','corolla_MAX','Tube length','Tube_length_mm']:
   try:
    x=float(f[k]);
    if np.isfinite(x) and 0<=x<=500:values[source][r['species']].append(x)
   except (KeyError,ValueError,TypeError):pass
rows=[];meta={}
for source,v in S.items():
 b={k:int(next(iter(st)) in ['absent_or_open','shallow']) for k,st in v.items() if len(st)==1 and next(iter(st)) in ['absent_or_open','shallow','deep']};meta[source]={'species_with_any_depth':len(v),'binary_eligible':len(b),'ambiguous':sum(len(st)>1 for st in v.values())}
 for endpoint,panel in [('binary_shallow',b),('continuous_log1p_mm',{k:float(np.log1p(np.median(x))) for k,x in values[source].items() if x and len(v[k])==1})]:
  if not panel:continue
  d=base.merge(agg(panel,'depth'),on='island_id');d=d[d.sc_n.ge(10)&d.depth_n.ge(10)].dropna(subset=COV+['depth','spatial_block'])
  for region in ['northern_midlatitude','tropical']:
   q=d[d.analysis_regime.eq(region)];n=len(q);G=q.spatial_block.astype(str).to_numpy();ng=len(set(G));o=dict(source=source,endpoint=endpoint,region=region,n=n,blocks=ng,median_depth_species=float(q.depth_n.median()) if n else None)
   if n<50 or ng<10:rows.append(dict(o,status='insufficient_original_gate'));continue
   X=q[COV].to_numpy();sd=X.std(0);X=(X-X.mean(0))/sd;X[:,-1]=q.bee-q.bee.mean();X=np.column_stack([np.ones(n),X]);B=np.linalg.pinv(X.T@X);y=q.depth.to_numpy();beta=B@X.T@y;U=X*(y-X@beta)[:,None];u=np.array([U[G==j].sum(0) for j in np.unique(G)]);V=B@u.T@u@B*ng/(ng-1)*(n-1)/(n-len(beta));b=float(beta[-1]);se=float(np.sqrt(V[-1,-1]));rows.append(dict(o,status='fit',beta=b,se=se,p=float(2*t.sf(abs(b/se),ng-1)),ci=[b-t.ppf(.975,ng-1)*se,b+t.ppf(.975,ng-1)*se]))
(p/'morphology_results.json').write_text(json.dumps(dict(meta=meta,models=rows),indent=2)+'\n');print(json.dumps(dict(meta=meta,models=rows),indent=2))
