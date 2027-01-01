"""Replay all archived public/owner scopes, same H4 model, no outcome-dependent choice.
Raw species-level inputs kept local; only aggregate fit results exported.
"""
import pathlib as P,json,numpy as np,pandas as pd
from scipy.stats import t
root=P.Path('run15/repo');g=pd.read_csv(root/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});ids=set((root/'config/db2_frozen_h1_islands.txt').read_text().splitlines());assert len(ids)==4379
fl=pd.read_csv(root/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);fl=fl[fl.island_id.isin(ids)]
match=pd.read_csv('run26/refit_work/bee_match.csv',dtype={'island_id':str}).merge(g,on='island_id',validate='one_to_one');match=match[match.island_id.isin(ids)].copy();match['bee']=np.log10(match.FinalRichNat+1);match['effort']=np.log10(match.coverage_adj+.01);fl=fl[fl.island_id.isin(match.island_id)].copy()
COV=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4','effort']
paths={'public_reference':'run15/basework/baseline_states.json','public_expanded':'run15/basework/states.json','owner_original_all':'run19/work/owner_all_original.json','owner_original_direct':'run19/work/owner_direct_original.json','v9_all':'run19/work/owner_all_candidate.json','v9_direct_plus_source':'run19/work/owner_direct_plus_source.json','v15_all':'run26/work/owner_all_candidate.json','v15_direct_plus_source':'run26/work/owner_direct_plus_source.json'}
def binary(a,trait,pos,neg):
 return {x['accepted_species']:int(st<=pos) for x in a if x['trait_name']==trait and str(x.get('resolved_for_primary',True)).lower()=='true' and (st:=set(x['canonical_signature'].split('|'))) and (st<=pos or st<=neg)}
def agg(vals,name):
 ff=fl[fl.species.isin(vals)].copy();ff['v']=ff.species.map(vals);return ff.groupby('island_id').v.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
D={};meta={};rows=[]
source_map={(x['species'],x['trait']):set(x['sources']) for x in json.load(open('run15/basework/source_sets_web.json'))}
for name,p in paths.items():
 a=json.load(open(p));dep=binary(a,'tube_depth_class',{'absent_or_open','shallow'},{'deep'});sc=binary(a,'self_incompatibility',{'SC'},{'SI'});meta[name]=dict(atomic=len(a),binary_depth_species=len(dep),binary_sc_species=len(sc));D[name]=match.merge(agg(dep,'depth'),on='island_id').merge(agg(sc,'sc'),on='island_id',how='left');
 if name=='public_expanded':
  for panel,test in [('public_NHM_only',lambda z:z=={'NHM'}),('public_NHM_inclusive',lambda z:'NHM' in z),('public_non_NHM',lambda z:'NHM' not in z)]:
   vals={k:v for k,v in dep.items() if test(source_map[(k,'tube_depth_class')])};meta[panel]=dict(binary_depth_species=len(vals),binary_sc_species=len(sc),definition='Source-set composition of resolved public states; same public expanded SC; not independently reconstructed NHM-only states.');D[panel]=match.merge(agg(vals,'depth'),on='island_id').merge(agg(sc,'sc'),on='island_id',how='left')
 del a
for r in ['northern_midlatitude','tropical']:
 for adjust in [False,True]:
  cols=[*COV]+(['sc'] if adjust else [])+['bee'];panels={}
  for name,d in D.items():
   w=d[d.analysis_regime.eq(r)&d.depth_n.ge(10)];w=w[w.sc_n.ge(10)] if adjust else w;panels[name]=w.dropna(subset=cols+['depth','spatial_block'])
  common=set.intersection(*(set(w.island_id) for k,w in panels.items() if k not in ['public_NHM_only','public_NHM_inclusive','public_non_NHM']))
  common_expanded=set.intersection(*(set(w.island_id) for k,w in panels.items() if k!='public_reference' and k not in ['public_NHM_only','public_NHM_inclusive','public_non_NHM']))
  for support in ['native','common_all_scopes','common_expanded_scopes']:
   for name,w in panels.items():
    if support=='common_all_scopes':w=w[w.island_id.isin(common)]
    if support=='common_expanded_scopes':
     if name=='public_reference' or name in ['public_NHM_only','public_NHM_inclusive','public_non_NHM']:continue
     w=w[w.island_id.isin(common_expanded)]
    q=w.sort_values('island_id');G=q.spatial_block.to_numpy(str);ng=len(set(G));n=len(q);o=dict(scope=name,region=r,adjust_sc=adjust,support=support,n=n,blocks=ng,median_depth_species=float(q.depth_n.median()) if n else None)
    if n<=len(cols)+1 or ng<3:rows.append(dict(o,status='not_estimable'));continue
    X=q[cols].to_numpy();sd=X.std(0);assert np.all(sd>0);X=(X-X.mean(0))/sd;X[:,-1]=q.bee-q.bee.mean();X=np.column_stack([np.ones(n),X]);B=np.linalg.pinv(X.T@X);y=q.depth.to_numpy();b=B@X.T@y;u=X*(y-X@b)[:,None];S=np.array([u[G==j].sum(0) for j in np.unique(G)]);V=B@S.T@S@B*ng/(ng-1)*(n-1)/(n-len(b));est=float(b[-1]);se=float(np.sqrt(V[-1,-1]));rows.append(dict(o,status='fit',beta=est,se=se,p=float(2*t.sf(abs(est/se),ng-1)),ci_low=est-t.ppf(.975,ng-1)*se,ci_high=est+t.ppf(.975,ng-1)*se))
P.Path('run28/results.json').write_text(json.dumps(dict(meta=meta,models=rows),indent=2)+'\n')
for x in rows:
 if x['region']=='northern_midlatitude' and x['support']=='native':print(x['scope'],x['adjust_sc'],x['n'],round(x.get('beta',0),5),round(x.get('p',0),5),x['median_depth_species'])
