"""Diagnostic factorial crossing depth records and other trait records; no selected winner.
H2: same original models, all four regions. H4: fixed same islands with full V15 SC.
Legacy versus newly classifiable taxa within V15 are an explicit independent panel diagnostic,
not interchangeable population estimates. Export only aggregate model matrices.
"""
import sys,pathlib as P,json,numpy as np,pandas as pd,yaml
from scipy.stats import t
root=P.Path(sys.argv[1]).resolve();repo=root/'run15/repo';sys.path.insert(0,str(repo/'src'))
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
from island_v2.chapter1_v14_h2_decomposition import _clustered_ols,_bh
cfg=yaml.safe_load((repo/'config/chapter1_v14_h2_decomposition.yml').read_text());sy=yaml.safe_load((repo/'config/chapter1_pr138_pollination_syndromes.yml').read_text())['syndromes'];g=pd.read_csv(repo/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});geo=cfg['geography_column'];cluster=cfg['cluster_column']
flora=pd.read_csv(repo/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'});ids=set((repo/'config/db2_frozen_h1_islands.txt').read_text().splitlines());flora=flora[flora.island_id.isin(ids)];assert flora.island_id.nunique()==4379
match=pd.read_csv(root/'run26/refit_work/bee_match.csv',dtype={'island_id':str}).merge(g,on='island_id');match=match[match.island_id.isin(ids)].copy();match['bee']=np.log10(match.FinalRichNat+1);match['effort']=np.log10(match.coverage_adj+.01)
H2=[];H4=[];comparisons=[];mom=[]
def score(a,s):return aggregate_island_score(flora,build_species_score(a,sy[s],minimum_informative_traits=2,require_all=False),score_name='reproductive' if s=='selfing_core' else 'accessibility')
def binary(a,trait,pos,neg):
 return {n:int(st<=pos) for n,x in a.loc[a.trait_name.eq(trait),['accepted_species','canonical_signature']].itertuples(index=False,name=None) if (st:=set(x.split('|'))) and (st<=pos or st<=neg)}
def agg(vals,name):
 f=flora[flora.accepted_species.isin(vals)].copy();f['x']=f.accepted_species.map(vals);return f.groupby('island_id').x.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
def pack(X,y,group,label,ix):
 A=X.T@X;b=X.T@y;beta=np.linalg.solve(A,b);u=X*(y-X@beta)[:,None];S=np.array([u[group==j].sum(0) for j in np.unique(group)]);C=S.T@S
 m=dict(label=label,n=len(y),g=len(S),A=A.tolist(),b=b.tolist(),meat=C.tolist(),slope=ix);mom.append(m);inv=np.linalg.inv(A);V=inv@C@inv*len(S)/(len(S)-1)*(len(y)-1)/(len(y)-len(b));return beta,V,len(S)
def stats(b,V,j,df):
 est=float(b[j]);se=float(np.sqrt(V[j,j]));return dict(beta=est,se=se,p=float(2*t.sf(abs(est/se),df)),ci=[est-t.ppf(.975,df)*se,est+t.ppf(.975,df)*se])
for s in ['all','direct']:
 a={v:pd.DataFrame(json.load(open(root/folder/'refit_work'/f'{v}_{s}.json'))) for v,folder in [('v9','run19'),('v15','run26')]}
 for d in ['v9','v15']:
  for other in ['v9','v15']:
   z=pd.concat([a[d][a[d].trait_name.eq('tube_depth_class')],a[other][~a[other].trait_name.eq('tube_depth_class')]],ignore_index=True)
   w=score(z,'selfing_core').merge(score(z,'generalized_accessible'),on='island_id').merge(g,on='island_id');cols=[geo,*cfg['baseline_covariates'],'reproductive']
   tmp=[]
   for r in cfg['contexts']:
    q=w[w.analysis_regime.eq(r)].dropna(subset=['accessibility',*cols,cluster]);q=q[q[cluster].astype(str).ne('')];X=q[cols].to_numpy();X=(X-X.mean(0))/X.std(0);X=np.column_stack([np.ones(len(q)),X]);b,V,G=pack(X,q.accessibility.to_numpy(),q[cluster].to_numpy(str),f'H2:{s}:{d}:{other}:{r}',1);tmp.append(dict(scope=s,depth_version=d,other_version=other,region=r,n=len(q),**stats(b,V,1,G-1)))
   qs=_bh(pd.Series([x['p'] for x in tmp]));H2.extend([dict(x,q_bh4=float(q)) for x,q in zip(tmp,qs)])
 D={v:binary(a[v],'tube_depth_class',{'absent_or_open','shallow'},{'deep'}) for v in a};sc=binary(a['v15'],'self_incompatibility',{'SC'},{'SI'});both=set(D['v9'])&set(D['v15']);new=set(D['v15'])-set(D['v9']);assert all(D['v9'][x]==D['v15'][x] for x in both)
 panels={'v9_original':D['v9'],'v15_all':D['v15'],'v15_legacy_shared':{k:D['v15'][k] for k in both},'v15_newly_classifiable':{k:D['v15'][k] for k in new}}
 z=match.merge(agg(sc,'sc'),on='island_id');
 for panel,val in panels.items():z=z.merge(agg(val,panel),on='island_id',how='left')
 cols=[geo,*cfg['baseline_covariates'],'effort','sc','bee'];z=z[z.sc_n.ge(10)].dropna(subset=cols+[cluster]);
 for r in ['northern_midlatitude','tropical']:
  q=z[z.analysis_regime.eq(r)].copy();q=q[np.logical_and.reduce([q[k+'_n'].ge(10) for k in panels])].copy();X=q[cols].to_numpy();X=(X-X.mean(0))/X.std(0);X[:,-1]=q.bee-q.bee.mean();X=np.column_stack([np.ones(len(q)),X]);grp=q[cluster].to_numpy(str)
  for panel in panels:
   b,V,G=pack(X,q[panel].to_numpy(),grp,f'H4:{s}:{r}:{panel}',X.shape[1]-1);H4.append(dict(scope=s,region=r,panel=panel,n=len(q),n_species=len(panels[panel]),median_species=float(q[panel+'_n'].median()),**stats(b,V,-1,G-1)))
  # exactly paired island difference between newly classified and legacy panels
  b,V,G=pack(X,(q.v15_newly_classifiable-q.v15_legacy_shared).to_numpy(),grp,f'H4:{s}:{r}:new_minus_legacy',X.shape[1]-1);comparisons.append(dict(scope=s,region=r,n=len(q),**stats(b,V,-1,G-1)))
(root/'run27/layer_results.json').write_text(json.dumps(dict(h2=H2,h4=H4,h4_new_minus_legacy=comparisons),indent=2)+'\n');(root/'run27/layer_moments.json').write_text(json.dumps(mom,separators=(',',':'))+'\n')
