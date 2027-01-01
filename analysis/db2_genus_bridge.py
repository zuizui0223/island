"""Acquisition-panel diagnostic on shared island x genus cells, no inferred traits.
Equal genus weights within each island; ≥10 shared genera. Descriptive conditional panel comparison.
"""
import pathlib as P,json,numpy as np,pandas as pd
from scipy.stats import t
root=P.Path('run15/repo');g=pd.read_csv(root/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});fl=pd.read_csv(root/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);ids=set((root/'config/db2_frozen_h1_islands.txt').read_text().splitlines());match=pd.read_csv('run26/refit_work/bee_match.csv',dtype={'island_id':str}).merge(g,on='island_id');match=match[match.island_id.isin(ids)].copy();fl=fl[fl.island_id.isin(match.island_id)].copy();fl['genus']=fl.species.str.split().str[0];match['bee']=np.log10(match.FinalRichNat+1);match['effort']=np.log10(match.coverage_adj+.01)
def state(a,tr,pos,neg):return {x['accepted_species']:int(q<=pos) for x in a if x['trait_name']==tr and (q:=set(x['canonical_signature'].split('|'))) and (q<=pos or q<=neg)}
rows=[]
for s in ['all','direct']:
 a9=json.load(open(f'run19/refit_work/v9_{s}.json'));a15=json.load(open(f'run26/refit_work/v15_{s}.json'))
 p={'absent_or_open','shallow'};n={'deep'};old=state(a9,'tube_depth_class',p,n);new=state(a15,'tube_depth_class',p,n);common=set(old)&set(new);added=set(new)-set(old);sc=state(a15,'self_incompatibility',{'SC'},{'SI'});f=fl[fl.species.isin(sc)].copy();f['sc']=f.species.map(sc);scagg=f.groupby('island_id').sc.agg(['size','mean']).rename(columns={'size':'sc_n','mean':'sc'});z=fl[fl.species.isin(common|added)].copy();z['panel']=np.where(z.species.isin(common),'legacy','new');z['shallow']=z.species.map(new);w=z.groupby(['island_id','genus','panel']).shallow.mean().unstack().dropna();isle=w.groupby('island_id').agg(legacy=('legacy','mean'),new=('new','mean'),shared_genera=('new','size'));d=match.merge(isle,on='island_id').merge(scagg,on='island_id');cols=['log_distance_to_continent_km','log_island_area_km2',*['climate_pc'+str(i) for i in range(1,5)],'effort','sc','bee'];d=d[d.shared_genera.ge(10)&d.sc_n.ge(10)].dropna(subset=cols+['spatial_block']);
 for r in ['northern_midlatitude','tropical']:
  q=d[d.analysis_regime.eq(r)];
  if len(q)<=len(cols)+1 or q.spatial_block.nunique()<10:
   rows.append(dict(scope=s,region=r,status='insufficient_common_genus_support',n=len(q),blocks=int(q.spatial_block.nunique()),median_shared_genera=float(q.shared_genera.median()) if len(q) else None));continue
  X=q[cols].to_numpy();X=(X-X.mean(0))/X.std(0);X[:,-1]=q.bee-q.bee.mean();X=np.column_stack([np.ones(len(q)),X]);G=q.spatial_block.to_numpy(str);g=len(set(G));B=np.linalg.inv(X.T@X)
  for label,y in [('legacy',q.legacy),('new',q.new),('new_minus_legacy',q.new-q.legacy)]:
   beta=B@X.T@y.to_numpy();u=X*(y.to_numpy()-X@beta)[:,None];S=np.array([u[G==j].sum(0) for j in np.unique(G)]);V=B@S.T@S@B*g/(g-1)*(len(q)-1)/(len(q)-len(beta));b=float(beta[-1]);se=float(np.sqrt(V[-1,-1]));rows.append(dict(scope=s,region=r,endpoint=label,n=len(q),blocks=g,median_shared_genera=float(q.shared_genera.median()),beta=b,se=se,p=float(2*t.sf(abs(b/se),g-1)),ci=[b-t.ppf(.975,g-1)*se,b+t.ppf(.975,g-1)*se]))
P.Path('run27/genus_results.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
