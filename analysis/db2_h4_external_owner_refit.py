"""Owner-side refit of H4 with fixed V9/public states plus alternate flora and bee records.
No substitution of observed richness for native richness by nomenclature; all planned scopes reported.
"""
import argparse,pathlib as P,json,numpy as np,pandas as pd
from scipy.stats import t
p=argparse.ArgumentParser();p.add_argument('--gift',type=P.Path);p.add_argument('--bee',type=P.Path);p.add_argument('--out',type=P.Path,required=True);a=p.parse_args();g=pd.read_csv('run15/repo/results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});ids=set(open('run15/repo/config/db2_frozen_h1_islands.txt').read().splitlines());g=g[g.island_id.isin(ids)];assert len(g)==4379
f=pd.read_csv('run15/repo/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(ids)];floras={'GBIF':f};b=pd.read_csv('run26/refit_work/bee_match.csv',dtype={'island_id':str});b['bee']=np.log10(b.FinalRichNat+1);b['effort']=np.log10(b.coverage_adj+.01);bees={'Marshall_native':b[['island_id','bee','effort']]};support={}
if a.gift:
 q=pd.read_csv(a.gift);c=pd.read_csv('run29/gift_owner/gift_crosswalk.csv',dtype={'island_id':str});q=q[q.native.eq(1)&~q.quest_native.eq(1)&~q.questionable.eq(1)].copy();q['species']=q.work_species.str.strip();q=q[q.species.str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+',na=False)];q=q.merge(c[['entity_ID','island_id']],on='entity_ID',validate='many_to_one');q=q[['island_id','species']].drop_duplicates();floras['GIFT_native']=q;support['gift_native_pairs']=len(q);support['gift_islands']=q.island_id.nunique()
if a.bee:
 q=pd.read_csv(a.bee,dtype={'island_id':str});assert q[['scope','island_id']].duplicated().sum()==0
 for s,x in q.groupby('scope'):
  for e in ['observed_richness','rarefied50','rarefied100']:
   z=x[x.records.ge(50)].dropna(subset=[e]).copy();z['bee']=np.log10(z[e]+1);z['effort']=np.log10(z.records+1);bees[f'BeeBDC_{s}_{e}']=z[['island_id','bee','effort']]
paths={'v9_all':'run19/work/owner_all_candidate.json','v9_direct_plus_source':'run19/work/owner_direct_plus_source.json','public_expanded':'run15/basework/states.json'};cols=['log_distance_to_continent_km','log_island_area_km2',*['climate_pc'+str(i) for i in range(1,5)],'effort','sc','bee'];out=[]
def bin(a,tr,pos,neg):return {r['accepted_species']:int(st<=pos) for r in a if r['trait_name']==tr and r['resolved_for_primary'] and (st:=set(r['canonical_signature'].split('|'))) and (st<=pos or st<=neg)}
def agg(f,val,name):
 q=f[f.species.isin(val)].copy();q['v']=q.species.map(val);return q.groupby('island_id').v.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
for s,fn in paths.items():
 a0=json.load(open(fn));D=bin(a0,'tube_depth_class',{'absent_or_open','shallow'},{'deep'});S=bin(a0,'self_incompatibility',{'SC'},{'SI'})
 for fl,ff in floras.items():
  t0=g.merge(agg(ff,D,'depth'),on='island_id').merge(agg(ff,S,'sc'),on='island_id');t0=t0[t0.depth_n.ge(10)&t0.sc_n.ge(10)]
  for be,bb in bees.items():
   for cohort in ['all_eligible','Marshall_matched']:
    t1=t0.merge(bb,on='island_id');t1=t1[t1.island_id.isin(b.island_id)] if cohort=='Marshall_matched' else t1
    for r in ['northern_midlatitude','tropical']:
     q=t1[t1.analysis_regime.eq(r)].dropna(subset=cols+['spatial_block','depth']);n=len(q);G=q.spatial_block.to_numpy(str);ng=len(set(G));o=dict(scope=s,flora=fl,bee=be,cohort=cohort,region=r,n=n,blocks=ng,median_depth_n=float(q.depth_n.median()) if n else None)
     if n<50 or ng<10:out.append(dict(o,status='insufficient_original_gate'));continue
     X=q[cols].to_numpy(float);sd=X.std(0);X=(X-X.mean(0))/sd;X[:,-1]=q.bee-q.bee.mean();X=np.column_stack([np.ones(n),X]);
     if np.linalg.matrix_rank(X)<X.shape[1]:out.append(dict(o,status='rank_deficient'));continue
     B=np.linalg.inv(X.T@X);y=q.depth.to_numpy();beta=B@X.T@y;U=X*(y-X@beta)[:,None];u=np.array([U[G==j].sum(0) for j in np.unique(G)]);V=B@u.T@u@B*ng/(ng-1)*(n-1)/(n-len(beta));b0=float(beta[-1]);se=float(np.sqrt(V[-1,-1]));out.append(dict(o,status='fit',beta=b0,se=se,p=float(2*t.sf(abs(b0/se),ng-1)),ci=[b0-t.ppf(.975,ng-1)*se,b0+t.ppf(.975,ng-1)*se]))
a.out.write_text(json.dumps(dict(support=support,models=out),indent=2)+'\n')
