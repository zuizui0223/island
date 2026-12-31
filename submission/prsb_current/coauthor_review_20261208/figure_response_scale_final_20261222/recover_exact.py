"""Exact source restoration for Fig4/5. Private inputs stay local; only grouped display values exported."""
from pathlib import Path
import hashlib,json,sys
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.special import expit
OUT=Path('final_figures');ROOT=Path('restored');A=Path('old_package/AGGREGATE_RESULTS');P=Path('private')
sys.path.insert(0,str(ROOT/'scripts'))
import chapter1_flower_axis_decoupling as pair
src=(OUT/'recover.py').read_text()
exec(src[src.index('def covcluster'):src.index('report={};plots={}')])
paths={'ledger':P/'direct_only_trait_ledger.csv.gz','flora':ROOT/'work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz','geography':ROOT/'results/geography_20260924/corrected_geography_covariates.csv'}
hashes={k:pair.digest(v) for k,v in paths.items()}
assert hashes==pair.LOCK,hashes
assert pair.digest(P/'original.zip')=='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
geo=pd.read_csv(paths['geography'],dtype={'island_id':str});flora=pd.read_csv(paths['flora'],dtype={'island_id':str});ledger=pd.read_csv(paths['ledger'],dtype=str)
d,M,K,gcode=pair.make_frame(flora,pair.trait_pairs(ledger),geo,'all_recorded')
p=d[(d.analysis_regime=='tropical')&d.deep_n.ge(5)&d.shallow_n.ge(5)&d.carrier_n.ge(10)].sort_values('mi')
nsp=int(np.count_nonzero(np.asarray(M[p.mi.to_numpy(int)].sum(0)).ravel()))
X,j=pair.design(p);cc=np.asarray(M[p.mi.to_numpy(int)]@K);g=p.spatial_block.to_numpy(str)
assert (len(p),nsp,len(set(g)))==(257,718,66),(len(p),nsp,len(set(g)))
ref4=pd.read_csv(A/'Table_S8c_depth_specific_components.csv').query("roster=='none'")
f4=[];receipt=[]
for k,metric in enumerate(['radial_given_deep','radial_given_shallow_open','deep_minus_shallow']):
 y=cc[:,0]/cc[:,:2].sum(1)-cc[:,2]/cc[:,2:].sum(1) if k==2 else cc[:,2*k]/cc[:,2*k:2*k+2].sum(1)
 b,V=ols(X,y,g);ref=ref4[ref4.metric.eq(metric)].iloc[0];se=np.sqrt(V[j,j]);q=t.ppf(.975,len(set(g))-1)
 assert np.allclose([b[j],se,b[j]-q*se,b[j]+q*se],[ref.beta,ref.se,ref.ci_low,ref.ci_high],rtol=1e-8,atol=1e-10)
 receipt.append(dict(metric=metric,n=len(p),species=nsp,blocks=len(set(g)),beta=float(b[j]),se=float(se),exact=True))
 v=modelcurves(X,y,b,V,j,p[pair.DIST].to_numpy(),g,scale=100);v.update(metric=metric,beta=float(b[j]),se=float(se));f4.append(v)
# Exact SC/autonomy conditioned panels in Figure 4c, including the matched unadjusted slope.
from chapter1_flower_axis_h2 import AUDIT_SHA,build_scores,aggregate
audit=ROOT/'work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz'
assert pair.digest(audit)==AUDIT_SHA
scores=build_scores(pd.read_csv(audit,dtype=str))
scores['SC']=scores.self_incompatibility;scores['autonomy']=scores.autonomous_selfing_capacity
carrier=flora.loc[flora.accepted_species.isin(pair.trait_pairs(ledger).index)]
refc=pd.read_csv(A/'Table_S8c_depth_specific_components.csv')
for key in ['SC','autonomy']:
 z=p.merge(aggregate(carrier,scores,key),left_on='island_id',right_index=True,how='left',validate='one_to_one').loc[lambda x:x.score_n.ge(10)].dropna(subset=['score'])
 X,j=pair.design(z);g=z.spatial_block.to_numpy(str);cc=np.asarray(M[z.mi.to_numpy(int)]@K)
 y=cc[:,0]/cc[:,:2].sum(1)-cc[:,2]/cc[:,2:].sum(1)
 X2=np.column_stack([X,z.score.to_numpy(float)-z.score.mean()])
 b,V=ols(X2,y,g);a,W=ols(X,y,g)
 ref=refc[(refc.roster=='pair_carriers')&(refc.score==key)&(refc.metric=='deep_minus_shallow')].iloc[0]
 assert len(z)==ref.islands and len(set(g))==ref.blocks and np.allclose([b[j],np.sqrt(V[j,j])],[ref.beta,ref.se],atol=1e-10,rtol=1e-8)
 receipt.append(dict(metric='deep_minus_shallow',condition=key,n=len(z),blocks=len(set(g)),beta=float(b[j]),se=float(np.sqrt(V[j,j])),matched_baseline=float(a[j]),exact=True))
print('F4 exact',receipt,flush=True)
f4out=receipt.copy()
# H4 exact plant ledger and verified public geography match.
match=pd.read_csv(OUT/'public_bee_match.csv',dtype={'island_id':str}).merge(geo,on='island_id',validate='one_to_one');assert len(match)==225
ref=json.loads((A/'H4_MATCHED_LINK_PANELS.json').read_text())['panels']
C=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
l=ledger[ledger.evidence_quality.isin(['high','medium'])&ledger.evidence_scope.eq('species_direct')].copy()
z=match.copy();f=flora[flora.island_id.isin(match.island_id)]
for name,trait,positive,negative in [('depth','tube_depth_class',['absent_or_open','shallow'],['deep']),('sc','self_incompatibility',['SC'],['SI'])]:
 v=l[l.trait_name.eq(trait)&l.normalized_value.isin(positive+negative)][['accepted_species','normalized_value']].copy();assert v.accepted_species.is_unique
 v['y']=v.normalized_value.isin(positive).astype(float)
 j=f.merge(v[['accepted_species','y']],on='accepted_species',validate='many_to_one')
 ag=j.groupby('island_id').y.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
 z=z.merge(ag,on='island_id',how='left',validate='one_to_one')
panels=[];rec5=[]
for region in ['northern_midlatitude','tropical']:
 for sc in [False,True]:
  d=z[z.analysis_regime.eq(region)&z.depth_n.ge(10)].copy()
  if sc:d=d[d.sc_n.ge(10)]
  d['bee']=np.log10(d.FinalRichNat+1);d['effort']=np.log10(d.coverage_adj+.01)
  cols=C+['effort']+(['sc'] if sc else [])+['bee'];d=d.dropna(subset=cols+['depth','spatial_block']).sort_values('island_id')
  raw=d.bee.to_numpy();y=d.depth.to_numpy();g=d.spatial_block.to_numpy(str)
  Xd=d[cols].to_numpy();Xs=(Xd-Xd.mean(0))/Xd.std(0);Xs[:,-1]*=Xd[:,-1].std();X=np.column_stack([np.ones(len(d)),Xs]);b,V=ols(X,y,g)
  a,W=ols(X[:,:-1],raw,g);c,U=ols(X[:,:-1],y,g)
  old=next(v for v in ref if v['spec']=='primary' and v['region']==region and v['sc_conditioned']==sc)
  good=len(d)==old['n'] and len(set(g))==old['blocks']
  for coef,variance,key,j in [(b,V,'bee_given_distance',-1),(b,V,'distance_with_bee',1),(a,W,'upstream',1),(c,U,'distance_without_bee',1)]:
   good &= np.allclose([coef[j],np.sqrt(variance[j,j])],[old[key]['beta'],old[key]['se']],rtol=1e-8,atol=1e-10)
  info=dict(region=region,sc=sc,n=len(d),blocks=len(set(g)),beta=float(b[-1]),se=float(np.sqrt(V[-1,-1])),upstream=float(a[1]),exact=bool(good));print(info,flush=True);rec5.append(info)
  assert good,(info,old)
  pp=modelcurves(X,y,b,V,X.shape[1]-1,raw,g,scale=100,bins=4);pp.update(region=region,sc=sc,beta=float(b[-1]),se=float(np.sqrt(V[-1,-1])))
  if not sc:
   q=modelcurves(X[:,:-1],raw,a,W,1,d[C[0]].to_numpy(),g,bins=4);pp['upstream']=q
  panels.append(pp)
# No individual island rows are exported.
def compact(x):
 if isinstance(x,float):return round(x,8)
 if isinstance(x,list):return [compact(v) for v in x]
 if isinstance(x,dict):return {k:compact(v) for k,v in x.items()}
 return x
p=OUT/'response_predictions.json';res=json.loads(p.read_text());res.pop('F4_recovery_sensitivity',None);res['F4']=f4;res['H4']=panels;p.write_text(json.dumps(compact(res),separators=(',',':'))+'\n')
(OUT/'exact_recovery_receipt.json').write_text(json.dumps({'source_archive_sha256':pair.digest(P/'original.zip'),'inputs_sha256':hashes,'bee_match_n':len(match),'fig4':f4out,'fig5':rec5,'all_pass':True},indent=2)+'\n')
