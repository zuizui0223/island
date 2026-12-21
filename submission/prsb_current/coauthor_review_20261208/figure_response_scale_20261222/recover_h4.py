"""Compare restored ledger variants to frozen Article A H4; plot only exact replay."""
from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import t
# Reuse common numerical functions without rerunning other hypotheses.
src=Path('final_figures/recover.py').read_text()
exec(src[src.index('def covcluster'):src.index('report={};plots={}')])
R=Path('restored');SRC=R/'work/traitwise/source';OUT=Path('final_figures')
geo=pd.read_csv(R/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
flora=pd.read_csv(SRC/'fixed/canonical/input/chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status'])
match=pd.read_csv(OUT/'public_bee_match.csv').merge(geo,on='island_id',validate='one_to_one')
ref=json.loads(Path('old_package/AGGREGATE_RESULTS/H4_MATCHED_LINK_PANELS.json').read_text())['panels']
C=['log_distance_to_continent_km','log_island_area_km2','climate_pc1','climate_pc2','climate_pc3','climate_pc4']
report=[];out=[]
for filename in [R/'frozen_traits/Chapter1_Database_1.0/direct_species_trait_ledger.csv.gz',SRC/'snapshot/chapter1_trait_ledger_direct_only.csv.gz']:
 l=pd.read_csv(filename,dtype=str);l=l[l.quality.isin(['high','medium'])].copy()
 z=match.copy()
 f=flora[flora.island_id.isin(match.island_id)]
 for name,trait,positive,negative in [('depth','tube_depth_class',['absent_or_open','shallow'],['deep']),('sc','self_incompatibility',['SC'],['SI'])]:
  v=l[l.trait_name.eq(trait)&l.normalized_value.isin(positive+negative)][['accepted_species','normalized_value']].copy();assert v.accepted_species.is_unique
  v['y']=v.normalized_value.isin(positive).astype(float)
  j=f.merge(v[['accepted_species','y']],on='accepted_species',validate='many_to_one')
  g=j.groupby('island_id').y.agg(['size','mean']).rename(columns={'size':name+'_n','mean':name})
  z=z.merge(g,on='island_id',how='left',validate='one_to_one')
 panels=[];passed=True
 for region in ['northern_midlatitude','tropical']:
  for sc in [False,True]:
   d=z[z.analysis_regime.eq(region)&z.depth_n.ge(10)].copy()
   if sc:d=d[d.sc_n.ge(10)]
   d['bee']=np.log10(d.FinalRichNat+1);d['effort']=np.log10(d.coverage_adj+.01)
   cols=C+['effort']+(['sc'] if sc else [])+['bee'];d=d.dropna(subset=cols+['depth','spatial_block']).sort_values('island_id')
   raw=d.bee.to_numpy();y=d.depth.to_numpy();g=d.spatial_block.to_numpy(str)
   Xd=d[cols].to_numpy();Xs=(Xd-Xd.mean(0))/Xd.std(0);Xs[:,-1]*=Xd[:,-1].std();X=np.column_stack([np.ones(len(d)),Xs]);b,V=ols(X,y,g)
   a,W=ols(X[:,:-1],raw,g)
   old=next(v for v in ref if v['spec']=='primary' and v['region']==region and v['sc_conditioned']==sc)
   good=len(d)==old['n'] and len(set(g))==old['blocks'] and np.isclose(b[-1],old['bee_given_distance']['beta'],atol=1e-10) and np.isclose(np.sqrt(V[-1,-1]),old['bee_given_distance']['se'],atol=1e-10) and np.isclose(a[1],old['upstream']['beta'],atol=1e-10)
   passed&=good
   info={'ledger':filename.name,'region':region,'sc':sc,'n':len(d),'expected_n':old['n'],'beta':float(b[-1]),'expected_beta':old['bee_given_distance']['beta'],'upstream':float(a[1]),'expected_upstream':old['upstream']['beta'],'pass':bool(good)}
   print(info,flush=True);report.append(info)
   p=modelcurves(X,y,b,V,X.shape[1]-1,raw,g,scale=100,bins=4)
   p.update(region=region,sc=sc,beta=float(b[-1]),se=float(np.sqrt(V[-1,-1])))
   if not sc:
    q=modelcurves(X[:,:-1],raw,a,W,1,d[C[0]].to_numpy(),g,bins=4)
    p['upstream']=q
   panels.append(p)
 if filename.name=='direct_species_trait_ledger.csv.gz':
  p=OUT/'H4_sensitivity_predictions.json';p.write_text(json.dumps(panels,indent=2,allow_nan=False))
 if passed:out=panels;break
(OUT/'H4_recovery_receipt.json').write_text(json.dumps(report,indent=2))
if out:
 p=OUT/'response_predictions.json';v=json.loads(p.read_text());v['H4']=out;p.write_text(json.dumps(v,indent=2,allow_nan=False))
