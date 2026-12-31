import json,sys,pathlib,hashlib
import numpy as np,pandas as pd
from chapter1_flower_axis_decoupling import trait_pairs,make_frame,design,estimate,rates,METRICS
from chapter1_flower_axis_h2 import build_scores,aggregate,one_panel
P=pathlib.Path
work,out=map(P,sys.argv[1:3])
flora=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",dtype=str,usecols=["island_id","species"]).rename(columns={"species":"accepted_species"})
ids=set(P("config/db2_frozen_h1_islands.txt").read_text().splitlines());assert len(ids)==4379
flora=flora[flora.island_id.isin(ids)]
geo=pd.read_csv("results/geography_20260924/corrected_geography_covariates.csv",dtype={"island_id":str,"spatial_block":str})
data={}
for scope,f in [("original_direct","owner_direct_original"),("db2_direct_plus_provisional_source","owner_direct_plus_source")]:
 a=pd.DataFrame(json.load(open(work/(f+".json"))))
 z=a[a.trait_name.isin(["floral_symmetry","tube_depth_class"])].copy()
 z=z[~z.canonical_signature.str.contains("|",regex=False)].assign(evidence_scope="species_direct",evidence_quality="medium",normalized_value=lambda x:x.canonical_signature)
 v=trait_pairs(z)
 d,M,C,_=make_frame(flora,v,geo,"all_recorded")
 d=d.loc[d.analysis_regime.eq("tropical")&d.carrier_n.ge(10)&d.deep_n.ge(5)&d.shallow_n.ge(5)].sort_values("island_id")
 cells=np.asarray(M[d.mi.to_numpy(int)]@C)
 deep=cells[:,0]/cells[:,:2].sum(1);shallow=cells[:,2]/cells[:,2:].sum(1)
 y=np.column_stack([deep,shallow,deep-shallow])
 sc=build_scores(a);sc["SC"]=sc.self_incompatibility;sc["autonomy"]=sc.autonomous_selfing_capacity
 for j,k in enumerate(["deep","shallow","difference"]):d[k]=y[:,j]
 data[scope]=(d,sc,len(v))
common=set(data["original_direct"][0].island_id)&set(data["db2_direct_plus_provisional_source"][0].island_id)
report=[]
for scope,(d,sc,nv) in data.items():
 for mode,dd in [("available",d),("shared_islands",d[d.island_id.isin(common)])]:
  X,j=design(dd)
  fit=estimate(X,dd[["deep","shallow","difference"]].to_numpy(),dd.spatial_block.to_numpy(str),j)
  adjusted=one_panel(dd,dd.difference.to_numpy(),aggregate(flora,sc,"min2"),"min2","whole_flora",scope,10)
  report.append(dict(scope=scope,mode=mode,n=len(dd),pair_species=nv,slopes=fit,adjusted=adjusted))
(out/"h2_tropical_paired.json").write_text(json.dumps(report,indent=2)+"\n")
