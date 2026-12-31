"""Exact-source Ferrer direct SC/SI extension; no workbook or row-level export."""
import pathlib,sys,json,hashlib,requests,collections as C,pandas as pd,yaml
import xml.etree.ElementTree as ET
from urllib.parse import quote
from island_v2.ferrer_2024_si_traits import download_source_workbook,prepare_ferrer_2024
from island_v2.chapter1_all_data_probability import _prepare
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
temp=out.parent/"ferrer-private";temp.mkdir(exist_ok=True)
source=temp/"source.xlsx";expected="8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"
base="https://pmc-oa-opendata.s3.amazonaws.com/"
def get(url,**kw):
    r=requests.get(url,timeout=(20,120),**kw);r.raise_for_status();return r
try:
    r=get(base,params={"list-type":"2","prefix":"PMC11805948"})
    keys=[x.text for x in ET.fromstring(r.content).findall(".//{*}Contents/{*}Key") if x.text and x.text.lower().endswith("mcae056_suppl_supplementary_data.xlsx")]
    for k in keys:
        raw=get(base+quote(k,safe="/")).content
        if hashlib.sha256(raw).hexdigest()==expected:source.write_bytes(raw);break
except requests.RequestException:pass
if not source.exists():download_source_workbook(source)
assert hashlib.sha256(source.read_bytes()).hexdigest()==expected
# Exact accepted-name reconciliation and original family checks; no live GBIF or fuzzy expansion.
report=prepare_ferrer_2024(source_xlsx=source,master_csv=pathlib.Path("data/v2/staging/gbif/collected/island_taxa.csv"),output_dir=temp/"prepared",resolve_gbif=False)
f=pd.read_csv(temp/"prepared/trait_candidates.csv.gz",dtype=str).fillna("")
assert f.accepted_species.is_unique

# All candidate rows stay on the runner; only region-level model coefficients leave it.
from source_subset import resolve,traits
from island_v2.chapter1_h1_traitwise import fit_trait
import numpy as np
root=pathlib.Path(sys.argv[2]);shards=pathlib.Path(sys.argv[3])
baseline,_=resolve(root)
states,inputs=resolve(root,f)
# Add the previously hash-audited, visually checked regional transcriptions as sensitivity.
master=pd.read_csv("data/v2/staging/gbif/collected/island_taxa.csv",dtype=str).fillna("")
names={n.casefold():n for n in master.accepted_species.unique() if n}
family=master.drop_duplicates("accepted_species").set_index("accepted_species").family.to_dict()
extra=C.defaultdict(set)
base=pathlib.Path("data/v2/external/traits")
p=base/"konno_1999_bagging/konno_1999_bagging_table.csv"
assert hashlib.sha256(p.read_bytes()).hexdigest()=="fef4fe2aa9837f5dfa45b6cc66eeff841a74a977b849bf93efb8ea9e7285db0c"
for a in pd.read_csv(p,dtype=str).to_dict("records"):
    n=names.get(a["source_species"].strip().casefold())
    v=pd.to_numeric(a["bagged_fsr_percent"],errors="coerce");k=pd.to_numeric(a["bagged_n"],errors="coerce")
    if n and pd.notna(v) and pd.notna(k) and k>0 and 0<=v<=100:extra[n].add("autonomous" if v>0 else "absent")
p=base/"yomai_2021_pohnpei/hand_pollination_table_2_1.csv"
assert hashlib.sha256(p.read_bytes()).hexdigest()=="c14cac6d0eccf22faf8ff0e2a99ccb9fc76078f77e16f6d93ebd41b47be5902f"
for a in pd.read_csv(p,dtype=str).fillna("").to_dict("records"):
    if a["include_independent_chapter2"].lower()!="true":continue
    n=names.get(a["accepted_species"].strip().casefold())
    v=pd.to_numeric(a["autonomous_self_mean"],errors="coerce");k=pd.to_numeric(a["hand_self_mean"],errors="coerce")
    if n and family[n].casefold()==a["family"].casefold() and pd.notna(v) and pd.notna(k) and k>0 and v>=0:extra[n].add("autonomous" if v>0 else "absent")
expanded=dict(states)
for n,v in extra.items():
    k=(n,"autonomous_selfing_capacity");w=expanded.get(k,set())|v
    if len(w)==1:expanded[k]=w
    else:expanded.pop(k,None)
assert sum(t=="autonomous_selfing_capacity" for n,t in expanded)==732
reference=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
geo=pathlib.Path("results/geography_20260924/corrected_geography_covariates.csv")
assert hashlib.sha256(reference.read_bytes()).hexdigest()=="ae33ad190a3f029bc625525a547b50dee532a0ab4137f98efc3d8f84b6a1216d"
assert hashlib.sha256(geo.read_bytes()).hexdigest()=="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
flora=pd.read_csv(reference,usecols=["island_id","species"],dtype=str).fillna("")
assert len(flora)==1039757 and not flora.duplicated().any()
rr=[];idxs=[]
for p in sorted(shards.glob("flora-shard-*/block_receipts.json")):
    rr.extend(json.loads(p.read_text()));idxs.append(np.load(p.parent/"matched_indices.npy"))
assert len(rr)==103 and len({a["key"] for a in rr})==103
idx=np.unique(np.concatenate(idxs));assert len(idx)==1038643
g=pd.read_csv(geo,dtype={"island_id":str})

from scipy.stats import t
# Public bee match reconstructed from pinned source by the original script.
match=pd.read_csv(sys.argv[4],dtype={"island_id":str}).merge(g,on="island_id",validate="one_to_one")
assert len(match)==225
frozen=json.loads(pathlib.Path("submission/prsb_current/coauthor_review_20261208/figure_response_scale_final_20261222/exact_recovery_receipt.json").read_text())["fig5"]
COV=["log_distance_to_continent_km","log_island_area_km2","climate_pc1","climate_pc2","climate_pc3","climate_pc4"]
def fit(X,y,groups):
    H=np.linalg.pinv(X.T@X);b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b
    u=np.array([X[groups==k].T@e[groups==k] for k in np.unique(groups)])
    n,p=X.shape;G=len(u)
    V=H@u.T@u@H*G/(G-1)*(n-1)/(n-p)
    return b,V
def coef(b,V,j,G):
    est=float(b[j]);se=float(np.sqrt(max(0,V[j,j])));q=t.ppf(.975,G-1)
    return {"beta":est,"se":se,"ci_low":est-q*se,"ci_high":est+q*se,"p":float(2*t.sf(abs(est/se),G-1)) if se>0 else None}
results=[]
for scope,roster in [("archived_reference",flora),("primary_103",flora.iloc[idx])]:
    z=match.copy()
    for name,trait,pos,neg in [("depth","tube_depth_class",{"absent_or_open","shallow"},{"deep"}),("sc","self_incompatibility",{"SC"},{"SI"})]:
        vals={n:int(bool(v&pos)) for (n,k),v in expanded.items() if k==trait and len(v)==1 and bool(v&(pos|neg))}
        a=roster[roster.species.isin(vals)].copy();a["state"]=a.species.map(vals)
        ag=a.groupby("island_id").state.agg(["size","mean"]).rename(columns={"size":name+"_n","mean":name})
        z=z.merge(ag,on="island_id",how="left",validate="one_to_one")
    for region in ["northern_midlatitude","tropical"]:
        # Preserve threshold and compare SC-adjusted to unadjusted on matched common support as well.
        for sc,common in [(False,False),(False,True),(True,True)]:
            d=z[z.analysis_regime.eq(region)&z.depth_n.ge(10)].copy()
            if common:d=d[d.sc_n.ge(10)]
            d["bee"]=np.log10(d.FinalRichNat+1);d["effort"]=np.log10(d.coverage_adj+.01)
            cols=COV+["effort"]+(["sc"] if sc else [])+["bee"]
            d=d.dropna(subset=cols+["depth","spatial_block"]).sort_values("island_id")
            G=d.spatial_block.nunique();result={"scope":scope,"region":region,"sc":sc,"common":common,"n":len(d),"blocks":G}
            if G<3 or len(d)<=len(cols)+1:result["status"]="not_testable";results.append(result);continue
            raw=d.bee.to_numpy();Y=d.depth.to_numpy();grp=d.spatial_block.to_numpy(str)
            Xd=d[cols].to_numpy();sd=Xd.std(0)
            if (sd==0).any():result["status"]="constant_predictor";results.append(result);continue
            Xs=(Xd-Xd.mean(0))/sd;Xs[:,-1]*=sd[-1];X=np.column_stack([np.ones(len(d)),Xs])
            b,V=fit(X,Y,grp);a,W=fit(X[:,:-1],raw,grp);c,U=fit(X[:,:-1],Y,grp)
            result.update(status="fit",bee_given_distance=coef(b,V,-1,G),distance_with_bee=coef(b,V,1,G),upstream=coef(a,W,1,G),distance_without_bee=coef(c,U,1,G),original=next(k for k in frozen if k["region"]==region and k["sc"]==sc))
            results.append(result);print("H4_FIT",scope,region,sc,common,len(d),result["bee_given_distance"],flush=True)
receipt={"public_match_n":len(match),"results":results,"scope":"Pinned public Marshall match; original thresholds and CR1 t uncertainty. Source-reconstructed SC and tube depth; not exact original trait ledger. Equal-island associations, not functional replacement or causal service."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("H4_SOURCE_REFIT_RECEIPT "+json.dumps(receipt),flush=True)
