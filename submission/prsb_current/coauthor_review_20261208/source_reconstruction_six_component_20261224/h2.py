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


sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent/"source_reconstruction_full_flora_refit_20261224"))
from source_subset import resolve
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
from island_v2.chapter1_v14_h2_decomposition import _clustered_ols,_bh
import numpy as np
root=pathlib.Path(sys.argv[2]);shards=pathlib.Path(sys.argv[3])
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
# Load separately source-derived candidates, no original trait states used.
additional=json.loads((root/"extra"/"extra.json").read_text())
def augmented(cut):
    z=dict(expanded)
    for n,v in additional["form"].items():z[(n,"floral_form")]={v}
    for n,v in additional["mating"][cut].items():z[(n,"mating_system")]={v}
    return z

reference=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
geo=pathlib.Path("results/geography_20260924/corrected_geography_covariates.csv")
assert hashlib.sha256(reference.read_bytes()).hexdigest()=="ae33ad190a3f029bc625525a547b50dee532a0ab4137f98efc3d8f84b6a1216d"
assert hashlib.sha256(geo.read_bytes()).hexdigest()=="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
flora=pd.read_csv(reference,usecols=["island_id","species"],dtype=str).rename(columns={"species":"accepted_species"})
assert len(flora)==1039757
rr=[];idxs=[]
for p in sorted(shards.glob("flora-shard-*/block_receipts.json")):
    rr.extend(json.loads(p.read_text()));idxs.append(np.load(p.parent/"matched_indices.npy"))
assert len(rr)==103 and len({a["key"] for a in rr})==103
idx=np.unique(np.concatenate(idxs));assert len(idx)==1038643
g=pd.read_csv(geo,dtype={"island_id":str})
cfg=yaml.safe_load(open("config/chapter1_v14_h2_decomposition.yml"))
sy=yaml.safe_load(open("config/chapter1_pr138_pollination_syndromes.yml"))
original=pd.read_csv("results/h2_complete_selfing_corrected_20261003/h2_complete_selfing_sensitivity.csv")
original=original[original.variant.eq("direct_min2_baseline_reconstruction")].set_index("context")
# Use original scoring code and weights. Only 2 of 3 components exist for each axis.
# Minimum 2 is primary reduced-axis test; minimum 1 is a wider but different sensitivity.
rows=[];support=[]
for sc,roster,st,minimum in [
 ("reduced_min2_103_primary",flora.iloc[idx],expanded,2),
 ("six_component_cut02_min2_103_primary",flora.iloc[idx],augmented("0.2"),2),
 ("six_component_cut01_min2_103_primary",flora.iloc[idx],augmented("0.1"),2),
 ("six_component_cut02_min2_reference",flora,augmented("0.2"),2),
 ("six_component_cut02_min3_103_primary",flora.iloc[idx],augmented("0.2"),3)
]:
    audit=pd.DataFrame([{"accepted_species":n,"trait_name":t,"canonical_signature":"|".join(sorted(v)),"resolved_for_primary":True} for (n,t),v in st.items()])
    ss=build_species_score(audit,sy["syndromes"]["selfing_core"],minimum_informative_traits=minimum,require_all=False)
    aa=build_species_score(audit,sy["syndromes"]["generalized_accessible"],minimum_informative_traits=minimum,require_all=False)
    sr=aggregate_island_score(roster,ss,score_name="reproductive")
    ar=aggregate_island_score(roster,aa,score_name="accessibility")
    joined=sr.merge(ar,on="island_id",how="inner").merge(g,on="island_id",how="inner",validate="one_to_one")
    support.append({"scope":sc,"selfing_species":int(ss.score.notna().sum()),"accessibility_species":int(aa.score.notna().sum()),"selfing_islands":len(sr),"accessibility_islands":len(ar),"common_islands":len(joined)})
    geography=cfg["geography_column"];cluster=cfg["cluster_column"];cov=cfg["baseline_covariates"]
    for context in cfg["contexts"]:
        w=joined[joined[cfg["context_column"]].eq(context)].copy().dropna(subset=["accessibility","reproductive",geography,*cov,cluster])
        w=w[w[cluster].astype(str).ne("")]
        for conditional in (False,True):
            pred=[geography,*cov]+(["reproductive"] if conditional else [])
            result=_clustered_ols(w,response="accessibility",predictors=pred,cluster_column=cluster)
            a={"scope":sc,"context":context,"conditional":conditional,"status":result["status"],"n_islands":result.get("n_islands",0),"n_clusters":result.get("n_clusters",0)}
            if result["status"]=="fit":
                b=result["coefficients"].get("z_"+geography,{});a.update(distance_estimate=b.get("estimate"),distance_se=b.get("se"),distance_p=b.get("p"))
                if conditional:
                    b=result["coefficients"].get("z_reproductive",{});a.update(selfing_estimate=b.get("estimate"),selfing_p=b.get("p"))
            a.update(original_min2_distance_estimate=float(original.loc[context,"distance_estimate"]),original_min2_distance_p=float(original.loc[context,"distance_p"]))
            rows.append(a)
            print("H2_FIT",sc,context,conditional,a["status"],a.get("distance_estimate"),flush=True)
res=pd.DataFrame(rows)
res["distance_q_within_four_contexts"]=np.nan
for (sc,conditional),x in res.groupby(["scope","conditional"]):
    res.loc[x.index,"distance_q_within_four_contexts"]=_bh(x.distance_p)
res.to_csv(out/"h2_reconstruction_comparison.csv",index=False)
receipt={"supports":support,"results":json.loads(res.to_json(orient="records")),"scope":"Expanded source-derived axes: Goodwillie mating class and NHM floral form; parallel reduced comparator and threshold sensitivity; not original trait ledger. Original weights and minimum-two scoring, equal island weight and cluster OLS. Nominal and within-four-context BH; original full 8-test H2 family not reproduced. Shared island support for adjusted/unadjusted fits. Original archive reference and 103-archive intersection separately. No restricted species-level output, no exact original H2 certification."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("H2_SIX_COMPONENT_REFIT_RECEIPT "+json.dumps(receipt),flush=True)
