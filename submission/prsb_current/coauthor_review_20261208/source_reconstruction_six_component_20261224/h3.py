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
root=pathlib.Path(sys.argv[2])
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


from scipy.stats import t
from island_v2 import chapter1_h5_glopl_global_distance as gd
from island_v2.chapter1_v14_h4_family_bridge import aggregate_family_cells,fit_global_family_score
from island_v2.chapter1_v14_h4_exact_h2_score_bridge import _name_key
URL="https://raw.githubusercontent.com/idiv-biodiversity/pollen-limitation-data-descriptor/abbe193770981b2c61713e75a0f01e004bdded8e/Output/GloPL.csv"
SHA="264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de"
p=temp/"GloPL.csv";p.write_bytes(get(URL).content)
assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
cfg=gd.load_config(pathlib.Path("config/chapter1_h5_glopl_global_distance_v1.yml"))
meta=gd.read_preflight_metadata(p,cfg)
meta.insert(0,"row_id",np.arange(len(meta),dtype=int))
meta["latitude"]=pd.to_numeric(meta.Latitude,errors="coerce")
meta["longitude"]=pd.to_numeric(meta.Longitude,errors="coerce")
meta["valid_coordinate"]=meta.latitude.between(-90,90)&meta.longitude.between(-180,180)
meta["site_key"]=gd._site_key(meta.latitude,meta.longitude)
meta["study_key"]=gd.build_study_key(meta)
meta["analysis_regime"]=gd.assign_context(meta.latitude,cfg)
repo_geo=pathlib.Path("results/geography_20260924")
site=pd.read_csv(repo_geo/"glopl_corrected_site_distances.csv",dtype={"site_key":str})
assert site.site_key.is_unique
meta["log1p_distance_to_major_continent_km"]=np.log1p(meta.site_key.map(site.set_index("site_key").spherical_distance_km))
rows=gd.prepare_analysis_rows(gd.read_effect_columns(p,cfg),meta,cfg)
assert rows.log1p_distance_to_major_continent_km.notna().all()
ref=pd.read_csv(repo_geo/"h3_corrected_effect_rows.csv.gz")
assert set(rows.row_id)==set(ref.row_id)
check=rows.merge(ref,on="row_id",suffixes=("_new","_ref"),validate="one_to_one")
for k in ["PL_Effect_Size","log1p_distance_to_major_continent_km"]:
    assert np.allclose(check[k+"_new"],check[k+"_ref"],atol=1e-12,rtol=1e-10)
for k in ["site_key","study_key","analysis_regime"]:
    assert check[k+"_new"].astype(str).eq(check[k+"_ref"].astype(str)).all()
cells,mean,sd=gd._standardize_distance(gd.aggregate_measurement_cells(rows,cfg))
fit=gd.fit_global_gradient(cells,cfg)
original=json.loads((repo_geo/"h3_original_corrected_comparison.json").read_text())["corrected"]["global_gradient"]
assert np.isclose(fit["distance_slope"],original["distance_slope"],atol=1e-10)
assert np.isclose(fit["distance_slope_se"],original["distance_slope_se"],atol=1e-10)
off=rows[rows.log1p_distance_to_major_continent_km.gt(0)].copy()
offcells,_,_=gd._standardize_distance(gd.aggregate_measurement_cells(off,cfg))
offfit=gd.fit_global_gradient(offcells,cfg)
# Use all eligible public GloPL records, not the original trait-conditioned parent subset.
names=pd.read_csv(p,usecols=["Species_accepted_names"],dtype=str,encoding="latin-1").fillna("")
rows["species_key"]=rows.row_id.map(names.Species_accepted_names).map(_name_key)
rows["z_distance"]=(rows.log1p_distance_to_major_continent_km-mean)/sd
rows=rows[rows.species_key.ne("")].copy()
sy=yaml.safe_load(open("config/chapter1_pr138_pollination_syndromes.yml"))
refit=[]
for variant,st,minimum in [("reduced_min2",expanded,2),("six_cut02_min2",augmented("0.2"),2),("six_cut01_min2",augmented("0.1"),2),("six_cut02_min3",augmented("0.2"),3),("six_cut02_min1",augmented("0.2"),1)]:
    audit=pd.DataFrame([{"accepted_species":n,"trait_name":k,"canonical_signature":"|".join(sorted(v)),"resolved_for_primary":True} for (n,k),v in st.items()])
    for family,syndrome in [("reproductive_assurance","selfing_core"),("accessibility_generalization","generalized_accessible")]:
        a=build_species_score(audit,sy["syndromes"][syndrome],minimum_informative_traits=minimum,require_all=False).dropna(subset=["score"]).copy()
        a["species_key"]=a.accepted_species.map(_name_key);a["score"]=(a.score+1)/2
        conflicts=a.groupby("species_key").score.nunique();bad=set(conflicts[conflicts.gt(1)].index)
        a=a[~a.species_key.isin(bad)].drop_duplicates("species_key")
        allcells=aggregate_family_cells(rows,a,score_name="score",publication_total_weight=1.)
        for scope,part in [("primary",allcells),("supplemental_only",allcells[allcells.PL_Effect_Size_Type2.eq("Sup")]),("no_zero_constant",allcells[~gd._truthy(allcells.Constant_added)])]:
            z=fit_global_family_score(part,score_name="score")
            if z.get("evaluable") and z["n_publications"]>1:
                z["finite_publication_p"]=float(2*t.sf(abs(z["estimate"]/z["se"]),z["n_publications"]-1))
            refit.append({"variant":variant,"minimum_components":minimum,"family":family,"analysis":scope,"n_score_species":len(a),**z})
            print("H3B_FIT",variant,minimum,family,scope,z.get("estimate"),z.get("n_species"),flush=True)
receipt={"source_sha256":SHA,"raw_rows":len(meta),"eligible_rows":len(rows),"original_eligible_rows":len(ref),"reference_h3a_exact_coefficients":True,"h3a":fit,"offshore_sensitivity":offfit,"h3b":refit,"scope":"Raw GloPL pinned source and frozen corrected site-distance table, not independently regenerated geography. H3b compares reduced against expanded source-derived six-component axes and all eligible GloPL records, not exact original score and parent trait-matched rosters. Sensitivity only, not proof of causal pathways. No species-level restricted records exported."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
pd.DataFrame(refit).to_csv(out/"h3b_reduced_scores.csv",index=False)
print("H3_SIX_COMPONENT_REFIT_RECEIPT "+json.dumps(receipt),flush=True)
