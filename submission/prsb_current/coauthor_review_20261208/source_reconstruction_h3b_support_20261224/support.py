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

# Diagnostic only: source states fixed before reading public comparator. Original
# parent matched outcome rows obtain the historical eligibility frame, not its
# unavailable full original H2 score values.
import io,gzip,csv,re
from island_v2.chapter1_v14_h4_family_bridge import unique_effect_rows
r=get("https://zenodo.org/api/records/22704973").json();assert r["doi"]=="10.5281/zenodo.22704973"
ent=next(x for x in r["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
b=get(ent["links"].get("content") or ent["links"]["self"]).content
assert hashlib.sha256(b).hexdigest()=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
rawpub=list(csv.DictReader(io.StringIO(gzip.decompress(b).decode())));assert len(rawpub)==46274
public=C.defaultdict(set);pubmeta=C.defaultdict(list)
for a in rawpub:
    n=a["accepted_species"]
    for item in a["trait_composition"].split("|"):
        k,sep,v=item.partition("=")
        if sep and k.strip() in ("self_incompatibility","mating_system","autonomous_selfing_capacity","floral_symmetry","floral_form","tube_depth_class"):
            key=(n,k.strip());public[key].update(json.loads(v));pubmeta[(_name_key(n),k.strip())].append(a)
def score(st,syndrome,minimum):
    audit=pd.DataFrame([{"accepted_species":n,"trait_name":k,"canonical_signature":"|".join(sorted(v)),"resolved_for_primary":True} for (n,k),v in st.items()])
    a=build_species_score(audit,sy["syndromes"][syndrome],minimum_informative_traits=minimum,require_all=False).dropna(subset=["score"]).copy()
    a["species_key"]=a.accepted_species.map(_name_key);a["score"]=(a.score+1)/2
    bad=set(a.groupby("species_key").score.nunique().loc[lambda s:s.gt(1)].index)
    return a[~a.species_key.isin(bad)].drop_duplicates("species_key")
def run(outcomes,a):
    c=aggregate_family_cells(outcomes,a,score_name="score",publication_total_weight=1.)
    z=fit_global_family_score(c,score_name="score")
    if z.get("evaluable") and z["n_publications"]>1:z["finite_publication_p"]=float(2*t.sf(abs(z["estimate"]/z["se"]),z["n_publications"]-1))
    return z
result={};extended=augmented("0.2");orig=pd.read_csv(repo_geo/"h4_exact_corrected.csv")
for family,syndrome,file in [("reproductive_assurance","selfing_core","h4_ra_corrected_effect_rows.csv.gz"),("accessibility_generalization","generalized_accessible","h4_arch_corrected_effect_rows.csv.gz")]:
    parent=unique_effect_rows(pd.read_csv(repo_geo/file))
    parent["species_key"]=parent.species_key.map(_name_key)
    # Verify original outcome row identity wherever present in independently reloaded GloPL.
    checked=parent.merge(rows,on="row_id",suffixes=("_parent","_public"),validate="one_to_one")
    assert len(checked)>0
    assert np.allclose(checked.PL_Effect_Size_parent,checked.PL_Effect_Size_public,atol=1e-10)
    agree=checked.species_key_parent.eq(checked.species_key_public)
    parent_ids=set(checked.loc[agree,"row_id"])
    fixed=rows[rows.row_id.isin(parent_ids)].copy()
    parent_names=set(fixed.species_key)
    m1=score(extended,syndrome,1);m2=score(extended,syndrome,2);pub2=score(public,syndrome,2)
    common=set(m2.species_key)&set(m1.species_key)&parent_names
    shared_public=common&set(pub2.species_key)
    missing=set(m1.species_key)&parent_names-set(m2.species_key)
    fits={}
    for label,outcomes,sc in [
        ("source_min2_all",rows,m2),("source_min1_all",rows,m1),
        ("source_min2_parent",fixed,m2),("source_min1_parent",fixed,m1),
        ("source_min2_common",fixed,m2[m2.species_key.isin(common)]),
        ("source_min1_same_common",fixed,m1[m1.species_key.isin(common)]),
        ("source_min1_parent_added_names",fixed,m1[m1.species_key.isin(missing)]),
        ("public_min2_parent_benchmark",fixed,pub2),
        ("source_min2_shared_public",fixed,m2[m2.species_key.isin(shared_public)]),
        ("public_min2_shared_source",fixed,pub2[pub2.species_key.isin(shared_public)])
    ]:fits[label]=run(outcomes,sc)
    compare=m2.merge(pub2,on="species_key",suffixes=("_source","_public"))
    compare=compare[compare.species_key.isin(shared_public)]
    states_key={(_name_key(n),k):v for (n,k),v in extended.items()}
    traits=sy["syndromes"][syndrome]["traits"]
    gaps={}
    for trait,definition in traits.items():
        present={n for n in parent_names if (n,trait) in states_key}
        # Explicitly count informative scores, not any recorded state.
        preferred=set(definition["preferred"]);opposed=set(definition["opposed"])
        informative={n for n in present if bool(states_key[(n,trait)]&preferred)!=bool(states_key[(n,trait)]&opposed)}
        gap=parent_names-informative
        lineages=C.Counter();groups=C.Counter();doi=C.Counter();pub_gap=0
        for n in gap:
            entries=pubmeta.get((n,trait),[])
            if entries:pub_gap+=1
            for a in entries:
                for x in set(a["source_groups"].split("|")):groups[x]+=1
                for x in set(re.findall(r"10\.\d{4,9}/[a-z0-9._;()/:-]+",a["source_lineages"].lower())):doi[x.rstrip(".,;")]+=1
                for x in a["source_lineages"].split("|"):
                    if x.strip():lineages[x.split(":")[0]]+=1
        gaps[trait]={"parent_names":len(parent_names),"source_present":len(present),"source_informative":len(informative),"not_informative":len(gap),"noninformative_with_public_trait_cell":pub_gap,"source_group_counts":dict(groups.most_common(15)),"lineage_prefix_counts":dict(lineages.most_common(15)),"doi_counts":dict(doi.most_common(15))}
    o=orig[(orig.family==family)&(orig.analysis=="primary")].iloc[0]
    result[family]={"original_full_fit":{"n_species":int(o.n_species),"estimate":float(o.estimate),"p":float(o.two_sided_p)},"archived_parent_rows":len(parent),"raw_row_id_matches":len(checked),"raw_name_matches":int(agree.sum()),"parent_species":len(parent_names),"common_min1_min2_species":len(common),"added_min1_only_species":len(missing),"source_public_common_species":len(shared_public),"source_public_same_score":int(np.isclose(compare.score_source,compare.score_public).sum()),"source_public_score_mae":float((compare.score_source-compare.score_public).abs().mean()) if len(compare) else None,"fits":fits,"trait_gaps":gaps}
    print("H3B_SUPPORT",family,json.dumps(result[family]),flush=True)
receipt={"scope":"Original archived parent effect rows are a broader matching frame, not the exact original scored species roster: original all-data-primary artifact is unavailable (API returned zero artifacts). Raw outcome values and names checked by row ID; public ledger as explicit benchmark only; no private trait values substituted. Fixed-support comparisons distinguish score versus eligibility. Min1 vs min2 source scores on shared names are mathematically identical; fit change on expanded support is therefore sample composition, not recoding shared species.","h3b_support":result,"raw_glopl_columns":list(pd.read_csv(p,nrows=0,encoding="latin-1").columns)}
(out/"support_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("H3B_SUPPORT_RECEIPT",json.dumps(receipt),flush=True)
