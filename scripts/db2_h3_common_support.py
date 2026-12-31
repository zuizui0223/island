"""Paired cleared-reference and expanded-candidate refits; original model functions."""
import pathlib,sys,json,hashlib,requests,collections as C,pandas as pd,numpy as np,yaml
from scipy.stats import t
from island_v2.chapter1_all_data_probability import _prepare
from island_v2.chapter1_h1_traitwise import fit_trait
from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
from island_v2.chapter1_v14_h2_decomposition import _clustered_ols,_bh
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
temp=pathlib.Path(sys.argv[2])
def fetch(url):
    r=requests.get(url,timeout=(20,180));r.raise_for_status();return r.content
reference=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
geo=pathlib.Path("results/geography_20260924/corrected_geography_covariates.csv")
assert hashlib.sha256(reference.read_bytes()).hexdigest()=="ae33ad190a3f029bc625525a547b50dee532a0ab4137f98efc3d8f84b6a1216d"
assert hashlib.sha256(geo.read_bytes()).hexdigest()=="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
flora=pd.read_csv(reference,usecols=["island_id","species"],dtype=str).rename(columns={"species":"accepted_species"})
assert len(flora)==1039757 and not flora.duplicated().any()
roster=pathlib.Path("config/db2_frozen_h1_islands.txt").read_bytes()
assert hashlib.sha256(roster).hexdigest()=="0bed2b646dc80785ca0e74dfdfcba117164cc4bd0bf5b6d8b2f70f945d38b91c"
ids=set(roster.decode().splitlines());assert len(ids)==4379
flora=flora[flora.island_id.isin(ids)].copy();assert flora.island_id.nunique()==4379
g=pd.read_csv(geo,dtype={"island_id":str})
print("FIXED_FLORA",flora.island_id.nunique(),len(g),flush=True)
pairs=[("public_reference","baseline_states"),("expanded_candidate","states")]
if (temp/"owner_scopes.json").exists():pairs=json.loads((temp/"owner_scopes.json").read_text())
audits={k:pd.DataFrame(json.loads((temp/f"{v}.json").read_text())) for k,v in pairs}
c1=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
c2=yaml.safe_load(open("config/chapter1_v14_h2_decomposition.yml"))
sy=yaml.safe_load(open("config/chapter1_pr138_pollination_syndromes.yml"))
def binary(a,trait,pos,neg):
    records=a[a.trait_name.eq(trait)]
    result={}
    for n,v in zip(records.accepted_species,records.canonical_signature):
        st={x.strip() for x in str(v).split("|") if x.strip()}
        if st and (st<=pos or st<=neg):result[n]=int(st<=pos)
    return result
def h1(a,scope):
    results=[]
    for outcome,spec in c1["broad_outcomes"].items():
        vals=binary(a,spec["trait_name"],set(spec["positive_states"]),set(spec["negative_states"]))
        d=flora[flora.accepted_species.isin(vals)].copy();d["state"]=d.accepted_species.map(vals)
        counts=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
        counts["outcome"]=outcome;counts["stratum"]="all_observed"
        z=_prepare(counts,g,c1)
        for context in c1["contexts"]:
            r=fit_trait(z[z.analysis_regime.eq(context)].sort_values("island_id"),outcome,c1)
            results.append(dict(scope=scope,context=context,outcome=outcome,**r))
    return results
def scores(a):
    return {k:build_species_score(a,sy["syndromes"][v],minimum_informative_traits=2,require_all=False) for k,v in [("reproductive","selfing_core"),("accessibility","generalized_accessible")]}
def h2(a,scope):
    ss=scores(a)
    sr=aggregate_island_score(flora,ss["reproductive"],score_name="reproductive")
    ar=aggregate_island_score(flora,ss["accessibility"],score_name="accessibility")
    joined=sr.merge(ar,on="island_id").merge(g,on="island_id",validate="one_to_one")
    result=[];geography=c2["geography_column"];cluster=c2["cluster_column"];cov=c2["baseline_covariates"]
    for context in c2["contexts"]:
        w=joined[joined[c2["context_column"]].eq(context)].copy().dropna(subset=["accessibility","reproductive",geography,*cov,cluster])
        w=w[w[cluster].astype(str).ne("")]
        for conditional in (False,True):
            z=_clustered_ols(w,response="accessibility",predictors=[geography,*cov]+(["reproductive"] if conditional else []),cluster_column=cluster)
            result.append({"scope":scope,"context":context,"conditional":conditional,"n_score_species_reproductive":int(ss["reproductive"].score.notna().sum()),"n_score_species_accessibility":int(ss["accessibility"].score.notna().sum()),**z})
    return result
def dump(name,rows):
    (out/name).write_text(json.dumps(rows,indent=2,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
# Reuse exact pinned GloPL construction and original H3a verification.
from scipy.stats import t
from island_v2 import chapter1_h5_glopl_global_distance as gd
from island_v2.chapter1_v14_h4_family_bridge import aggregate_family_cells,fit_global_family_score
from island_v2.chapter1_v14_h4_exact_h2_score_bridge import _name_key
URL="https://raw.githubusercontent.com/idiv-biodiversity/pollen-limitation-data-descriptor/abbe193770981b2c61713e75a0f01e004bdded8e/Output/GloPL.csv"
SHA="264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de"
p=temp/"GloPL.csv"
if not p.exists():p.write_bytes(fetch(URL))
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


report=[]
for old,new in [("original_all","db2_all_source_candidate"),("original_direct","db2_direct_plus_provisional_source")]:
    scores_old,scores_new=scores(audits[old]),scores(audits[new])
    for fam in ["reproductive","accessibility"]:
        def standard(score):
            score=score.dropna(subset=["score"]).copy()
            score["species_key"]=score.accepted_species.map(_name_key)
            score["score"]=(score.score+1)/2
            conflicts=score.groupby("species_key").score.nunique()
            return score[~score.species_key.isin(set(conflicts[conflicts.gt(1)].index))].drop_duplicates("species_key")
        a,b=standard(scores_old[fam]),standard(scores_new[fam])
        common=set(a.species_key)&set(b.species_key)&set(rows.species_key)
        common_rows=rows[rows.species_key.isin(common)]
        for scope,score in [(old,a),(new,b)]:
            cells=aggregate_family_cells(common_rows,score[score.species_key.isin(common)],score_name="score",publication_total_weight=1.)
            z=fit_global_family_score(cells,score_name="score")
            report.append(dict(scope=scope,family=fam,common_species=len(common),**z))
dump("h3_common_support.json",report)
