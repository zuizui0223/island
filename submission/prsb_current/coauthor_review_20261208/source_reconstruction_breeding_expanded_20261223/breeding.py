"""Replay historical pollinator exclusion/mode-of-selfing sources and compare source-only state sets."""
import collections as C, hashlib, io, json, pathlib, sys, time
import pandas as pd, requests
from island_v2 import rodger_2021_autofertility_checkpoint as rod
from island_v2 import goodwillie_2005_mixed_mating_checkpoint as good
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
raza=pathlib.Path(sys.argv[2]);repo=pathlib.Path(".")
def sha(b):return hashlib.sha256(b).hexdigest()
source=repo/"data/v2/external/traits/rodger_2021_pollinator_contribution/rodger_2021_pollinator_contribution_snapshot.csv.gz"
stage=repo/"data/v2/staging/traits/open_web_pilot/rodger_2021_autofertility_checkpoint_20260811"
manifest=json.loads((stage/"rodger_2021_autofertility_manifest_20260811.json").read_text())
assert sha(source.read_bytes())==manifest["input_hashes"]["source_csv_sha256"]
snapshot=pd.read_csv(source,dtype=str).fillna("")
auditp=stage/"rodger_2021_autofertility_selection_20260811.csv.gz"
assert sha(auditp.read_bytes())==manifest["output_hashes"][auditp.name]
audit=pd.read_csv(auditp,dtype=str).fillna("")
assert len(audit)==len(snapshot)==1528
attempts=[];raw=None
for url in ("https://api.figshare.com/v2/file/download/28041726","https://figshare.com/ndownloader/files/28041726"):
    try:
        r=requests.get(url,timeout=(15,90));attempts.append({"url":url,"status":r.status_code,"bytes":len(r.content),"sha256":sha(r.content)})
        if r.ok and sha(r.content)==rod.SOURCE_FILE_SHA256:raw=r.content;break
    except requests.RequestException as e:attempts.append({"url":url,"error":str(e)[:220]})
# If upstream delivery fails, use only the original checksum-pinned committed source projection.
# Never call projection-only a raw re-download.
if raw is not None:
    actual=pd.read_csv(io.BytesIO(raw),dtype=str,encoding="latin-1").fillna("")
    assert len(actual)==len(snapshot)
    for col in rod.SOURCE_COLUMNS:
        if col=="source_row":continue
        assert col in actual, col
        a=actual[col].map(rod._text);b=snapshot[col].map(rod._text)
        if col in rod.AUTO_COLUMNS:
            av=pd.to_numeric(a,errors="coerce");bv=pd.to_numeric(b,errors="coerce")
            assert ((av==bv)|(av.isna()&bv.isna())).all(),col
            assert (a.eq("")==b.eq("")).all(),col
        else:
            assert a.tolist()==b.tolist(),col
    s=actual.copy();s["source_row"]=snapshot.source_row
else:s=snapshot.copy()
s["state"]=s.apply(rod._row_state,axis=1)
assert not s.source_row.duplicated().any()
j=s.merge(audit[["source_row","accepted_species","selection_reason","normalized_value","submitted_species"]],on="source_row",validate="one_to_one")
# Historical selection supplies names and eligibility only, never the source phenotype.
assert j["genus.species"].str.replace("_"," ",regex=False).map(rod._text).eq(j.submitted_species.map(rod._text)).all()
selected=j[j.selection_reason.eq("selected")].copy()
assert len(selected)==495 and selected.state.eq(selected.normalized_value).all()
expected=pd.read_csv(stage/"rodger_2021_autofertility_evidence_20260811.csv.gz",dtype=str).fillna("")
assert sha((stage/"rodger_2021_autofertility_evidence_20260811.csv.gz").read_bytes())==manifest["output_hashes"]["rodger_2021_autofertility_evidence_20260811.csv.gz"]
assert set(zip(selected.accepted_species,selected.state))==set(zip(expected.accepted_species,expected.normalized_value))
hist=good.primary_rows()
assert len(hist)==9
oldgood=pd.read_csv(repo/"data/v2/staging/traits/open_web_pilot/goodwillie_2005_mixed_mating_checkpoint_20260821/goodwillie_2005_mode_of_selfing_evidence_20260821.csv",dtype=str)
assert {(a["accepted_species"],a["trait_name"],a["normalized_value"]) for a in hist}==set(zip(oldgood.accepted_species,oldgood.trait_name,oldgood.normalized_value))
# Rebuild the prior Raza autonomy source candidate state sets then add independently recovered results.
rp=raza/"source_candidate_matrix.tsv";rr=pd.read_csv(rp,sep="\t",dtype=str)
cand=C.defaultdict(lambda:C.defaultdict(set))
for a in rr.to_dict("records"):
    if a["trait_name"]=="autonomous_selfing_capacity":cand[a["accepted_species"]]["raza"].update(json.loads(a["source_states"]))
def resolve(m):
    resolved={}
    for n,src in m.items():
        sets={tuple(sorted(v)) for v in src.values() if v}
        if len(sets)==1 and len(next(iter(sets)))==1 and next(iter(sets))[0] in ("autonomous","absent"):
            resolved[n]=next(iter(sets))[0]
    return resolved
baseline=resolve(cand)
def add_rod(rows):
    for a in rows.to_dict("records"):
        if a["state"] and a["accepted_species"]:
            cand[a["accepted_species"]][rod._lineage(a["study"])].add(a["state"])
add_rod(selected)
for a in hist:
    if a["trait_name"]=="autonomous_selfing_capacity":cand[a["accepted_species"]][a["source_lineage"]].add(a["normalized_value"])
strict=resolve(cand)
# Previously-resolved source rows not historically promoted: separate sensitivity only.
extra=j[j.selection_reason.eq("already_resolved_direct_pair")].copy()
add_rod(extra)
expanded=resolve(cand)
f=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",usecols=["island_id","species"],dtype=str)
geo=repo/"results/geography_20260924/corrected_geography_covariates.csv"
g=pd.read_csv(geo,dtype={"island_id":str})
from island_v2.chapter1_all_data_probability import _prepare
import yaml
cfg=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
orig=pd.read_csv("results/h1_final_traitwise_t_20261004/direct_broad.csv")
def support(m):
    d=f[f.species.isin(m)].copy();d["state"]=d.species.map(m).eq("autonomous").astype(int)
    counts=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
    counts["outcome"]="autonomous_selfing";counts["stratum"]="all_observed"
    z=_prepare(counts,g,cfg);o=orig[orig.outcome.eq("autonomous_selfing")]
    return {"binary_candidate_species":len(m),"observed_species":d.species.nunique(),"islands_pre_covariates":len(counts),"island_species_pairs_pre_covariates":len(d),"analysis_islands":len(z),"analysis_trials":int(z.trials.sum()),"original_direct_islands":int(o.n_islands.sum()),"original_direct_trials":int(o.n_species_trials.sum()),"regions":[{"context":reg,"islands":int((z.analysis_regime==reg).sum()),"trials":int(z.loc[z.analysis_regime.eq(reg),"trials"].sum())} for reg in cfg["contexts"]]}
receipt={"rodger":{"source_doi":rod.DATASET_DOI,"raw_redownload_exact":raw is not None,"source_projection_sha256":sha(source.read_bytes()),"attempts":attempts,"source_rows":len(s),"historical_selected_rows":len(selected),"historical_state_matches":int(selected.state.eq(selected.normalized_value).sum()),"historical_selected_species":selected.accepted_species.nunique(),"historical_selected_species_state_keys":len(set(zip(selected.accepted_species,selected.state))),"previously_covered_candidate_rows_for_sensitivity":len(extra)},"goodwillie":{"source_doi":"10.5061/dryad.292q34fp","committed_original_xls_sha256":good.SOURCE_XLS_SHA256,"historical_selected_records_exact":len(hist),"autonomy_records":sum(a["trait_name"]=="autonomous_selfing_capacity" for a in hist)},"baseline_raza_only":support(baseline),"historically_selected_rodger_goodwillie_plus_raza":support(strict),"all_strict_rodger_names_sensitivity":support(expanded),"decision":"All source state sets must agree; discordant or mixed states excluded. Goodwillie committed workbook verified, not a new external retrieval. Original flora status and full final trait ledger not reconstructed. No model fit."}
(out/"breeding_extension_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
# Only CC-BY/CC0 source-only values, no raw narrative or restrictions inferred.
pd.DataFrame([{"accepted_species":n,"trait_name":"autonomous_selfing_capacity","state":v} for n,v in sorted(strict.items())]).to_csv(out/"historical_source_subset.tsv",sep="\t",index=False)
print("BREEDING_EXTENSION_RECEIPT "+json.dumps(receipt),flush=True)
