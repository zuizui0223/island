"""Compare reconstructed candidate membership to frozen public collection and H1 support.
No novel species rows or per-island model inputs are exported; no refit.
"""
import pathlib,sys,json,hashlib,runpy,collections
import numpy as np,pandas as pd,yaml
from island_v2.chapter1_all_data_probability import _prepare
mode=sys.argv[1];out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
inputs=pathlib.Path(sys.argv[3]);saved=sys.argv[:]
integration=pathlib.Path(__file__).parent.parent/"source_reconstruction_integrated_20261223"/"integrate.py"
sys.argv=[str(integration),str(inputs),str(out/"source_receipt")]
result=runpy.run_path(str(integration));sys.argv=saved
resolved=result["resolved"]
p=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
ref=pd.read_csv(p,usecols=["island_id","species"],dtype=str).fillna("")
assert len(ref)==1039757 and not ref.duplicated().any()
r={"mode":mode,"reference_raw_sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"reference_pairs":len(ref),"reference_islands":ref.island_id.nunique(),"reference_species":ref.species.nunique(),"original_status_flora_row_count":1039757,"original_status_flora_byte_identity_certified":False,"original_H1_union_islands":4379}
if mode=="replay":
    folder=pathlib.Path(sys.argv[4]); rr=[];ids=[]
    for rec in folder.glob("flora-shard-*/block_receipts.json"):
        rr+=json.loads(rec.read_text());ids.append(np.load(rec.parent/"matched_indices.npy"))
    assert len(rr)==103 and len(set(x["key"] for x in rr))==103
    idx=np.unique(np.concatenate(ids));assert (idx>=0).all() and (idx<len(ref)).all()
    r.update(archive_blocks_complete=len(rr),matching_source_rows=sum(a["source_rows_match"] for a in rr),matching_exact_assignment_counts=sum(a["exact_rows_match"] for a in rr),matching_retained_counts=sum(a["retained_rows_match"] for a in rr),geometry_modes=dict(collections.Counter(a["geometry_mode"] for a in rr)),matched_reference_pairs=len(idx),missing_reference_pairs=len(ref)-len(idx),unmatched_new_pair_incidences_upper_bound=sum(a["n_new_pairs"] for a in rr))
    ref=ref.iloc[idx].copy()
    r["matched_reference_islands"]=ref.island_id.nunique()
r["analysis_membership_scope"]="public committed collection keys only, original origin status not reconstructed; broad all-observed comparison"
cfg=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
geo=pathlib.Path("results/geography_20260924/corrected_geography_covariates.csv")
expected_hash="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
g=None
if geo.exists():
    actual=hashlib.sha256(geo.read_bytes()).hexdigest();r["geography_sha256"]=actual
    if actual==expected_hash:g=pd.read_csv(geo,dtype={"island_id":str})
r["exact_geography_available"]=g is not None
orig=pd.read_csv("results/h1_final_traitwise_t_20261004/direct_broad.csv")
rows=[];union=set()
for outcome,spec in cfg["broad_outcomes"].items():
    t=spec["trait_name"]
    if t not in result["traits"]:continue
    pos=set(spec["positive_states"]);neg=set(spec["negative_states"])
    values={n:int(bool(v&pos)) for (n,k),v in resolved.items() if k==t and len(v)==1 and bool(v&(pos|neg))}
    d=ref[ref.species.isin(values)].copy()
    d["state"]=d.species.map(values)
    counts=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
    r.setdefault("trait_coverage",{})[outcome]={"species":d.species.nunique(),"islands_before_covariates":len(counts),"island_species_trials":len(d),"positive_trials":int(d.state.sum())}
    if g is None:continue
    counts["outcome"]=outcome;counts["stratum"]="all_observed"
    prepared=_prepare(counts,g,cfg);union.update(prepared.island_id)
    for reg in cfg["contexts"]:
        a=prepared[prepared.analysis_regime.eq(reg)];o=orig[(orig.outcome==outcome)&(orig.context==reg)].iloc[0]
        rows.append(dict(outcome=outcome,context=reg,reconstructed_islands=len(a),original_direct_islands=int(o.n_islands),reconstructed_trials=int(a.trials.sum()),original_direct_trials=int(o.n_species_trials),reconstructed_clusters=a.spatial_block.nunique(),original_direct_clusters=int(o.n_clusters)))
r["support_by_region"]=rows;r["four_trait_union_after_covariates"]=len(union) if g is not None else None
r["exact_original_H1_roster_certified"]=False;r["original_model_refit"]=False
(out/"flora_join_receipt.json").write_text(json.dumps(r,indent=2)+"\n")
print("FLORA_JOIN_RECEIPT "+json.dumps(r),flush=True)
