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
r=pathlib.Path(sys.argv[2]);cand=C.defaultdict(lambda:C.defaultdict(set))
for n in ("meyer","raza"):
    for a in pd.read_csv(r/n/"source_candidate_matrix.tsv",sep="\t",dtype=str).to_dict("records"):
        if a["trait_name"]=="self_incompatibility":cand[a["accepted_species"]][n].update(json.loads(a["source_states"]))
def resolve():
    return {n:next(iter(s)) for n,d in cand.items() if len(s:=set.union(*d.values()))==1 and s<= {"SC","SI"}}
before=resolve()
for a in f.to_dict("records"):cand[a["accepted_species"]]["ferrer"].add(a["standardized_value"])
after=resolve()
flora=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",usecols=["island_id","species"],dtype=str)
g=pd.read_csv("results/geography_20260924/corrected_geography_covariates.csv",dtype={"island_id":str})
cfg=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
orig=pd.read_csv("results/h1_final_traitwise_t_20261004/direct_broad.csv")
outcome=next(k for k,s in cfg["broad_outcomes"].items() if s["trait_name"]=="self_incompatibility")
def support(m):
    d=flora[flora.species.isin(m)].copy();d["state"]=d.species.map(m).eq("SC").astype(int)
    a=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
    a["outcome"]=outcome;a["stratum"]="all_observed";z=_prepare(a,g,cfg)
    o=orig[orig.outcome.eq(outcome)]
    return {"candidate_species":len(m),"observed_species":d.species.nunique(),"analysis_islands":len(z),"analysis_trials":int(z.trials.sum()),"original_direct_trials":int(o.n_species_trials.sum()),"original_direct_islands":int(o.n_islands.sum())}
receipt={"doi":"10.1093/aob/mcae056","sha256":expected,"source_retrieved_exact":True,"exact_name_direct_candidates":len(f),"source_state_counts":f.standardized_value.value_counts().to_dict(),"baseline":support(before),"with_ferrer":support(after),"additional_species":len(after.keys()-before.keys()),"excluded_due_to_source_conflict":len(before.keys()-after.keys()),"scope":"Exact-name only; source material and species-level restricted-source values are not uploaded. Original flora keys and geography used for coverage; no model refit."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("FERRER_SUPPORT_RECEIPT "+json.dumps(receipt),flush=True)
