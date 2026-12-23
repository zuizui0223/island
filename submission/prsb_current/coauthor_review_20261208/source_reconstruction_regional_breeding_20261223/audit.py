"""Audit pinned regional experimental PDFs and reuse historical checked table transcriptions.
No raw PDF or row-level transcription uploaded; aggregate support only.
"""
import json,hashlib,pathlib,sys,requests,pandas as pd,collections as C,yaml
from island_v2.chapter1_all_data_probability import _prepare
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
base=pathlib.Path("data/v2/external/traits")
sources={
 "konno":("https://www.jstage.jst.go.jp/article/wildlifeconsjp/4/1/4_KJ00003136398/_pdf/-char/en","e76be3b39632141cf94a64269b8ec120a21ca14a3b936fa86bb1500751bc7baf",base/"konno_1999_bagging/konno_1999_bagging_table.csv"),
 "yomai":("https://trace.tennessee.edu/server/api/core/bitstreams/a7d0c310-036f-4f01-b659-69a4db817df0/content","1883a70541cb33f2e4ec85bec904f3dcb80683743cb2255efa0431122bba02ff",base/"yomai_2021_pohnpei/hand_pollination_table_2_1.csv")
}
audit={}
for k,(url,expected,p) in sources.items():
    rec={"source_url":url,"expected_pdf_sha256":expected,"transcription_sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
    try:
        r=requests.get(url,timeout=(20,90));rec.update(http=r.status_code,pdf_sha256=hashlib.sha256(r.content).hexdigest())
        rec["pdf_verified"]=r.ok and rec["pdf_sha256"]==expected
    except requests.RequestException as e:rec.update(pdf_verified=False,error=str(e)[:220])
    audit[k]=rec
master=pd.read_csv("data/v2/staging/gbif/collected/island_taxa.csv",dtype=str).fillna("")
names={n.casefold():n for n in master.accepted_species.unique() if n}
family=master.drop_duplicates("accepted_species").set_index("accepted_species").family.to_dict()
f=pd.read_csv(pathlib.Path(sys.argv[2])/"historical_source_subset.tsv",sep="\t",dtype=str)
assert len(f)==668
cand=C.defaultdict(lambda:C.defaultdict(set))
for a in f.to_dict("records"):cand[a["accepted_species"]]["prior"].add(a["state"])
def resolve():
    return {n:next(iter(v)) for n,d in cand.items() if len(v:=set.union(*d.values()))==1 and v<={"autonomous","absent"}}
before=resolve()
a=pd.read_csv(sources["konno"][2],dtype=str);assert len(a)==60
for row in a.to_dict("records"):
    n=names.get(row["source_species"].strip().casefold())
    p=pd.to_numeric(row["bagged_fsr_percent"],errors="coerce")
    count=pd.to_numeric(row["bagged_n"],errors="coerce")
    if n and pd.notna(p) and pd.notna(count) and count>0 and 0<=p<=100:
        cand[n]["konno"].add("autonomous" if p>0 else "absent")
audit["konno"].update(transcription_rows=len(a),exact_master_species=sum("konno" in d for d in cand.values()))
a=pd.read_csv(sources["yomai"][2],dtype=str).fillna("")
for row in a.to_dict("records"):
    if row["include_independent_chapter2"].lower()!="true":continue
    n=names.get(row["accepted_species"].strip().casefold())
    p=pd.to_numeric(row["autonomous_self_mean"],errors="coerce")
    den=pd.to_numeric(row["hand_self_mean"],errors="coerce")
    if n and family[n].casefold()==row["family"].casefold() and pd.notna(p) and pd.notna(den) and den>0 and p>=0:
        cand[n]["yomai"].add("autonomous" if p>0 else "absent")
audit["yomai"].update(transcription_rows=len(a),independent_master_species=sum("yomai" in d for d in cand.values()))
after=resolve()
flora=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",usecols=["island_id","species"],dtype=str)
g=pd.read_csv("results/geography_20260924/corrected_geography_covariates.csv",dtype={"island_id":str})
cfg=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
def support(m):
    d=flora[flora.species.isin(m)].copy();d["state"]=d.species.map(m).eq("autonomous").astype(int)
    a=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
    a["outcome"]="autonomous_selfing";a["stratum"]="all_observed";z=_prepare(a,g,cfg)
    return {"species":len(m),"islands":len(z),"trials":int(z.trials.sum())}
receipt={"sources":audit,"baseline":support(before),"regional_transcription_sensitivity":support(after),"additional_species":len(after.keys()-before.keys()),"excluded_conflicts":len(before.keys()-after.keys()),"scope":"Previously visually checked table transcriptions, NOT new independent table extraction. Exact source PDF hash audit separate; if download fails only committed transcription is available. No inferred synonyms; Yomai duplicate experiment rows and missing hand-self denominators excluded. Source-only sensitivity, not full historical ledger."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("REGIONAL_BREEDING_RECEIPT "+json.dumps(receipt),flush=True)
