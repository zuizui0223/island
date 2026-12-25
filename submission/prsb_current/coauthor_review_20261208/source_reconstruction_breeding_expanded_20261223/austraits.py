"""Replay exact AusTraits 7.0.0 snapshot and original mapped colour/symmetry source candidates."""
import hashlib, pathlib, json, sys, zipfile, requests, subprocess
import pandas as pd
from island_v2.fetch_austraits_bulk import discover_long_trait_table,standardize_dataset
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
tmp=out.parent/"austraits_temp";tmp.mkdir(exist_ok=True)
expected="2995fb9e5eebf9271f9241b5a6c2e2cbb7b45e8eda5ce4db43c14c68f95e2f3f"
attempts=[];raw=None
for url in ("https://zenodo.org/records/15718081/files/austraits-7.0.0.zip?download=1","https://zenodo.org/api/records/15718081/files/austraits-7.0.0.zip/content"):
    try:
        r=requests.get(url,timeout=(20,120));h=hashlib.sha256(r.content).hexdigest()
        attempts.append({"url":url,"status":r.status_code,"bytes":len(r.content),"sha256":h})
        if r.ok and h==expected:raw=r.content;break
    except requests.RequestException as e:attempts.append({"url":url,"error":str(e)[:250]})
if raw is None:
    (out/"austraits_receipt.json").write_text(json.dumps({"doi":"10.5281/zenodo.15718081","exact_source_retrieved":False,"attempts":attempts},indent=2)+"\n")
    print("AUSTRAITS_SOURCE_UNAVAILABLE",json.dumps(attempts),flush=True);sys.exit(2)
assert hashlib.md5(raw).hexdigest()=="f169a9bca41d847df4fb8c6011ee3ea8"
archive=tmp/"source.zip";archive.write_bytes(raw)
with zipfile.ZipFile(archive) as f:f.extractall(tmp/"extract")
table,cols=discover_long_trait_table(tmp/"extract")
selected=tmp/"selected.csv"
stats=standardize_dataset(table,selected,columns=cols,dataset_key=None,trait_names={"flower_colour","perianth_colour","flower_perianth_symmetry","sex_type","pollination_syndrome","pollination_system"})
assert stats["input_rows_in_discovered_table"]==1798215 and stats["standardized_rows"]==51451,stats
res=subprocess.run(["island-v2-bulk-traits","ingest","--master-csv","data/v2/staging/gbif/collected/island_taxa.csv","--source-csv",str(selected),"--output-dir",str(tmp/"primary"),"--profiles-path","config/bulk_trait_sources.yml","--profile-name","austraits_all_primary","--source-name","austraits_all_target_floral_v7.0.0","--source-citation","AusTraits v7.0.0, DOI 10.5281/zenodo.15718081","--source-url","https://doi.org/10.5281/zenodo.15718081"],check=True,text=True,capture_output=True)
r=json.loads(res.stdout)
cand=pd.read_csv(r["candidate_csv"],dtype=str).fillna("")
wanted=cand[cand.trait_name.isin(["flower_primary_color","floral_symmetry"])].copy()
coverage=wanted.groupby("trait_name").accepted_species.nunique().to_dict()
assert coverage=={"flower_primary_color":3881,"floral_symmetry":741},coverage
key=wanted.groupby(["accepted_species","trait_name"]).standardized_value.agg(lambda x:json.dumps(sorted(set(x)))).reset_index(name="source_states")
key.to_csv(out/"austraits_source_candidates.tsv",sep="\t",index=False)
receipt={"doi":"10.5281/zenodo.15718081","archive_sha256":expected,"exact_source_retrieved":True,"stats":stats,"historical_candidate_species_counts":coverage,"source_species_trait_keys":len(key),"source_license":"CC-BY-4.0; retain source DOI and component data citations","scope":"Original source candidates, not full historical integrated ledger. No trait inference or model fit."}
(out/"austraits_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("AUSTRAITS_RECEIPT "+json.dumps(receipt),flush=True)
