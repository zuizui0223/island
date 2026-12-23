"""Regenerate original geometry and 103 acquisition block memberships without new GBIF requests."""
import json, pathlib, sys, hashlib
import pandas as pd, geopandas as gpd, yaml
from historical_gshhg_source import build_from_gshhg, checksum
from island_v2.gbif_blocks import build_query_catchments,block_query_geometries
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
campaign=json.load(open("config/gbif_full_acquisition_v2.json"))
cfg=yaml.safe_load(open("config/island_source_gshhg.yml"))
u,src=build_from_gshhg(cfg["source_url"],cfg,out/"build")
assert checksum(src)=="8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41"
print('REGENERATED_HISTORICAL_ISLAND_COUNT',len(u),flush=True)
assert len(u)==8265
u.to_file(out/"islands.gpkg",layer="islands",driver="GPKG")
ref=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",usecols=["island_id","species"],dtype=str)
ids=set(ref.island_id); overlap=len(ids&set(u.island_id))
print('HISTORICAL_ID_OVERLAP',overlap,len(ids),flush=True)
assert overlap==len(ids),(overlap,len(ids))
q=build_query_catchments(u,buffer_m=2000,simplify_m=500)
blocks,members=block_query_geometries(q,grid_degrees=30,max_wkt_chars=120000,max_islands_per_block=125)
original=pd.DataFrame(campaign["ledger"])
m=original.merge(blocks,on="block_id",suffixes=("_original","_new"),how="outer",indicator=True)
m["hash_match"]=m.geometry_wkt_sha256_original.eq(m.geometry_wkt_sha256_new)
m["count_match"]=m.n_islands_original.eq(m.n_islands_new)
m["query_hash_match"]=m.query_geometry_sha256_original.eq(m.query_geometry_sha256_new)
assert len(original)==103
members.to_csv(out/"members.csv",index=False)
m[["block_id","hash_match","count_match","query_hash_match","_merge"]].to_csv(out/"block_comparison.csv",index=False)
receipt={"geometry_source_sha256":checksum(src),"islands":len(u),"historical_observed_ids_match":overlap,"historical_observed_ids":len(ids),"generated_blocks":len(blocks),"original_blocks":len(original),"matching_wkt_hash":int(m.hash_match.sum()),"matching_query_geometry_hash":int(m.query_hash_match.sum()),"matching_member_count":int(m.count_match.sum()),"original_frozen_artifact_byte_identity_certified":False}
(out/"geometry_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("GEOMETRY_RECEIPT "+json.dumps(receipt),flush=True)
