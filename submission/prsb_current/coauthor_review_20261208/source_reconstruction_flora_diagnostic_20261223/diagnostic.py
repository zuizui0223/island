"""Hash each historic GBIF ZIP, assign exact polygons, compare to committed collection keys.
Only reference-row indices and aggregate diagnostics leave runner; no novel raw occurrence records.
"""
import csv, pathlib, sys, hashlib,json,collections,time
import pandas as pd,geopandas as gpd, numpy as np, requests,duckdb
from island_v2.gbif_collect import iter_block_occurrences,assign_occurrences_to_islands
sys.path.insert(0,str(pathlib.Path(__file__).parent.parent/'source_reconstruction_flora_20261223'))
from occurrence_sql import append_occ, make_winners, smoke
smoke()
gdir=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True);shard=int(sys.argv[3]);nshard=int(sys.argv[4])
ref_path=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
ref=pd.read_csv(ref_path,usecols=["island_id","species"],dtype=str).fillna("")
assert len(ref)==1039757 and not ref.duplicated().any()
ref["reference_index"]=np.arange(len(ref))
ref=ref.set_index(["island_id","species"])
manifest=pd.read_csv("data/v2/staging/gbif/collected/collection_manifest.csv",dtype=str)
assert len(manifest)==103
p=pathlib.Path(__file__).parent.parent/"source_reconstruction_phase3_20261222"/"gbif_archive_manifest.tsv"
locked=pd.read_csv(p,sep="\t",dtype=str)
manifest=manifest.merge(locked,left_on="download_key",right_on="key",validate="one_to_one")
assert len(manifest)==103 and (manifest.archive_sha256==manifest.sha256).all() and (manifest.archive_bytes==manifest["size"]).all()
# Only the eight blocks with row-count discrepancies in run 51284093795.
selected=["0013847-260623161305970","0013894-260623161305970","0014220-260623161305970","0014558-260623161305970","0016300-260623161305970","0016967-260623161305970","0017205-260623161305970","0017588-260623161305970"]
manifest=manifest[manifest.download_key.isin(selected)]
assert len(manifest)==len(selected)==8
buckets=[[] for _ in range(nshard)]; totals=[0]*nshard
for row in sorted(manifest.to_dict("records"),key=lambda r:-int(r["size"])):
    i=min(range(nshard),key=lambda k:totals[k]);buckets[i].append(row);totals[i]+=int(row["size"])
islands=gpd.read_file(gdir/"islands.gpkg",layer="islands")
members=pd.read_csv(gdir/"members.csv",dtype=str)
comp=pd.read_csv(gdir/"block_comparison.csv").set_index("block_id")
work=out.parent/("work"+str(shard));work.mkdir(exist_ok=True)
all_indices=set(); receipts=[]
for row in buckets[shard]:
    key=row["key"];block=row["block_id"];z=work/(key+".zip")
    rec={"key":key,"block":block,"status":"started"}
    for attempt in range(3):
        try:
            h=hashlib.sha256()
            with requests.get("https://api.gbif.org/v1/occurrence/download/request/"+key+".zip",stream=True,timeout=(20,120)) as r:
                r.raise_for_status()
                with z.open("wb") as f:
                    for part in r.iter_content(2*1024*1024):
                        if part:h.update(part);f.write(part)
            assert z.stat().st_size==int(row["size"]) and h.hexdigest()==row["sha256"]
            break
        except Exception:
            z.unlink(missing_ok=True)
            if attempt==2:raise
            time.sleep(3*(attempt+1))
    rec["archive_sha256"]=h.hexdigest()
    member_ids=set(members.loc[members.block_id.eq(block),"analysis_island_id"])
    # Separate diagnostic, not original membership replay: test every exact island.
    subset=islands
    rec["geometry_mode"]="all_exact_islands_diagnostic"
    db=work/(key+".duckdb")
    con=duckdb.connect(str(db));con.execute("SET memory_limit='2GB'");con.execute("SET threads=2")
    con.execute("CREATE TABLE occ (gbif_id VARCHAR, island_id VARCHAR, species VARCHAR, uncertainty DOUBLE, seq BIGINT)")
    nsource=nvalid=non=0
    try:
        for frame in iter_block_occurrences(z,chunksize=250000):
            nsource+=int(frame.attrs.get("n_source_rows",len(frame)));nvalid+=len(frame)
            if frame.empty:continue
            # Exact original collector's spatial join, not catchment membership.
            a=assign_occurrences_to_islands(frame,subset)
            non+=append_occ(con,a,non)
        # Original one-block batches use on-island-first GBIF ID deduplication.
        make_winners(con)
        pairs=con.execute("SELECT DISTINCT island_id,species FROM winners WHERE species<>''").df()
        retained=con.execute("SELECT count(*) FROM winners").fetchone()[0]
        merged=pairs.join(ref,on=["island_id","species"])
        indices=set(merged.reference_index.dropna().astype(int))
        all_indices.update(indices)
        rec.update(status="complete",n_source=nsource,n_valid=nvalid,n_on_island=non,n_retained=retained,n_pairs=len(pairs),n_matched_pairs=len(indices),n_new_pairs=len(pairs)-len(indices),source_rows_match=nsource==int(row["n_source_rows"]),exact_rows_match=non==int(row["n_exact_island_rows_before_dedup"]),retained_rows_match=retained==int(row["n_rows_retained_after_global_dedup"]))
        receipts.append(rec);print("BLOCK_RECEIPT "+json.dumps(rec),flush=True)
    finally:
        con.close();z.unlink(missing_ok=True);db.unlink(missing_ok=True)
    # Checkpoint after each block on runner.
    np.save(out/"matched_indices.npy",np.array(sorted(all_indices),dtype=np.int32))
    (out/"block_receipts.json").write_text(json.dumps(receipts,indent=2)+"\n")
assert len(receipts)==len(buckets[shard])
print("SHARD_RECEIPT "+json.dumps({"shard":shard,"completed":len(receipts),"matched_reference_keys":len(all_indices),"new_pair_incidences_upper_bound":sum(r["n_new_pairs"] for r in receipts)}),flush=True)
