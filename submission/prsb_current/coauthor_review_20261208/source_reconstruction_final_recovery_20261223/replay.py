"""Hash each historic GBIF ZIP, assign exact polygons, compare to committed collection keys.
Only reference-row indices and aggregate diagnostics leave runner; no novel raw occurrence records.
"""
import csv, pathlib, sys, hashlib,json,collections,time
import pandas as pd,geopandas as gpd, numpy as np, requests,duckdb
from island_v2.gbif_collect import iter_block_occurrences,assign_occurrences_to_islands
sys.path.insert(0,str(pathlib.Path(__file__).parent.parent/"source_reconstruction_flora_20261223"))
from occurrence_sql import append_occ, make_winners, smoke

import shapely
class PreparedAssignment:
    """Original intersects and lexicographic tie rule; prepare exact polygons once."""
    def __init__(self,islands):
        z=islands.to_crs(4326).sort_values("island_id")
        self.geoms=[]
        for row in z.itertuples():
            g=row.geometry
            shapely.prepare(g)
            self.geoms.append((str(row.island_id),g,g.bounds))
    def assign(self,occ):
        a=occ.reset_index(drop=True).copy()
        x=pd.to_numeric(a.decimal_longitude,errors="coerce").to_numpy(dtype=float)
        y=pd.to_numeric(a.decimal_latitude,errors="coerce").to_numpy(dtype=float)
        ids=np.full(len(a),None,dtype=object); free=np.isfinite(x)&np.isfinite(y)
        for name,g,(x0,y0,x1,y1) in self.geoms:
            p=np.flatnonzero(free&(x>=x0)&(x<=x1)&(y>=y0)&(y<=y1))
            if p.size:
                p=p[shapely.intersects_xy(g,x[p],y[p])]
                ids[p]=name; free[p]=False
        a["island_id"]=ids
        return a


def partitioned_winners(con, folder, n_bucket=64):
    """Partition by exact GBIF ID hash; all copies of an ID share a bucket.
    Hash collisions are harmless because the window still partitions by ID.
    Blank IDs are not deduplicated. Return distinct pairs and retained row count.
    """
    import shutil
    folder=pathlib.Path(folder)
    folder.mkdir(exist_ok=True)
    free=shutil.disk_usage(folder).free
    print("PARTITION_START",n_bucket,"free_bytes",free,flush=True)
    con.execute("SET partitioned_write_max_open_files=8")
    target=str(folder).replace("'","''")
    con.execute(f"""COPY (SELECT *, hash(gbif_id)%{n_bucket} AS bucket FROM occ)
        TO '{target}' (FORMAT PARQUET, COMPRESSION ZSTD, PARTITION_BY (bucket), ROW_GROUP_SIZE 16384)""")
    paths=sorted(folder.glob("bucket=*"))
    assert paths
    pairs=set(); retained=0; assigned=0
    for p in paths:
        files=str(p/"*.parquet")
        q=con.read_parquet(files)
        assigned+=q.aggregate("count(*)").fetchone()[0]
        # Separate partition materialization bounds memory, preserving original tie ordering.
        q.create_view("bucket_input",replace=True)
        con.execute("""CREATE OR REPLACE TEMP TABLE bucket_winners AS
          SELECT island_id,species FROM bucket_input
          QUALIFY gbif_id='' OR row_number() OVER(PARTITION BY gbif_id ORDER BY uncertainty NULLS LAST,seq)=1""")
        retained+=con.execute("SELECT count(*) FROM bucket_winners").fetchone()[0]
        pairs.update(con.execute("SELECT DISTINCT island_id,species FROM bucket_winners WHERE species<>''").fetchall())
        con.execute("DROP TABLE bucket_winners")
        con.execute("DROP VIEW bucket_input")
        print("PARTITION_DONE",p.name,assigned,retained,len(pairs),flush=True)
    assert assigned==con.execute("SELECT count(*) FROM occ").fetchone()[0]
    shutil.rmtree(folder)
    return pd.DataFrame(sorted(pairs),columns=["island_id","species"]),retained

def partition_smoke(folder):
    with duckdb.connect() as c:
        c.execute("CREATE TABLE occ (gbif_id VARCHAR, island_id VARCHAR, species VARCHAR, uncertainty DOUBLE, seq BIGINT)")
        c.execute("""INSERT INTO occ VALUES ('a','z','X',4,0),('a','a','Y',2,1),
        ('b','b','Z',NULL,2),('b','a','Q',NULL,3),('','c','K',NULL,4),('','c','K',NULL,5)""")
        make_winners(c)
        expected=c.execute("SELECT DISTINCT island_id,species FROM winners").fetchall()
        n=c.execute("SELECT count(*) FROM winners").fetchone()[0]
        p,k=partitioned_winners(c,folder,4)
        assert k==n and set(p.itertuples(index=False,name=None))==set(expected)
    print("PARTITION_SMOKE_PASS",flush=True)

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
buckets=[[] for _ in range(nshard)]; totals=[0]*nshard
for row in sorted(manifest.to_dict("records"),key=lambda r:-int(r["size"])):
    i=min(range(nshard),key=lambda k:totals[k]);buckets[i].append(row);totals[i]+=int(row["size"])
islands=gpd.read_file(gdir/"islands.gpkg",layer="islands")
members=pd.read_csv(gdir/"members.csv",dtype=str)
comp=pd.read_csv(gdir/"block_comparison.csv").set_index("block_id")
work=out.parent/("work"+str(shard));work.mkdir(exist_ok=True)
partition_smoke(work/"partition_smoke")
all_indices=set(); receipts=[]
assert shard==0 and nshard==8
assert [r["key"] for r in buckets[shard]]==["0016725-260623161305970"]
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
                        if part:
                            h.update(part);f.write(part)
                            if f.tell()//(512*1024**2)!=(f.tell()-len(part))//(512*1024**2):
                                print("DOWNLOAD_BYTES",f.tell(),flush=True)
            assert z.stat().st_size==int(row["size"]) and h.hexdigest()==row["sha256"]
            break
        except Exception:
            z.unlink(missing_ok=True)
            if attempt==2:raise
            time.sleep(3*(attempt+1))
    rec["archive_sha256"]=h.hexdigest()
    print("ARCHIVE_VERIFIED",key,z.stat().st_size,flush=True)
    member_ids=set(members.loc[members.block_id.eq(block),"analysis_island_id"])
    # When regenerated block identities do not match, use all exact islands as a
    # separate diagnostic and never call it original block replay.
    status=comp.loc[block] if block in comp.index else None
    count_ok=len(member_ids)==int(row["n_block_member_islands"])
    hash_ok=bool(status.hash_match) if status is not None else False
    subset=islands[islands.island_id.isin(member_ids)] if count_ok else islands
    rec["geometry_mode"]="matching_wkt" if hash_ok and count_ok else "regenerated_members_count_only" if count_ok else "all_islands_diagnostic"
    db=work/(key+".duckdb")
    con=duckdb.connect(str(db));con.execute("SET memory_limit='2GB'");con.execute("SET threads=2")
    con.execute("CREATE TABLE occ (gbif_id VARCHAR, island_id VARCHAR, species VARCHAR, uncertainty DOUBLE, seq BIGINT)")
    nsource=nvalid=non=0
    fast=PreparedAssignment(subset)
    print("GEOMETRY_READY",len(subset),rec["geometry_mode"],flush=True)
    try:
        for k,frame in enumerate(iter_block_occurrences(z,chunksize=250000)):
            nsource+=int(frame.attrs.get("n_source_rows",len(frame)));nvalid+=len(frame)
            if frame.empty:continue
            # Exact original collector's spatial join, not catchment membership.
            a=fast.assign(frame)
            if k%20==0:
                sample=frame.iloc[::max(1,len(frame)//10000)].copy()
                expected=assign_occurrences_to_islands(sample,subset).island_id.fillna("").tolist()
                observed=fast.assign(sample).island_id.fillna("").tolist()
                assert expected==observed,("sample mismatch",k)
                print("EXACT_JOIN_SAMPLE_PASS",k,len(sample),flush=True)
            if k%10==0:print("REPLAY_PROGRESS",k,nsource,nvalid,non,flush=True)
            non+=append_occ(con,a,non)
        # Original one-block batches use on-island-first GBIF ID deduplication.
        print("DEDUP_START",nsource,nvalid,non,flush=True)
        z.unlink(missing_ok=True)  # Free the verified archive before partitioning.
        pairs,retained=partitioned_winners(con,work/"partitioned",64)
        print("DEDUP_COMPLETE",retained,len(pairs),flush=True)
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
