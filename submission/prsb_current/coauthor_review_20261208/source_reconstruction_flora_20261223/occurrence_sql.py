"""Stable Pandas-to-DuckDB interface for original GBIF occurrence deduplication."""
import duckdb
import numpy as np
import pandas as pd

def append_occ(con, frame, offset):
    a=frame.loc[frame.island_id.notna(),["gbif_id","island_id","species","coordinate_uncertainty_m"]].copy()
    if a.empty:return 0
    for k in ("gbif_id","species"):
        a[k]=a[k].fillna("").str.strip().astype(object)
    a["island_id"]=a.island_id.astype(object)
    a["uncertainty"]=pd.to_numeric(a.coordinate_uncertainty_m,errors="coerce").astype("float64")
    a["seq"]=np.arange(offset,offset+len(a),dtype=np.int64)
    # Register only classic NumPy/object-backed columns. In pandas 3.x the
    # new default str dtype is not recognized by DuckDB 1.4.2.
    chunk=a[["gbif_id","island_id","species","uncertainty","seq"]]
    con.register("chunk",chunk)
    try:con.execute("INSERT INTO occ SELECT gbif_id,island_id,species,uncertainty,seq FROM chunk")
    finally:con.unregister("chunk")
    return len(a)

def make_winners(con):
    con.execute("""CREATE TABLE winners AS SELECT island_id,species FROM occ
    QUALIFY gbif_id='' OR row_number() OVER(PARTITION BY gbif_id ORDER BY uncertainty NULLS LAST,seq)=1""")

def smoke():
    con=duckdb.connect()
    con.execute("CREATE TABLE occ (gbif_id VARCHAR, island_id VARCHAR, species VARCHAR, uncertainty DOUBLE, seq BIGINT)")
    first=pd.DataFrame({"gbif_id":["x","x","y","",None,"z"],"island_id":["i","j","i","i","i",None],"species":["A","B","C","D","D","Z"],"coordinate_uncertainty_m":["10","2",None,"","5","1"]})
    second=pd.DataFrame({"gbif_id":["y","y"],"island_id":["k","l"],"species":["E","F"],"coordinate_uncertainty_m":["1","1"]})
    n=append_occ(con,first,0)
    assert n==5 and append_occ(con,second,n)==2
    make_winners(con)
    assert con.execute("SELECT island_id,species FROM winners ORDER BY island_id,species").fetchall()==[("i","D"),("i","D"),("j","B"),("k","E")]
    assert con.execute("SELECT DISTINCT island_id,species FROM winners ORDER BY island_id,species").df().shape==(3,2)
    print("DUCKDB_INTERFACE_TEST_PASS",pd.__version__,duckdb.__version__,flush=True)

if __name__=="__main__":smoke()
