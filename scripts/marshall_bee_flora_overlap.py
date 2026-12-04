"""Outcome-blind Marshall bee checklist to own-flora overlap gate, not a fit.
Run inside original island runner; export aggregate receipts only.
"""
import argparse, json, re
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from shapely import make_valid
from marshall_island_bee_intake import URL, DOI, get, extract, polygons
from chapter1_flower_axis_decoupling import LOCK, digest, trait_pairs, make_frame, REGIONS

DATA_SHA="76c05d284c6c2b7d6766f6f779b5e5746baab8d5c2da45725422251ac9e1224f"
CODE_SHA="9535b6b76fc07c1d0821ab441ce0a08f068729ed460b0f965787d074adb3c4af"
THRESHOLDS=(.8,.9,.95)
EXPECTED={.8:270,.9:234,.95:160}

def read_public_csv(path):
    # Match the verified intake's strict UTF-8 then Latin-1 decoding.
    # Never drop or replace undecodable bytes; record the chosen codec.
    for enc in ("utf-8-sig","latin-1"):
        try:
            return pd.read_csv(path,dtype=str,encoding=enc),enc
        except UnicodeDecodeError:
            if enc=="latin-1":raise
    raise ValueError("unreadable locked CSV")

def ids(s):
    t=s.astype("string").str.strip()
    if not t.str.fullmatch(r"\d+(?:\.0+)?").fillna(False).all():
        raise ValueError("noncanonical OBJECTID_1; no fuzzy join")
    return t.str.replace(r"\.0+$","",regex=True).astype("int64")

def label(s):
    return s.astype("string").str.strip().str.casefold().str.replace(r"\s+"," ",regex=True)

def pairs(g,target):
    if "OBJECTID_1" not in g: raise ValueError("geometry lacks exact checklist ID")
    a=g.to_crs(4326).copy().reset_index(drop=True)
    a["sid"]=ids(a.OBJECTID_1)
    if not a.sid.is_unique: raise ValueError("geometry ID duplicated")
    a=a[a.geometry.notna()&~a.is_empty].copy()
    a.geometry=a.geometry.map(make_valid)
    a=a[a.geom_type.isin(["Polygon","MultiPolygon"])]
    aa=a.bounds; a=a[(aa.maxx-aa.minx)<180].copy()
    b=target.copy().reset_index(drop=True);bb=b.bounds
    b=b[(bb.maxx-bb.minx)<180].copy()
    a=a[["sid","geometry"]].to_crs(6933); b=b[["island_id","geometry"]].to_crs(6933)
    a=a[a.area.gt(0)];b=b[b.area.gt(0)]
    r=[]
    for i,z in gpd.sjoin(a,b,how="inner",predicate="intersects").iterrows():
        x=a.loc[i].geometry;y=b.loc[z.index_right].geometry;m=x.intersection(y).area
        if m>0:r.append((int(z.sid),str(z.island_id),m/x.area,m/y.area))
    return pd.DataFrame(r,columns=["sid","island_id","source_fraction","target_fraction"])

def unique(q,t):
    z=q[q.source_fraction.ge(t)&q.target_fraction.ge(t)].copy()
    return z[z.sid.map(z.sid.value_counts()).eq(1)&z.island_id.map(z.island_id.value_counts()).eq(1)].copy()

def numbers(s):
    return pd.to_numeric(s,errors="coerce").replace([np.inf,-np.inf],np.nan)

def field_summary(s):
    x=numbers(s)
    return {"nonmissing_numeric":int(x.notna().sum()),"min":float(x.min()) if x.notna().any() else None,
            "median":float(x.median()) if x.notna().any() else None,"max":float(x.max()) if x.notna().any() else None}

def audit_tables(g,c,m):
    for d,cols in [(c,["OBJECTID_1","IslandName","full_name","Uncertain","NonNative"]),
                   (m,["OBJECTID_1","IslandName","FinalRichNat","n_records","Cov","coverage_adj"])]:
        if not set(cols)<=set(d):raise ValueError("source table schema changed")
        d["sid"]=ids(d.OBJECTID_1)
    if not m.sid.is_unique:raise ValueError("model table ID duplicated")
    g=g.copy();g["sid"]=ids(g.OBJECTID_1)
    if not g.sid.is_unique:raise ValueError("geometry ID duplicated")
    names=c.assign(nm=label(c.IslandName)).groupby("sid").nm.agg(lambda x:x.dropna().unique().tolist())
    m=m.copy();m["nm"]=label(m.IslandName)
    m["checklist_name_match"]=[pd.notna(n) and len(names.get(i,[]))==1 and names.get(i,[])[0]==n for i,n in zip(m.sid,m.nm)]
    if "IslandName" in g:
        gn=g.set_index("sid").IslandName
        gn=label(gn)
        m["geometry_name_match"]=m.sid.map(gn).eq(m.nm).fillna(False)
    else:
        m["geometry_name_match"]=m.sid.isin(g.sid) # exact key; report no independent geometry name
    c=c.copy()
    c["taxon"]=c.full_name.astype("string").str.strip()
    c["named"]=c.taxon.str.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+").fillna(False)
    c["bombus_record"]=c.named & c.taxon.str.startswith("Bombus ").fillna(False)
    cg=c.groupby("sid")
    m["checklist_rows"]=m.sid.map(cg.size()).fillna(0).astype(int)
    m["named_taxa"]=m.sid.map(c[c.named].groupby("sid").taxon.nunique()).fillna(0).astype(int)
    m["bombus_positive_record"]=m.sid.isin(c.loc[c.bombus_record,"sid"])
    for k in ["FinalRichNat","n_records","Cov","coverage_adj"]:m[k]=numbers(m[k])
    m["model_eligible"]=m.checklist_name_match & m.geometry_name_match & m.named_taxa.gt(0) & m.FinalRichNat.ge(0)
    flags={k:{str(a):int(b) for a,b in c[k].fillna("<missing>").value_counts().items()} for k in ["Uncertain","NonNative"]}
    return m,{"checklist_rows":len(c),"checklist_units":int(c.sid.nunique()),"model_units":len(m),
      "geometry_units":len(g),"model_checklist_name_matches":int(m.checklist_name_match.sum()),
      "model_geometry_name_or_key_matches":int(m.geometry_name_match.sum()),
      "geometry_name_available":"IslandName" in g,"model_eligible":int(m.model_eligible.sum()),
      "explicit_binomial_rows":int(c.named.sum()),"flag_counts":flags,
      "model_fields":{k:field_summary(m[k]) for k in ["FinalRichNat","n_records","Cov","coverage_adj"]},
      "native_bombus_not_inferred":True}

def count(d):
    return {"islands":len(d),"blocks":int(d.spatial_block.nunique()),
      "positive_bombus_records":int(d.bombus_positive_record.sum()),
      "native_richness_summary":field_summary(d.FinalRichNat),
      "coverage_summary":field_summary(d.Cov),
      "candidate_gate_50_islands_10_blocks":bool(len(d)>=50 and d.spatial_block.nunique()>=10)}

def panel(p,m,d):
    x=p.merge(m.loc[m.model_eligible,["sid","FinalRichNat","n_records","Cov","coverage_adj","bombus_positive_record"]],on="sid",validate="one_to_one")
    z=d.merge(x,on="island_id",validate="one_to_one")
    result={}
    for region in REGIONS:
        r=z[z.analysis_regime.eq(region)]
        result[region]={"any_paired_carriers":count(r),
           "n10":count(r[r.carrier_n.ge(10)]),
           "n10_both_depth_groups_n5":count(r[r.carrier_n.ge(10)&r.deep_n.ge(5)&r.shallow_n.ge(5)])}
    return result

def self_test():
    from shapely.geometry import box
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as tmp:
        f=Path(tmp)/"test.csv"
        f.write_bytes("IslandName\nRéunion\n".encode("latin-1"))
        x,enc=read_public_csv(f)
        assert enc=="latin-1" and x.IslandName.iloc[0]=="Réunion"
        f.write_bytes("IslandName\nRéunion\n".encode("utf-8"))
        x,enc=read_public_csv(f)
        assert enc=="utf-8-sig" and x.IslandName.iloc[0]=="Réunion"
    g=gpd.GeoDataFrame({"OBJECTID_1":[10,20],"IslandName":["A","B"],"geometry":[box(0,0,1,1),box(3,3,4,4)]},crs=4326)
    b=gpd.GeoDataFrame({"island_id":["x","y"],"geometry":[box(0,0,1,1),box(3,3,3.5,4)]},crs=4326)
    assert len(unique(pairs(g,b),.9))==1
    c=pd.DataFrame({"OBJECTID_1":["10","20"],"IslandName":["A","B"],"full_name":["Bombus testus","Apis testus"],"Uncertain":["0","1"],"NonNative":["0","0"]})
    m=pd.DataFrame({"OBJECTID_1":["10.0","20"],"IslandName":["A","wrong"],"FinalRichNat":["1","2"],"n_records":["10","10"],"Cov":[".9",".9"],"coverage_adj":["1","2"]})
    x,a=audit_tables(g,c,m)
    assert x.model_eligible.tolist()==[True,False] and x.bombus_positive_record.tolist()==[True,False]
    d=pd.DataFrame({"island_id":["x"],"analysis_regime":["tropical"],"spatial_block":["b"],"carrier_n":[10],"deep_n":[5],"shallow_n":[5]})
    y=panel(unique(pairs(g,b),.9),x,d)
    assert y["tropical"]["n10_both_depth_groups_n5"]["islands"]==1
    assert not y["tropical"]["n10_both_depth_groups_n5"]["candidate_gate_50_islands_10_blocks"]
    print("MARSHALL_FLORA_OVERLAP_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ["flora","ledger","geography","work","out"]:p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test();return
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h:raise ValueError("protected input hash mismatch "+k)
    a.work.mkdir(parents=True,exist_ok=True);a.out.parent.mkdir(parents=True,exist_ok=True)
    r=requests.get(URL,timeout=(15,45));r.raise_for_status();j=r.json()
    assert j["doi"]==DOI and str(j["id"])=="23222636"
    data={x["key"]:x for x in j["files"]}
    for n,h,limit,dest in [("Data.zip",DATA_SHA,300_000_000,"data"),("R Code.zip",CODE_SHA,1_000_000,"code")]:
        z=a.work/n;get(data[n]["links"]["self"],z,limit)
        if digest(z)!=h:raise ValueError("public archive hash mismatch "+n)
        extract(z,a.work/dest)
    root=a.work/"data"/"Data"
    g=gpd.read_file(root/"islands.shp")
    c,cenc=read_public_csv(root/"islandspecieslist.csv")
    m,menc=read_public_csv(root/"model_table.csv")
    print("MARSHALL_CSV_DECODERS "+json.dumps({"checklist":cenc,"model":menc}),flush=True)
    assert len(g)==309 and len(c)==11424 and len(m)==305
    m,table=audit_tables(g,c,m)
    table["csv_decoders"]={"checklist":cenc,"model":menc}
    print("MARSHALL_TABLE_AUDIT "+json.dumps(table,allow_nan=False),flush=True)
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    assert len(geo)==8264 and geo.island_id.is_unique and len(flora)==1039757 and flora.island_id.nunique()==4505
    assert not flora.duplicated(["island_id","accepted_species"]).any()
    gd=a.work/"gshhg";gd.mkdir(exist_ok=True)
    target,ta=polygons(geo,gd);assert ta["exact_polygon_ids"]==8264
    q=pairs(g,target);assert len(q)==468
    report={"source_doi":DOI,"data_sha256":DATA_SHA,"code_sha256":CODE_SHA,
      "protected_parent_hashes":LOCK,"tables":table,"geometry":{},"support":{},
      "gate":"Same-island roster only; >=50 islands and >=10 blocks within region; additional semantic/effort/source applicability gates before fit",
      "warning":"No model fit. Presence-only Bombus record count includes unresolved origin; no non-detection or absence interpretation. FinalRichNat is published field, not independently audited native richness. No raw keys/rows exported; no Article A change."}
    for t in THRESHOLDS:
        z=unique(q,t)
        if len(z)!=EXPECTED[t]:raise ValueError("intake crosswalk count not reproduced")
        report["geometry"][str(t)]={"unique":len(z),"eligible_table_joins":int(z.sid.isin(m.loc[m.model_eligible,"sid"]).sum())}
    for scope in ["all_recorded","literal_native","high_only"]:
        v=trait_pairs(ledger,scope=="high_only");d,_,_,_=make_frame(flora,v,geo,scope)
        parent=d[d.analysis_regime.eq("tropical")&d.carrier_n.ge(10)&d.deep_n.ge(5)&d.shallow_n.ge(5)]
        if scope=="all_recorded" and len(parent)!=257:raise ValueError("original 257 tropical carrier cohort not reproduced")
        report["support"][scope]={"tropical_parent":len(parent),"thresholds":{str(t):panel(unique(q,t),m,d) for t in THRESHOLDS}}
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("MARSHALL_FLORA_OVERLAP "+json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
