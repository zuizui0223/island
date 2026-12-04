"""Intake of Marshall et al. 2026 island bee checklists, not an interaction study.
Archive inventory and outcome-blind geographic support; no trait or occurrence model."""
import argparse,hashlib,io,json,os,re,zipfile
from pathlib import Path,PurePosixPath
import requests
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely import make_valid
from hawkmoth_global_gbif_collect import polygons,get,dump
from chapter1_flower_axis_decoupling import digest,LOCK
DOI="10.5281/zenodo.23222636"
URL="https://zenodo.org/api/records/23222636"
GEO_URL="https://raw.githubusercontent.com/zuizui0223/island/d4a5dafab5f0737ea6c1c1c0263fc20decf6035c/results/geography_20260924/corrected_geography_covariates.csv"
GEO_SHA="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
MAX_FILE=300_000_000
MAX_TOTAL=350_000_000
def table(d):
    out={"rows":len(d),"columns":[str(c) for c in d],"exact_duplicate_rows":int(d.duplicated().sum()),"fields":{}}
    for c in d:
        s=d[c].dropna().astype(str).str.strip()
        s=s[s.ne("")]
        k={"nonempty":len(s),"unique":int(s.nunique())}
        if s.nunique()<=24:k["values"]=s.value_counts().to_dict()
        if re.search(r"species|taxon|genus|status|origin|island|gift|native|intro|bombus|region|family",str(c),re.I):
            k["example_values"]=s.drop_duplicates().head(5).tolist()
        out["fields"][str(c)]=k
    return out
def profile_file(p):
    if p.suffix.lower()==".xlsx":
        with pd.ExcelFile(p) as x:return {"sheets":{s:table(pd.read_excel(x,s,dtype=str)) for s in x.sheet_names}}
    if p.suffix.lower()==".parquet":return table(pd.read_parquet(p))
    for enc in ("utf-8-sig","latin-1"):
        try:
            d=pd.read_csv(p,sep="\t" if p.suffix.lower()==".tsv" else None,engine="python",dtype=str,encoding=enc)
            return table(d)
        except UnicodeDecodeError:continue
    raise ValueError("unreadable table")
def extract(p,dest):
    with zipfile.ZipFile(p) as z:
        if sum(i.file_size for i in z.infolist())>2_000_000_000:raise ValueError("uncompressed budget exceeded")
        assert z.testzip() is None
        for i in z.infolist():
            n=PurePosixPath(i.filename)
            if n.is_absolute() or ".." in n.parts or "\\" in i.filename:raise ValueError("unsafe archive path")
            if not i.is_dir():
                q=dest.joinpath(*n.parts);q.parent.mkdir(parents=True,exist_ok=True)
                with z.open(i) as f,q.open("wb") as w:
                    while b:=f.read(1024*1024):w.write(b)
def geo_profile(g):
    return {"features":len(g),"crs":str(g.crs),"types":g.geom_type.value_counts().to_dict(),
      "attributes":table(pd.DataFrame(g.drop(columns=g.geometry.name))),
      "invalid":int((~g.is_valid).sum()),"empty":int(g.is_empty.sum())}
def crosswalk(g,target,geo):
    # Feature identity only: no checklist/feature join before schema review.
    # Area ratios in EPSG6933 after explicit dateline-wide exclusion.
    assert g.crs is not None
    a=g.to_crs(4326).copy();a["source_feature"]=np.arange(len(a))
    a=a[a.geometry.notna()&~a.is_empty].copy()
    a.geometry=a.geometry.map(make_valid)
    a=a[a.geom_type.isin(["Polygon","MultiPolygon"])]
    aa=a.bounds
    a=a[(aa.maxx-aa.minx)<180].copy()
    b=target.copy();bb=b.bounds;b=b[(bb.maxx-bb.minx)<180].copy()
    a=a[["source_feature","geometry"]].to_crs(6933);b=b[["island_id","geometry"]].to_crs(6933)
    a=a[a.area.gt(0)];b=b[b.area.gt(0)]
    candidates=gpd.sjoin(a,b,how="inner",predicate="intersects")
    pairs=[]
    for i,r in candidates.iterrows():
        x=a.loc[i].geometry;y=b.loc[r.index_right].geometry
        m=x.intersection(y).area
        if m>0:pairs.append((int(r.source_feature),str(r.island_id),m/x.area,m/y.area))
    q=pd.DataFrame(pairs,columns=["feature","island_id","source_fraction","target_fraction"])
    out={"source_features":len(g),"eligible_source_features":len(a),"eligible_target_islands":len(b),"intersecting_pairs":len(q),"thresholds":{}}
    for t in (.8,.9,.95):
        s=q[(q.source_fraction>=t)&(q.target_fraction>=t)]
        u=s[s.feature.map(s.feature.value_counts()).eq(1)&s.island_id.map(s.island_id.value_counts()).eq(1)]
        m=u.merge(geo[["island_id","analysis_regime","spatial_block"]],on="island_id",validate="one_to_one")
        out["thresholds"][str(t)]={"candidate_pairs":len(s),"unique_pairs":len(u),"regime_counts":m.analysis_regime.value_counts().to_dict(),"blocks":int(m.spatial_block.nunique())}
    return out
def test():
    from shapely.geometry import box
    g=gpd.GeoDataFrame({"geometry":[box(0,0,1,1),box(3,3,4,4)]},crs=4326)
    b=gpd.GeoDataFrame({"island_id":["a","b"],"geometry":[box(0,0,1,1),box(3,3,3.5,4)]},crs=4326)
    d=pd.DataFrame({"island_id":["a","b"],"analysis_regime":["trop","trop"],"spatial_block":["1","2"]})
    assert crosswalk(g,b,d)["thresholds"]["0.9"]["unique_pairs"]==1
    print("MARSHALL_INTAKE_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser();p.add_argument("--work",type=Path);p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    report={"doi":DOI,"article_doi":"10.1038/s41586-026-11325-6","warning":"Public source preflight, not a confirmed checklist-to-flora join. Feature-level geometric candidates only; aggregated archipelagos, dateline and source boundaries require review. Checklist presence not interaction, checklist non-record not verified biological absence; original occurrence sources may overlap GBIF. No outcome fit or Article A change.","files":[],"tables":[],"geometry":[]}
    try:
        r=requests.get(URL,timeout=(15,45));r.raise_for_status();meta=r.json()
        assert str(meta["id"])=="23222636" and meta["doi"]==DOI
        report["metadata"]={k:meta.get("metadata",{}).get(k) for k in ("title","publication_date","version","license","resource_type")}
        fs=meta["files"];report["inventory"]=[{k:x.get(k) for k in ("key","size","checksum","links")} for x in fs]
        root=a.work/"source";root.mkdir(exist_ok=True);used=0
        for i,x in enumerate(fs):
            n=x["key"];size=int(x["size"]);q={"name":n,"size":size,"checksum":x.get("checksum")}
            report["files"].append(q)
            if not n.lower().endswith((".zip",".csv",".tsv",".xlsx",".parquet",".gpkg",".geojson",".shp",".shx",".dbf",".prj",".cpg",".rds",".rdata",".txt",".md")):
                q["status"]="not_data_format";continue
            if size>MAX_FILE or used+size>MAX_TOTAL:q["status"]="size_budget";continue
            try:
                assert Path(n).name==n
                dest=root/n
                get(x["links"]["self"],dest,MAX_FILE)
                assert dest.stat().st_size==size
                typ,expected=x["checksum"].split(":",1);h=hashlib.new(typ)
                with dest.open("rb") as f:
                    while b:=f.read(1024*1024):h.update(b)
                assert h.hexdigest()==expected
                q["sha256"]=digest(dest);used+=size;q["status"]="verified"
                if dest.suffix.lower()==".zip":
                    with zipfile.ZipFile(dest) as z:q["archive_members"]=[{"name":i.filename,"bytes":i.file_size} for i in z.infolist() if not i.is_dir()]
                    extract(dest,root/("archive_"+str(i)))
            except Exception as e:q["status"]="failed";q["error"]=str(e)[:300]
        for f in sorted(root.rglob("*")):
            if not f.is_file():continue
            rel=str(f.relative_to(root));s=f.suffix.lower()
            if s in (".csv",".tsv",".xlsx",".parquet") and f.stat().st_size<=100_000_000:
                try:report["tables"].append({"path":rel,"sha256":digest(f),"profile":profile_file(f)})
                except Exception as e:report["tables"].append({"path":rel,"error":str(e)[:300]})
            elif s in (".rds",".rdata"):report["tables"].append({"path":rel,"status":"R_serialized_schema_not_inspected"})
        gp=[f for f in sorted(root.rglob("*")) if f.is_file() and f.suffix.lower() in (".shp",".gpkg",".geojson")]
        if gp:
            gf=a.work/"geo.csv";get(GEO_URL,gf,10_000_000);assert digest(gf)==GEO_SHA
            geo=pd.read_csv(gf);gdir=a.work/"gshhg";gdir.mkdir(exist_ok=True)
            target,ta=polygons(geo,gdir);assert ta["exact_polygon_ids"]==8264
            report["target_geography"]=ta
            for f in gp:
                try:
                    g=gpd.read_file(f);q={"path":str(f.relative_to(root)),"profile":geo_profile(g)}
                    q["crosswalk"]=crosswalk(g,target,geo);report["geometry"].append(q)
                except Exception as e:report["geometry"].append({"path":str(f.relative_to(root)),"error":str(e)[:300]})
        report["status"]="data_profiled" if report["tables"] or report["geometry"] else "data_archive_verified_schema_unavailable" if any(x.get("status")=="verified" and x["name"]=="Data.zip" for x in report["files"]) else "metadata_or_code_only"
    except Exception as e:report["status"]="blocked";report["error"]=str(e)[:500]
    dump(a.out/"receipt.json",report)
    print("MARSHALL_INTAKE",json.dumps({"status":report["status"],"metadata":report.get("metadata"),"files":report["files"],"tables":[{"path":x["path"],"rows":x.get("profile",{}).get("rows"),"columns":x.get("profile",{}).get("columns"),"status":x.get("status"),"error":x.get("error")} for x in report["tables"]],"geometry":[{"path":x["path"],"crosswalk":x.get("crosswalk"),"error":x.get("error")} for x in report["geometry"]],"error":report.get("error")},allow_nan=False),flush=True)
if __name__=="__main__":main()
