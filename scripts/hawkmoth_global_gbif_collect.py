"""Source-locked GBIF -> exact frozen island IDs -> anonymous own-flora overlap.
No island-level or species-level protected rows leave the runner. No fit.
"""
import argparse,hashlib,io,json,math,os,time,zipfile
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from shapely import make_valid
from shapely.geometry import Polygon,MultiPolygon
from shapely.ops import unary_union
from chapter1_flower_axis_decoupling import LOCK,digest,trait_pairs,make_frame,REGIONS

GSHHG="https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip"
GSHHG_SHA="8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41"
API="https://api.gbif.org/v1"
SCOPE=("known_1km","including_unknown")
OBS={"HUMAN_OBSERVATION","OBSERVATION","PRESERVED_SPECIMEN","MACHINE_OBSERVATION","MATERIAL_SAMPLE"}
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def get(url,path,limit):
    with requests.get(url,stream=True,timeout=(20,180),headers={"User-Agent":"island-hawkmoth-bridge/1.0"}) as r:
        r.raise_for_status()
        n=0
        with path.open("wb") as f:
            for b in r.iter_content(1024*1024):
                n+=len(b)
                if n>limit:raise ValueError("download exceeds size limit")
                f.write(b)
def polygons(geography,work):
    p=work/"gshhg.zip";get(GSHHG,p,300_000_000)
    if digest(p)!=GSHHG_SHA:raise ValueError("GSHHG source hash mismatch")
    with zipfile.ZipFile(p) as z:
        for n in z.namelist():
            if Path(n).name.startswith("GSHHS_h_L1."):
                (work/Path(n).name).write_bytes(z.read(n))
    coast=gpd.read_file(work/"GSHHS_h_L1.shp")
    if coast.crs is None:coast=coast.set_crs(4326)
    coast=coast.to_crs(4326)
    k=next(x for x in ("id","ID") if x in coast)
    expected=set(geography.island_id)
    rows=[]
    # Reconstruct the historical original (id, not sibling_id) island identities.
    for _,v in coast.groupby(k,sort=True,dropna=False):
        geom=make_valid(make_valid(unary_union(v.geometry.tolist())))
        if not isinstance(geom,(Polygon,MultiPolygon)):
            pp=[g for g in getattr(geom,"geoms",[]) if isinstance(g,Polygon)]
            if not pp:continue
            geom=MultiPolygon(pp) if len(pp)>1 else pp[0]
        if geom.is_empty:continue
        ident="gshhg_2.3.7_h_"+hashlib.sha256(geom.wkb).hexdigest()[:20]
        if ident in expected:rows.append((ident,geom))
    g=gpd.GeoDataFrame(rows,columns=["island_id","geometry"],geometry="geometry",crs=4326)
    if g.empty or not g.island_id.is_unique:raise ValueError("empty or duplicate exact geography")
    return g,{"expected":len(expected),"exact_polygon_ids":len(g),"unmatched":len(expected-set(g.island_id)),"sha256":GSHHG_SHA}
def verify_download(source,work):
    r=json.loads((source/"receipt.json").read_text());req=json.loads((source/"request.json").read_text());t=json.loads((source/"taxonomy.json").read_text())
    key=r.get("download_key")
    if not key:raise ValueError("no prior submitted GBIF key")
    s=requests.get(API+"/occurrence/download/"+key,timeout=45);s.raise_for_status();s=s.json()
    if s.get("status")!="SUCCEEDED":raise ValueError("prior GBIF download not succeeded: "+str(s.get("status")))
    if s.get("request",{}).get("predicate")!=req["predicate"]:raise ValueError("GBIF predicate differs from archived request")
    if not s.get("doi") or not s.get("downloadLink"):raise ValueError("no DOI or download link")
    p=work/"occurrences.zip";get(s["downloadLink"],p,1_500_000_000)
    return p,t,r,s
def new_acc():return {"keys":set(),"measured":set(),"n_records":0,"datasets":set()}
def update(a,keys,records,datasets,trait):
    a["keys"].update(keys);a["measured"].update(k for k in keys if k in trait);a["n_records"]+=records;a["datasets"].update(datasets)
def collect(p,islands,trait):
    acc={x:defaultdict(new_acc) for x in SCOPE}
    flow=Counter()
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise ValueError("GBIF ZIP CRC failed")
        candidates=[n for n in z.namelist() if n.lower().endswith(".csv")]
        if len(candidates)!=1:raise ValueError("unexpected SIMPLE_CSV archive")
        with z.open(candidates[0]) as f:
            head=pd.read_csv(f,sep="\t",nrows=0)
        colmap={c.lower():c for c in head.columns}
        cols=["gbifid","specieskey","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","datasetkey","basisofrecord","year","occurrencestatus"]
        if not set(cols).issubset(colmap):raise ValueError("required occurrence columns missing: "+str(set(cols)-set(colmap)))
        seen=set()
        with z.open(candidates[0]) as f:
            for q in pd.read_csv(f,sep="\t",usecols=[colmap[x] for x in cols],dtype=str,chunksize=100_000,low_memory=False):
                q.columns=q.columns.str.lower()
                flow["raw_rows"]+=len(q)
                for k in ["specieskey","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","year"]:
                    q[k]=pd.to_numeric(q[k],errors="coerce")
                q=q[q.occurrencestatus.str.upper().eq("PRESENT") & q.basisofrecord.str.upper().isin(OBS)&q.year.between(2010,2025)&q.specieskey.notna()&q.decimallatitude.between(-90,90)&q.decimallongitude.between(-180,180)&q.gbifid.notna()]
                q=q[~(q.decimallatitude.eq(0)&q.decimallongitude.eq(0))]
                q=q.drop_duplicates("gbifid");q=q[~q.gbifid.isin(seen)]
                seen.update(q.gbifid);flow["eligible_unique_rows"]+=len(q)
                q=q[q.coordinateuncertaintyinmeters.isna()|q.coordinateuncertaintyinmeters.between(0,1000)]
                flow["eligible_precision_rows"]+=len(q)
                if q.empty:continue
                pts=gpd.GeoDataFrame(q,geometry=gpd.points_from_xy(q.decimallongitude,q.decimallatitude),crs=4326)
                j=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="within")
                amb=j.gbifid.duplicated(keep=False);flow["ambiguous_polygon_rows"]+=int(amb.sum());j=j[~amb]
                flow["exact_nominal_island_rows"]+=len(j)
                for scope in SCOPE:
                    x=j if scope=="including_unknown" else j[j.coordinateuncertaintyinmeters.notna()]
                    for i,v in x.groupby("island_id"):
                        keys=set(v.specieskey.astype(int));update(acc[scope][i],keys,len(v),set(v.datasetkey.dropna()),trait)
    return acc,dict(flow)
def quantiles(v):
    return [float(x) for x in np.quantile(v,[0,.25,.5,.75,1])] if len(v) else None
def summary(acc,geo,trait,scope):
    rows=[]
    for i,a in acc.items():
        m=a["measured"];keys=a["keys"]
        rows.append({"island_id":i,"measured_species":len(m),"recorded_species":len(keys),"records":a["n_records"],"datasets":len(a["datasets"]),
                    "measured_coverage":len(m)/len(keys),"mean_log_mm":float(np.mean([math.log(trait[k]["proboscis_mm"]) for k in sorted(m)])) if m else np.nan})
    df=pd.DataFrame(rows,columns=["island_id","measured_species","recorded_species","records","datasets","measured_coverage","mean_log_mm"]).merge(geo[["island_id","analysis_regime","spatial_block"]],on="island_id",validate="one_to_one")
    out={}
    for r in ("global",*REGIONS):
        x=df if r=="global" else df[df.analysis_regime.eq(r)]
        ok=x[x.measured_species.ge(5)]
        out[r]={"islands_with_positive_records":len(x),"islands_with_measured_feeder":int(x.measured_species.gt(0).sum()),"islands_ge5_measured":len(ok),"blocks_ge5_measured":int(ok.spatial_block.nunique()),"recorded_species_quantiles_ge5":quantiles(ok.recorded_species.tolist()),"measured_coverage_quantiles_ge5":quantiles(ok.measured_coverage.tolist()),"dataset_count_quantiles_ge5":quantiles(ok.datasets.tolist())}
    return df,out
def overlap(animal,flora,ledger,geo):
    out={}
    for scope in ("all_recorded","literal_native","high_only"):
        v=trait_pairs(ledger,scope=="high_only");d,_,_,_=make_frame(flora,v,geo,scope)
        d=d[d.deep_n.ge(5)&d.shallow_n.ge(5)&d.carrier_n.ge(10)]
        if scope=="all_recorded" and len(d[d.analysis_regime.eq("tropical")])!=257:raise ValueError("frozen 257-island parent not reproduced")
        out[scope]={}
        for region in REGIONS:
            p=d[d.analysis_regime.eq(region)]
            z=p.merge(animal.drop(columns=["analysis_regime","spatial_block"]),on="island_id",validate="one_to_one")
            ok=z[z.measured_species.ge(5)]
            out[scope][region]={"plant_parent":len(p),"plant_with_animal_positive_records":len(z),"matched_ge5_measured":len(ok),"blocks":int(ok.spatial_block.nunique()),"coverage_quantiles":quantiles(ok.measured_coverage.tolist()),"support_gate":bool(len(ok)>=50 and ok.spatial_block.nunique()>=10)}
    return out
def main():
    p=argparse.ArgumentParser()
    for k in ("source","flora","ledger","geography","work","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h:raise ValueError("parent hash mismatch: "+k)
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    if len(geo)!=8264 or len(flora)!=1039757 or not geo.island_id.is_unique:raise ValueError("parent roster mismatch")
    p,t,r,s=verify_download(a.source,a.work)
    trait={int(x["key"]):x for x in t["accepted_unique"]}
    islands,georeport=polygons(geo,a.work)
    acc,flow=collect(p,islands,trait)
    report={"scope":"observed-record support audit; no biological fits", "gbif_key":r["download_key"],"doi":s["doi"],"archive_sha256":digest(p),"download_scope":r["scope"],"reported_total_records":s.get("totalRecords"),"geography":georeport,"record_flow":flow,"n_trait_keys":len(trait),"scopes":{},"fit_performed":False}
    for scope in SCOPE:
        animal,totals=summary(acc[scope],geo,trait,scope)
        report["scopes"][scope]={"observed_animal_support":totals,"matched_plant_support":overlap(animal,flora,ledger,geo)}
    dump(a.out/"receipt.json",report);print(json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
