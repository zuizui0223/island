"""Bounded, anonymous support check; no animal/plant effect fit."""
import argparse, hashlib, io, json, re, sys, unicodedata, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import geopandas as gpd
from shapely import make_valid
from shapely.geometry import Point,Polygon,MultiPolygon
from shapely.ops import unary_union
from chapter1_flower_axis_decoupling import LOCK,digest,trait_pairs,make_frame

def norm(x):
    return re.sub(r"[^a-z0-9]","",unicodedata.normalize("NFKD",x).encode("ascii","ignore").decode().lower())

def download(url,path,limit):
    with requests.get(url,stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        total=0
        with path.open("wb") as f:
            for b in r.iter_content(1024*1024):
                total+=len(b)
                if total>limit: raise ValueError("download exceeds bound")
                f.write(b)

def anchor_options(path,country,aliases):
    with zipfile.ZipFile(path) as z:
        if z.testzip(): raise ValueError("gazetteer CRC")
        f=[n for n in z.namelist() if Path(n).name==country+".txt"]
        if len(f)!=1: raise ValueError("gazetteer file mismatch")
        for line in z.read(f[0]).decode("utf-8").splitlines():
            r=line.split("\t")
            if len(r)<19 or r[6]!="T" or r[7]!="ISL" or r[8]!=country: continue
            names={norm(r[1]),norm(r[2]),*(norm(x) for x in r[3].split(","))}
            if names & aliases:
                yield r[0],float(r[4]),float(r[5])

def original_geom(parts):
    g=make_valid(unary_union(parts))
    g=make_valid(g)
    if isinstance(g,(Polygon,MultiPolygon)): return g
    p=[x for x in getattr(g,"geoms",[]) if isinstance(x,Polygon)]
    return MultiPolygon(p) if len(p)>1 else p[0] if p else None

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","candidate","workdir","out"): p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h: raise ValueError("protected parent hash mismatch: "+k)
    g=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    f=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    l=pd.read_csv(a.ledger,dtype=str)
    assert len(g)==8264 and g.island_id.is_unique and len(f)==1039757 and f.island_id.nunique()==4505
    assert not f.duplicated(["island_id","accepted_species"]).any()
    c=pd.read_csv(a.candidate)
    assert len(c)==10 and c.measured_feeders.ge(5).all()
    w=a.workdir;w.mkdir(parents=True,exist_ok=True)
    # No output-adaptive matching: exact ISL feature names and explicit aliases;
    # multiple gazetteer points only qualify if all intersect the same locked island.
    sources={};anchors={};fail={}
    for country in sorted(c.gazetteer_country.unique()):
        z=w/(country+".zip")
        try:
            download("https://download.geonames.org/export/dump/"+country+".zip",z,50_000_000)
            sources[country]=digest(z)
        except Exception as e: fail[country]=str(e)[:200]
    for i,row in c.iterrows():
        if row.gazetteer_country in fail: anchors[i]=[];continue
        anchors[i]=list(anchor_options(w/(row.gazetteer_country+".zip"),row.gazetteer_country,{norm(x) for x in row.aliases.split("|")}))
    if any(anchors.values()):
        z=w/"gshhg.zip"
        download("https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip",z,300_000_000)
        sources["gshhg"]=digest(z)
        with zipfile.ZipFile(z) as arc:
            files=[n for n in arc.namelist() if Path(n).name.startswith("GSHHS_h_L1.")]
            if not files:raise ValueError("original high shoreline not found")
            for n in files: (w/Path(n).name).write_bytes(arc.read(n))
        coast=gpd.read_file(w/"GSHHS_h_L1.shp")
        if coast.crs is None: coast=coast.set_crs(4326)
        coast=coast.to_crs(4326)
        key=next(k for k in ("id","ID") if k in coast)
        idx=coast.sindex
        lookup=set(g.island_id)
        selected={}
        outcomes={}
        for i,options in anchors.items():
            ids=set();uncertain=False
            for _,lat,lon in options:
                pt=Point(lon,lat)
                hits=[j for j in idx.query(pt) if coast.geometry.iloc[j].covers(pt)]
                if len(hits)!=1:uncertain=True;continue
                feature=coast.iloc[hits[0]][key]
                geom=original_geom(coast.loc[coast[key]==feature,"geometry"].tolist())
                if geom is None:uncertain=True;continue
                identifier="gshhg_2.3.7_h_"+hashlib.sha256(geom.wkb).hexdigest()[:20]
                if identifier not in lookup:uncertain=True;continue
                ids.add(identifier)
            if len(ids)==1 and not uncertain and options:
                selected[i]=next(iter(ids));outcomes[str(i)]="unique_locked_polygon"
            elif not options:outcomes[str(i)]="gazetteer_unavailable_or_no_exact_name"
            else:outcomes[str(i)]="ambiguous_or_not_in_locked_universe"
    else:
        selected={};outcomes={str(i):"gazetteer_unavailable_or_no_exact_name" for i in anchors}
    # Exclude duplicate geographic units rather than counting as independent islands.
    freq=pd.Series(list(selected.values()),dtype=str).value_counts()
    selected={i:v for i,v in selected.items() if freq[v]==1}
    matched=set(selected.values())
    counts={}
    for scope in ("all_recorded","literal_native","high_only"):
        v=trait_pairs(l,scope=="high_only")
        d,_,_,_=make_frame(f,v,g,scope)
        dd=d[d.island_id.isin(matched)&d.analysis_regime.eq("tropical")]
        ok=dd[dd.deep_n.ge(5)&dd.shallow_n.ge(5)&dd.carrier_n.ge(10)]
        parent=d[d.analysis_regime.eq("tropical")&d.deep_n.ge(5)&d.shallow_n.ge(5)&d.carrier_n.ge(10)]
        if scope=="all_recorded" and len(parent)!=257:raise ValueError("parent 257-island cohort not reproduced")
        counts[scope]={"tropical_parent_eligible":len(parent),"matched_islands_with_any_paired_carriers":len(dd),
                       "same_island_eligible":len(ok),"distinct_spatial_blocks":int(ok.spatial_block.nunique())}
    report={"scope":"source and same-island overlap audit only","source_hashes":sources,
            "gazetteer_failures":fail,"animal_named_candidates":len(c),"exact_name_anchor_counts":[len(anchors[i]) for i in range(len(c))],
            "candidate_match_outcome_counts":pd.Series(outcomes).value_counts().to_dict(),
            "unique_frozen_island_matches":len(matched),"plant_support":counts,
            "min_islands":50,"min_blocks":10,"fit_allowed":False,
            "reason":"animal candidate ceiling 10 < 50; no plant-animal model fitted; no inferred absences or native status"}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps(report,ensure_ascii=False,indent=2))
if __name__=="__main__":main()
