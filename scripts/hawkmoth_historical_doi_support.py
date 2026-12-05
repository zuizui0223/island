"""Historical DOI-based global hawkmoth source fallback and anonymous overlap audit.
No new GBIF authenticated request, no protected data export, no fit.
"""
import argparse, json, zipfile
from pathlib import Path
from collections import Counter, defaultdict
import pandas as pd
import requests
from hawkmoth_global_gbif_collect import API, get, polygons, collect, summary, overlap, dump, SCOPE
from chapter1_flower_axis_decoupling import LOCK, digest

KEY="0228511-210914110416597"
DOI="10.15468/dl.6a4pz9"
FAMILY=8868
FIRST,LAST=2010,2021
PRE_SHA="a8d830c6919ad6d49252a08cb3c0f53915d589e4d8387fd9915a0f44bb332a51"
FIELDS=["gbifid","specieskey","species","family","decimallatitude","decimallongitude","coordinateuncertaintyinmeters","datasetkey","basisofrecord","year","occurrencestatus"]

def predicates(p):
    yield p
    for x in p.get("predicates",[]):
        yield from predicates(x)
    if isinstance(p.get("predicate"),dict):
        yield from predicates(p["predicate"])

def acquire(work):
    r=requests.get(API+"/occurrence/download/"+KEY,timeout=60)
    r.raise_for_status();s=r.json()
    assert s.get("key")==KEY and s.get("doi")==DOI and s.get("status")=="SUCCEEDED", "source identity"
    pred=s["request"]["predicate"]
    pp=list(predicates(pred))
    # The published mixed-taxonomy source must include the global family, not a few species.
    assert any(p.get("key")=="TAXON_KEY" and str(FAMILY) in [str(v) for v in p.get("values",[p.get("value")])] and p.get("type") in ("in","equals") for p in pp), "whole-family inclusion not verified"
    prohibited={"COUNTRY","CONTINENT","GEOMETRY","DECIMAL_LATITUDE","DECIMAL_LONGITUDE","DATASET_KEY","PUBLISHING_COUNTRY","PUBLISHING_ORG","GADM_GID"}
    assert not any(p.get("key") in prohibited or p.get("type")=="within" for p in pp), "restricted source geography/dataset"
    assert s.get("downloadLink"),"no archived download link"
    print("ARCHIVE_METADATA",json.dumps({"key":KEY,"doi":DOI,"created":s.get("created"),"records":s.get("totalRecords"),"format":s.get("request",{}).get("format"),"predicate":pred}),flush=True)
    p=work/"published.zip";get(s["downloadLink"],p,1_500_000_000)
    return p,s

def normalize(p,work,t):
    # Numeric keys are historical; only exact name + identical accepted key is primary.
    # A current match to a historical name with a different key is counted, never silently rescued.
    trait={int(x["key"]):x for x in t["accepted_unique"]}
    names=defaultdict(set)
    for k,x in trait.items():
        for n in (x["accepted"],x["query"]):
            if n:names[n].add(k)
    nfile=work/"normalized.tsv"
    flow=Counter();key_names=defaultdict(set)
    with zipfile.ZipFile(p) as z:
        if z.testzip():raise ValueError("archive CRC failure")
        fs=[n for n in z.namelist() if Path(n).name=="occurrence.txt"]
        if not fs:fs=[n for n in z.namelist() if n.lower().endswith(".csv")]
        if len(fs)!=1:raise ValueError("archive occurrence file ambiguous")
        with z.open(fs[0]) as f:head=pd.read_csv(f,sep="\t",nrows=0)
        cols={c.lower():c for c in head.columns}
        missing=set(FIELDS)-set(cols)
        if missing:raise ValueError("required archive columns missing: "+str(sorted(missing)))
        with z.open(fs[0]) as f:
            for q in pd.read_csv(f,sep="\t",usecols=[cols[c] for c in FIELDS],dtype=str,chunksize=75000,on_bad_lines="error"):
                q.columns=q.columns.str.lower()
                flow["archive_rows"]+=len(q)
                q=q[q.family.eq("Sphingidae")].copy()
                flow["sphingidae_rows"]+=len(q)
                y=pd.to_numeric(q.year,errors="coerce")
                q=q[y.between(FIRST,LAST)].copy()
                flow["family_year_rows"]+=len(q)
                q=q[q.occurrencestatus.str.upper().eq("PRESENT")].copy()
                flow["positive_family_year_rows"]+=len(q)
                q=q[q.species.notna()&q.specieskey.str.fullmatch(r"\d+",na=False)]
                # Record every observed name per key to detect ambiguous historical concepts.
                for k,n in q[["specieskey","species"]].drop_duplicates().itertuples(index=False,name=None):
                    key_names[int(k)].add(n.strip())
                q.to_csv(nfile,sep="\t",index=False,mode="a",header=not nfile.exists())
    if not nfile.exists():raise ValueError("no eligible archive rows")
    strict={}
    alternate=Counter()
    for k,ns in key_names.items():
        if k in trait:
            expected={trait[k]["query"],trait[k]["accepted"]}
            if ns and ns.issubset(expected):strict[k]=trait[k]
            else:alternate["same_key_name_conflict"]+=1
        elif len(ns)==1 and len(names[next(iter(ns))])==1:
            alternate["different_key_exact_name"]+=1
    out=work/"normalized.zip"
    with zipfile.ZipFile(out,"w",compression=zipfile.ZIP_DEFLATED) as z:z.write(nfile,"occurrence.csv")
    return out,strict,{"flow":dict(flow),"historical_species_keys":len(key_names),"verified_trait_keys_in_archive":len(strict),"unresolved_historical_key_diagnostics":dict(alternate)}

def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","flora","ledger","geography","work","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h:raise ValueError("protected source hash mismatch: "+k)
    t=json.loads((a.preflight/"taxonomy.json").read_text())
    r=json.loads((a.preflight/"receipt.json").read_text())
    assert r["state"]=="credentials_unavailable" and r["unique_accepted"]==162 and len(t["accepted_unique"])==162
    p,s=acquire(a.work)
    n,trait,screen=normalize(p,a.work,t)
    print("ARCHIVE_SCREEN",json.dumps(screen),flush=True)
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    assert len(geo)==8264 and len(flora)==1039757 and geo.island_id.is_unique
    islands,gr=polygons(geo,a.work)
    acc,flow=collect(n,islands,trait)
    report={"scope":"historical DOI source, full-year 2010-2021, support only; not the planned 2010-2025 request","doi":DOI,"key":KEY,"archive_sha256":digest(p),"archive_reported_records":s.get("totalRecords"),"source_created":s.get("created"),"source_predicate":s["request"]["predicate"],"archive_screen":screen,"geometry":gr,"record_flow":flow,"scopes":{},"fit_performed":False}
    for scope in SCOPE:
        d,total=summary(acc[scope],geo,trait,scope)
        report["scopes"][scope]={"observed_animal_support":total,"matched_plant_support":overlap(d,flora,ledger,geo)}
    dump(a.out/"receipt.json",report);print("FINAL_RECEIPT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
