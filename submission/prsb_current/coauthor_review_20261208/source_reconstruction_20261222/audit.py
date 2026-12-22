#!/usr/bin/env python3
"""Public API source audit; publish only bibliographic metadata and aggregate SHA/count receipts."""
import argparse, collections, concurrent.futures, csv, hashlib, json, os, re, tempfile, time, zipfile
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote, urljoin, urlsplit
import requests

HERE=Path(__file__).resolve().parent
PREF=HERE.parent/"prsb_preflight_20261222"
if not PREF.exists(): PREF=HERE.parent/"prsb_preflight"
UA="island-article-a-reproducibility-audit/1.0 (academic source metadata; https://github.com/zuizui0223/island)"
H={"User-Agent":UA,"Accept":"application/json"}
NOW=datetime.now(timezone.utc).isoformat()
def getj(url):
    for i in range(2):
        try:
            with requests.get(url,headers=H,timeout=(12,28)) as r:
                if r.status_code in (429,500,502,503,504) and i==0:
                    time.sleep(min(10,int(r.headers.get("Retry-After","2"))) if r.headers.get("Retry-After","2").isdigit() else 2);continue
                if r.status_code!=200:return None,f"http_{r.status_code}"
                return r.json(),"ok"
        except (requests.RequestException,ValueError) as e:
            if i==0:time.sleep(1);continue
            return None,type(e).__name__
    return None,"retry_exhausted"
def first(x):return x[0] if isinstance(x,list) and x else (x or "")
def striptext(x):return re.sub(r"<[^>]+>","",str(x or "")).strip()
def canon(x):return str(x or "").lower().removeprefix("https://doi.org/").removeprefix("doi:")
def license_class(rights):
    if not rights:return "no_registered_license_not_proof_of_restriction"
    return "registered_rights_review_scope_and_version"
def doi_one(doi):
    ep=[("datacite","https://api.datacite.org/dois/"+quote(doi,safe="")),("crossref","https://api.crossref.org/works/"+quote(doi,safe=""))]
    if not doi.lower().startswith(("10.5061/","10.5281/","10.6084/","10.15468/","10.5519/")):ep.reverse()
    rec={"doi":doi,"retrieved_at_utc":NOW,"status":"unresolved","registry":None,"attempts":[],"historical_version_verified":False,"reconstruction_verified":False,"redistribution_decision":"not_adjudicated"}
    for kind,url in ep:
        a,status=getj(url);rec["attempts"].append({"registry":kind,"status":status})
        if not a:continue
        if kind=="crossref":
            x=a.get("message",{});identity=canon(x.get("DOI"));title=striptext(first(x.get("title")));auth=[{"given":i.get("given"),"family":i.get("family"),"name":i.get("name")} for i in x.get("author",[])]
            date=x.get("published",x.get("issued",{}));version=x.get("version")
            rights=[{k:v for k,v in i.items() if k in ("URL","content-version","start","delay-in-days")} for i in x.get("license",[])];pub=x.get("publisher");venue=first(x.get("container-title"));typ=x.get("type");landing=x.get("URL")
        else:
            x=a.get("data",{}).get("attributes",{});identity=canon(x.get("doi"));title=striptext(first(x.get("titles",[])).get("title")) if x.get("titles") else "";auth=[{"name":i.get("name"),"given":i.get("givenName"),"family":i.get("familyName")} for i in x.get("creators",[])];date=x.get("publicationYear");version=x.get("version");rights=x.get("rightsList",[]);pub=x.get("publisher");venue=None;typ=x.get("types",{}).get("resourceTypeGeneral");landing=x.get("url")
        if identity!=canon(doi):
            rec["attempts"][-1]["status"]="identity_mismatch";continue
        rec.update(status="identity_matched",registry=kind,title=title,authors=auth,publication_date=date,version=version,metadata_rights=rights,rights_status=license_class(rights),publisher=pub,container=venue,resource_type=typ,landing_page=landing)
        break
    return rec
def write(path,obj):
    path.write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n")
def many(items,fn,n=3):
    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        return list(ex.map(fn,items))
def doi_audit(out):
    with (PREF/"trait_source_doi_index.tsv").open() as f: ds=[r["doi"] for r in csv.DictReader(f,delimiter="\t")]
    assert len(ds)==len(set(ds))==173
    rows=many(ds,doi_one,3);write(out/"doi_metadata.json",rows)
    with (out/"doi_metadata.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t");w.writerow(["doi","status","registry","title","authors","date","version","registered_rights","rights_status","retrieved_utc"])
        for x in rows:w.writerow([x["doi"],x["status"],x.get("registry"),x.get("title"),"; ".join(y.get("name") or " ".join(filter(None,[y.get("given"),y.get("family")])) for y in x.get("authors",[])),json.dumps(x.get("publication_date"),ensure_ascii=False),x.get("version"),json.dumps(x.get("metadata_rights",[]),ensure_ascii=False),x.get("rights_status"),NOW])
    s={"requested":len(rows),"identity_matched":sum(x["status"]=="identity_matched" for x in rows),"with_title":sum(bool(x.get("title")) for x in rows),"with_version":sum(bool(x.get("version")) for x in rows),"with_registered_rights":sum(bool(x.get("metadata_rights")) for x in rows),"registries":dict(collections.Counter(x.get("registry") or "unresolved" for x in rows)),"historical_access_dates_inferred":0,"redistribution_clearances":0}
    write(out/"doi_summary.json",s);print("DOI SUMMARY",json.dumps(s),flush=True)
def fetch_file(url,dest,cap=100_000_000,expected=None):
    if not isinstance(url,str) or not url.startswith("https://"):return {"status":"non_https_or_missing_url"}
    try:
        with requests.get(url,headers={"User-Agent":UA},stream=True,timeout=(15,90)) as r:
            if r.status_code!=200:return {"status":f"http_{r.status_code}"}
            size=r.headers.get("Content-Length")
            if size and size.isdigit() and int(size)>cap:return {"status":"size_cap","reported_bytes":int(size)}
            h=hashlib.sha256();n=0
            with dest.open("wb") as f:
                for b in r.iter_content(1024*1024):
                    n+=len(b)
                    if n>cap:return {"status":"size_cap","bytes_sampled":n}
                    h.update(b);f.write(b)
            actual=h.hexdigest()
            return {"status":"downloaded","bytes":n,"sha256":actual,"expected_sha256":expected,"exact_sha_match":actual==expected if expected else None}
    except requests.RequestException as e:return {"status":type(e).__name__}
def gbif_one(row):
    key=row["download_key"];a,status=getj("https://api.gbif.org/v1/occurrence/download/"+quote(key,safe=""))
    a=a or {};ident=canon(a.get("doi"))==canon(row["doi"]) and a.get("key")==key
    return {"key":key,"recorded_doi":row["doi"],"status":status,"identity_match":ident,"reported_status":a.get("status"),"rows":a.get("totalRecords"),"recorded_rows":int(row["n_source_rows"]),"row_count_match":a.get("totalRecords")==int(row["n_source_rows"]),"size":a.get("size"),"download_link":a.get("downloadLink") if ident else None,"sha256_expected":row["archive_sha256"],"license_note":"record/dataset terms, not DOI-level licence","retrieved_at_utc":NOW}
def dryad_one(doi,version,tmp):
    base="https://datadryad.org/api/v2/datasets/"+quote("doi:"+doi,safe="")
    d,st=getj(base);v,vs=getj(base+"/versions")
    d=d or {};v=v or {}
    versions=v.get("_embedded",{}).get("stash:versions",[])
    out={"doi":doi,"target_version":version,"metadata_status":st,"versions_status":vs,"title":d.get("title"),"dataset_version":d.get("versionNumber"),"registered_license":d.get("license"),"identifier":d.get("identifier"),"versions":[{"versionNumber":x.get("versionNumber"),"id":x.get("id"),"published":x.get("publicationDate"),"links":{k:y.get("href") for k,y in x.get("_links",{}).items() if isinstance(y,dict) and (k.endswith("files") or k=="self")}} for x in versions],"exact_version_verified":False,"retrieval":[]}
    select=[x for x in versions if str(x.get("versionNumber"))==str(version)] if version else []
    if len(select)!=1:
        out["version_selection"]="no_exact_version_match_or_not_pinned";return out
    x=select[0]; links=x.get("_links",{})
    selflink=links.get("self",{}).get("href")
    fileslink=next((v.get("href") for k,v in links.items() if k.endswith("files") and isinstance(v,dict)),None)
    if not fileslink and selflink:fileslink=selflink.rstrip("/")+"/files"
    if not fileslink and x.get("id"):fileslink="/api/v2/versions/"+str(x["id"])+"/files"
    out["exact_version_verified"]=True
    if not fileslink:return out
    files,fs=getj(urljoin("https://datadryad.org",fileslink));out["file_listing_status"]=fs
    fs0=(files or {}).get("_embedded",{}).get("stash:files",[])
    for i,fi in enumerate(fs0):
        f={"path":fi.get("path"),"size":fi.get("size"),"digest":fi.get("digest"),"digestType":fi.get("digestType"),"status":"metadata_only"}
        link=next((v.get("href") for k,v in fi.get("_links",{}).items() if k.endswith("download") and isinstance(v,dict)),None)
        if link and isinstance(f["size"],int) and f["size"]<=30_000_000 and i<8:
            fp=tmp/("dryad_"+str(version)+"_"+str(i))
            f.update(fetch_file(urljoin("https://datadryad.org",link),fp,30_000_000))
            if f["status"]=="downloaded" and f.get("digest"):
                dt=str(f.get("digestType") or "").lower().replace("-","")
                if dt in ("sha256","md5","sha1"):
                    with fp.open("rb") as fh: f["registry_digest_match"]=hashlib.file_digest(fh,dt).hexdigest()==f["digest"]
            if fp.exists():fp.unlink()
        out["retrieval"].append(f)
    return out
def zenodo_one(rec,tmp):
    a,st=getj("https://zenodo.org/api/records/"+rec);a=a or {};m=a.get("metadata",{})
    out={"record":rec,"status":st,"doi":a.get("doi"),"title":m.get("title"),"version":m.get("version"),"license":m.get("license"),"access_right":m.get("access_right"),"files":[]}
    if canon(a.get("doi"))!="10.5281/zenodo."+rec:return out
    for i,x in enumerate(a.get("files",[])):
        f={"key":x.get("key"),"size":x.get("size"),"checksum":x.get("checksum"),"status":"metadata_only"}
        if rec=="22704973" and isinstance(f["size"],int) and f["size"]<=60_000_000 and i<10:
            link=x.get("links",{}).get("content") or x.get("links",{}).get("self")
            fp=tmp/("zenodo_"+str(i))
            f.update(fetch_file(link,fp,60_000_000))
            if f["status"]=="downloaded":
                typ,_,expected=str(f["checksum"]).partition(":")
                if typ in ("md5","sha256"):
                    with fp.open("rb") as fh:f["registry_digest_match"]=hashlib.file_digest(fh,typ).hexdigest()==expected
                # Count data rows only when a species_axis_coverage file is actually found.
                try:
                    import gzip,io
                    def count(h):
                        rr=csv.DictReader(h);return {"columns":rr.fieldnames,"rows":sum(1 for _ in rr)}
                    if zipfile.is_zipfile(fp):
                        with zipfile.ZipFile(fp) as z:
                            f["archive_files"]=[n for n in z.namelist() if not n.endswith("/")][:100]
                            for name in z.namelist():
                                if "species_axis" in name.lower() and name.endswith((".csv",".csv.gz")):
                                    with z.open(name) as src:
                                        with io.TextIOWrapper(gzip.GzipFile(fileobj=src) if name.endswith(".gz") else src,encoding="utf-8") as txt:
                                            f.setdefault("axis_table_counts",[]).append({"file":name,**count(txt)})
                    elif str(f["key"]).endswith(".csv.gz") and "species_axis" in str(f["key"]):
                        with gzip.open(fp,"rt",encoding="utf-8") as txt:f["axis_table_counts"]=[{"file":f["key"],**count(txt)}]
                except (OSError,ValueError,zipfile.BadZipFile,UnicodeError) as e:f["count_status"]=type(e).__name__
            if fp.exists():fp.unlink()
        out["files"].append(f)
    return out
def public_audit(out):
    with (PREF/"Table_GBIF_download_citations.csv").open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==103
    meta=many(rows,gbif_one,3)
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        # Predetermined smallest five positive original archives; no new GBIF requests or credentials.
        targets={r["download_key"] for r in sorted([r for r in rows if int(r["n_source_rows"])>0],key=lambda r:(int(r["n_source_rows"]),r["download_key"]))[:5]}
        for r in meta:
            if r["key"] not in targets:continue
            fp=tmp/"gbif.zip";r["retrieval"]=fetch_file(r["download_link"],fp,20_000_000,r["sha256_expected"])
            if fp.exists():fp.unlink()
        write(out/"gbif_metadata.json",meta)
        gs=fetch_file("https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip",tmp/"gshhg.zip",250_000_000,"8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41")
        write(out/"gshhg_receipt.json",gs)
        if (tmp/"gshhg.zip").exists():(tmp/"gshhg.zip").unlink()
        dry=many([("10.5061/dryad.cc2fqz6hr",4),("10.5061/dryad.ghx3ffbrh",7),("10.5061/dryad.dt437",None)],lambda e:dryad_one(*e,tmp),2)
        write(out/"dryad_versions.json",dry)
        zen=[zenodo_one(i,tmp) for i in ["22704973","23222636"]];write(out/"zenodo_records.json",zen)
    summary={"gbif_requested":len(meta),"gbif_identity_matched":sum(x["identity_match"] for x in meta),"gbif_reported_row_counts_matched":sum(x["row_count_match"] for x in meta),"gbif_five_preselected_hash_matches":sum(x.get("retrieval",{}).get("exact_sha_match") is True for x in meta),"gbif_full_reconstruction":False,"gshhg_exact_archive_match":gs.get("exact_sha_match"),"dryad_exact_explicit_versions":sum(x["exact_version_verified"] for x in dry),"dryad_file_checksums_matched":sum(y.get("registry_digest_match") is True for x in dry for y in x["retrieval"]),"zenodo_records_identity_matched":sum(canon(x.get("doi"))=="10.5281/zenodo."+x["record"] for x in zen),"zenodo_subset_table_counts":[y for x in zen for f in x["files"] for y in f.get("axis_table_counts",[])],"canonical_trait_ledger_rebuilt":False,"H1_H4_refitted":False}
    write(out/"public_summary.json",summary);print("PUBLIC SUMMARY",json.dumps(summary),flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("phase",choices=["doi","public"]);p.add_argument("--out",required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);(doi_audit if a.phase=="doi" else public_audit)(a.out)
if __name__=="__main__":main()
