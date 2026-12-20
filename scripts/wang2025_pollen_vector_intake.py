"""Outcome-blind intake for external pollen-vector labels only.

No reproductive trait values, original flora, or island outcomes accessed.
Do not treat species-level compiled labels as measured vectors by default.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote, urljoin

from last_pollination_function_source_preflight import read_bytes

BASE = "https://datadryad.org"
DOI = "10.5061/dryad.73n5tb35w"
FILENAME = "Combine_data_uploaded_Final_20250411.Rdata"
ALLOWED = {
    "https://spdx.org/licenses/cc0-1.0.html",
    "https://creativecommons.org/publicdomain/zero/1.0",
    "http://creativecommons.org/publicdomain/zero/1.0",
    "https://creativecommons.org/licenses/by/4.0",
    "http://creativecommons.org/licenses/by/4.0",
    "cc0-1.0", "cc by 4.0", "cc-by-4.0",
}


def api_json(url):
    return json.loads(read_bytes(url, 8_000_000))


def link(obj, *labels):
    for label in labels:
        href = obj.get("_links", {}).get(label, {}).get("href")
        if href:
            url = urljoin(BASE, href)
            if not url.startswith(BASE + "/api/v2/"):
                raise ValueError("non-Dryad metadata URL")
            return url
    raise ValueError("missing API link " + repr(labels))


def name(s):
    return " ".join(str(s).casefold().replace("_", " ").split())


def col(s):
    return re.sub(r"[^a-z0-9]", "", str(s).casefold())


def key(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def valid(s):
    return s not in {"", "na", "nan", "none", "<na>", "null", "unknown"}


def process(out, dest):
    u = BASE + "/api/v2/datasets/" + quote("doi:" + DOI, safe="")
    d = api_json(u)
    out["dataset"] = {k:d.get(k) for k in ("identifier","title","versionNumber","lastModificationDate",
                                           "publicationDate","license","visibility","versionStatus")}
    if d.get("identifier","").casefold() != "doi:" + DOI:
        raise ValueError("wrong DOI")
    lic = str(d.get("license","")).casefold().rstrip("/")
    if lic not in ALLOWED or d.get("visibility") not in ("public", None):
        raise ValueError("no explicit supported public data license")
    vu = link(d,"stash:version")
    v = api_json(vu)
    out["version"] = {k:v.get(k) for k in ("versionNumber","versionStatus","publicationDate","lastModificationDate")}
    out["version_url"] = vu
    fu = vu.rstrip("/") + "/files"
    listing = api_json(fu)
    items = listing.get("_embedded",{}).get("stash:files",[])
    if listing.get("total",len(items)) != len(items):
        raise ValueError("file listing incomplete")
    out["file_inventory"] = [{k:f.get(k) for k in ("path","size","digest","digestType")} for f in items]
    candidates = [f for f in items if str(f.get("path","")).split("/")[-1]==FILENAME]
    if len(candidates)!=1:
        raise ValueError("exact dated RData file not identified")
    f = candidates[0]
    alg = str(f.get("digestType","")).casefold().replace("-","")
    if alg not in {"md5","sha1","sha256","sha512"} or not f.get("digest"):
        raise ValueError("published file checksum unavailable")
    size = int(f["size"])
    if not 0<size<=30_000_000:
        raise ValueError("unexpected size")
    file_url = link(f,"stash:download","download")
    if vu != BASE + "/api/v2/versions/362264" or d.get("versionNumber") != 7:
        raise ValueError("source version changed")
    if size != 2719385 or alg != "sha256" or str(f["digest"]).casefold() != "dfb34e3ce42bb07bdae6e2dea71de3653155670bc3032bc11e5f2d58303759e6":
        raise ValueError("file identity changed after metadata lock")
    # A separate publisher-deposited supplement is explicitly listed by the
    # paper. Do not retry the API that requested authorization, or circumvent
    # its access controls. Read the public supplement only if byte-identical.
    supplement = ("https://nph.onlinelibrary.wiley.com/doi/suppl/10.1111/nph.70196/"
                  "supinfo/nph70196-sup-0002-DatasetS2.Rdata")
    out["transport"] = {"prior_dryad_api_http_status":401,
                        "attempt":"publisher_public_supplement","url":supplement}
    data = read_bytes(supplement,30_000_000)
    out["transport"]["response_size"]=len(data)
    out["transport"]["response_sha256"]=hashlib.sha256(data).hexdigest()
    if len(data)!=size or hashlib.new(alg,data).hexdigest().casefold()!=str(f["digest"]).casefold():
        raise ValueError("publisher supplement not byte-identical to locked Dryad file")
    out["verified_file"] = {"name":FILENAME,"size":size,"digest_type":alg,"digest":f["digest"],
                            "sha256":hashlib.sha256(data).hexdigest()}
    import rdata
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/FILENAME
        path.write_bytes(data)
        obj = rdata.read_rda(path)
    out["r_objects"] = {str(k): {"type":type(x).__name__,"shape":list(x.shape) if hasattr(x,"shape") else None,
                                 "columns":[str(c) for c in x.columns] if hasattr(x,"columns") else None}
                        for k,x in obj.items()}
    expected={"genusspecies","polmodbinary","datasourceofpolmod"}
    choices=[]
    for k,x in obj.items():
        if not hasattr(x,"columns"):
            continue
        m=defaultdict(list)
        for c in x.columns:
            m[col(c)].append(c)
        if expected.issubset(m) and all(len(m[z])==1 for z in expected):
            choices.append((k,x,m))
    if len(choices)!=1:
        raise ValueError("declared species/pollination/provenance table not uniquely found")
    table_name,x,m=choices[0]
    out["table"]={"name":str(table_name),"rows":len(x),"columns":{z:str(m[z][0]) for z in sorted(expected)}}
    names=defaultdict(set)
    level=Counter()
    source=Counter()
    missing=0
    for sn,pm,ps in x[[m["genusspecies"][0],m["polmodbinary"][0],m["datasourceofpolmod"][0]]].itertuples(index=False,name=None):
        s,v,p=name(sn),name(pm),name(ps)
        if not valid(s) or not valid(v):
            missing+=1
            continue
        level[v]+=1
        source[p]+=1
        names[s].add((v,p))
    out["raw_mode_levels"]=dict(level)
    out["source_labels_top50"]=[{"label":p,"rows":n} for p,n in source.most_common(50)]
    out["distinct_provenance_labels"]=len(source)
    out["missing_mode_or_name_rows"]=missing
    clean={s:vv for s,vv in names.items() if len({a for a,_ in vv})==1}
    out["unique_species_strings"]=len(names)
    out["conflicting_mode_names"]=len(names)-len(clean)
    out["unambiguous_mode_names"]=len(clean)
    out["unambiguous_name_mode_counts"]=dict(Counter(next(iter(vv))[0] for vv in clean.values()))
    # Only hashes of publicly licensed species strings, raw mode labels and
    # source labels; exclude all unrelated columns, including floral outcomes.
    # Raw label interpretation and origin independence are a separate gate.
    with gzip.open(dest/"public_mode_keys.csv.gz","wt",encoding="utf-8",newline="") as fh:
        w=csv.writer(fh)
        w.writerow(["species_sha256","raw_mode","raw_provenance"])
        for s,vv in sorted(clean.items()):
            for mode,provenance in sorted(vv):
                w.writerow([key(s),mode,provenance])
    out["key_file_sha256"]=hashlib.sha256((dest/"public_mode_keys.csv.gz").read_bytes()).hexdigest()
    out["status"]="source_intake_verified_raw_labels_only"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    out={"doi":DOI,"article_doi":"10.1111/nph.70196","reproductive_outcomes_accessed":False,
         "protected_inputs_accessed":False,"mode_independence_verified":False,"fit_performed":False}
    try:
        process(out,a.out)
    except Exception as exc:
        out.update(status="source_intake_gate_failed",error_type=type(exc).__name__,reason=str(exc))
        (a.out/"public_mode_keys.csv.gz").unlink(missing_ok=True)
    (a.out/"receipt.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps(out,sort_keys=True))


if __name__=="__main__":
    main()
