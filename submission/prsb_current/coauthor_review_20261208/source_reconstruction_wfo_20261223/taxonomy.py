"""Pinned WFO taxonomy; no trait information or comparison keys used in extraction."""
import csv, hashlib, io, json, pathlib, re, zipfile, collections, sys
import requests
from segment import namehash
DOI="10.5281/zenodo.15704590"
FILE="_DwC_backbone_R.zip"
MD5="ebc2471046bd9c2b7cb252eef87e5982"
BINOMIAL=re.compile(r"^[A-Z][a-zA-Z-]+ [a-z][a-z-]+$")
def load(work):
    work=pathlib.Path(work); work.mkdir(parents=True,exist_ok=True)
    meta=requests.get("https://zenodo.org/api/records/15704590",timeout=(20,90));meta.raise_for_status();meta=meta.json()
    assert meta["doi"]==DOI
    entry=next(x for x in meta["files"] if x["key"]==FILE)
    assert entry["checksum"]=="md5:"+MD5
    archive=work/FILE
    h=hashlib.md5();sha=hashlib.sha256()
    with requests.get(entry["links"].get("content") or entry["links"]["self"],stream=True,timeout=(20,120)) as r:
        r.raise_for_status()
        with archive.open("wb") as f:
            for b in r.iter_content(1024*1024):f.write(b);h.update(b);sha.update(b)
    assert h.hexdigest()==MD5 and archive.stat().st_size==entry["size"]
    with zipfile.ZipFile(archive) as z:
        names=[n for n in z.namelist() if pathlib.PurePosixPath(n).name.lower() in ("classification.txt","classification.csv","taxon.txt","taxa.txt")]
        assert len(names)==1,z.namelist()
        with z.open(names[0]) as raw:
            stream=io.TextIOWrapper(raw,encoding="utf-8-sig",newline="")
            first=stream.readline()
            import itertools
            delim="\t" if first.count("\t")>first.count(",") else ","
            rdr=csv.DictReader(itertools.chain([first],stream),delimiter=delim)
            fields=rdr.fieldnames
            print("WFO schema",fields,flush=True)
            assert {"taxonID","acceptedNameUsageID","taxonRank","taxonomicStatus"}<=set(fields)
            accepted={};syn=[];counts=collections.Counter()
            for r in rdr:
                if r["taxonRank"].strip().lower()!="species":continue
                n=(r.get("scientificName") or "").strip()
                if r.get("genus") and r.get("specificEpithet"):n=r["genus"].strip()+" "+r["specificEpithet"].strip()
                else:n=" ".join(n.split()[:2])
                if not BINOMIAL.fullmatch(n):continue
                key=namehash(n);tid=r["taxonID"].strip(); status=r["taxonomicStatus"].strip().lower()
                counts[status]+=1
                if status=="accepted":accepted[tid]=key
                elif status=="synonym":syn.append((key,r["acceptedNameUsageID"].strip()))
    candidates=collections.defaultdict(set)
    for k in accepted.values():candidates[k].add(k)
    unresolved=0
    for k,tid in syn:
        if tid in accepted:candidates[k].add(accepted[tid])
        else:unresolved+=1
    mapping={k:next(iter(v)) for k,v in candidates.items() if len(v)==1}
    ambiguous=set(candidates)-set(mapping)
    receipt={"doi":DOI,"filename":FILE,"md5":MD5,"sha256":sha.hexdigest(),"bytes":archive.stat().st_size,"schema":fields,"member":names[0],"species_rows_by_status":dict(counts),"unambiguous_names":len(mapping),"ambiguous_names_excluded":len(ambiguous),"unresolved_synonym_targets":unresolved,"license_basis":"https://www.worldfloraonline.org/downloadData (CC0 taxonomy only)","zenodo_license":meta.get("metadata",{}).get("license")}
    (work/"wfo_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("WFO",json.dumps(receipt),flush=True)
    assert len(mapping)>300000
    return mapping,ambiguous,receipt
