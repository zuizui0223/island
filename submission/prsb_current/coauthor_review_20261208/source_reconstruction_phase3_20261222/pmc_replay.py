"""Public PMC S3 official source, exact frozen payload hash, independently normalized rows."""
import hashlib, json, csv, gzip, io, pathlib, sys, tempfile, zipfile, re
from urllib.parse import quote
import xml.etree.ElementTree as ET
import requests, pyreadr
base="https://pmc-oa-opendata.s3.amazonaws.com/"
out=pathlib.Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
s={"pmcid":"PMC10599613","article_doi":"10.1126/sciadv.adg2555","expected_sha256":"c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b","expected_rows":279877,"hash_match":False,"rows_match":False,"full_ledger_rebuilt":False,"attempts":[]}
def get(url,**kw):
    r=requests.get(url,timeout=(15,120),**kw); r.raise_for_status();return r
def keys(prefix):
    r=get(base,params={"list-type":"2","prefix":prefix}); root=ET.fromstring(r.content)
    return [e.text for e in root.findall(".//{*}Contents/{*}Key")]
def namehash(t):return hashlib.sha256(" ".join(str(t).strip().split()).lower().encode()).hexdigest()
def extract(data,key):
    if key.lower().endswith(".rdata"):return data
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        files=[n for n in z.namelist() if n.lower().endswith("adg2555_data_s2.rdata")]
        if len(files)==1:return z.read(files[0])
        nested=[n for n in z.namelist() if n.lower().endswith("sciadv.adg2555_data_s1_and_s2.zip")]
        if len(nested)==1:return extract(z.read(nested[0]),nested[0])
        raise ValueError("expected Data S2 not present")
try:
    ks=keys(s["pmcid"]); s["object_keys"]=ks
    targets=[k for k in ks if k.lower().endswith(("adg2555_data_s2.rdata","sciadv.adg2555_data_s1_and_s2.zip"))]
    for k in targets:
        attempt={"key":k};s["attempts"].append(attempt)
        try:
            data=get(base+quote(k,safe="/")).content
            raw=extract(data,k)
            attempt["sha256"]=hashlib.sha256(raw).hexdigest()
            if attempt["sha256"]!=s["expected_sha256"]:continue
            s.update(hash_match=True,sha256=attempt["sha256"],source_key=k)
            with tempfile.TemporaryDirectory() as td:
                p=pathlib.Path(td)/"input.rdata";p.write_bytes(raw)
                objs=pyreadr.read_r(str(p))
                s["objects"]=[{"name":str(k),"rows":len(v),"columns":list(map(str,v.columns))} for k,v in objs.items()]
                for frame in objs.values():
                    if not {"Species_E2","Symmtry"}.issubset(frame.columns):continue
                    s.update(rows=len(frame),rows_match=len(frame)==s["expected_rows"])
                    s["symmetry_counts"]={str(k):int(v) for k,v in frame["Symmtry"].value_counts(dropna=False).items()}
                    mapping={"RadSymmetry":"actinomorphic","BiSymmetry":"zygomorphic"}
                    pairs={(namehash(a),mapping[b]) for a,b in zip(frame["Species_E2"],frame["Symmtry"]) if isinstance(a,str) and re.fullmatch(r"[A-Z][A-Za-z.-]+ [a-z][A-Za-z.-]+",a.strip()) and b in mapping}
                    with gzip.open(out/"wang_public_namehash_symmetry.tsv.gz","wt") as f:
                        w=csv.writer(f,delimiter="\t");w.writerow(["name_sha256","state"]);w.writerows(sorted(pairs))
                    s["independent_name_state_pairs"]=len(pairs)
            break
        except Exception as exc:attempt["error"]=str(exc)[:300]
except Exception as exc:s["error"]=str(exc)[:300]
(out/"pmc_replay.json").write_text(json.dumps(s,indent=2)+"\n"); print("PMC REPLAY",json.dumps(s),flush=True)
