"""Retrieve publisher supplement without authentication; test archived hash and table schema."""
import hashlib, io, json, pathlib, sys, zipfile
import requests, pyreadr
from collections import Counter
out=pathlib.Path(sys.argv[1]); out.mkdir(parents=True,exist_ok=True)
receipt={"source":"Wang et al. 2023, Data S2","article_doi":"10.1126/sciadv.adg2555","expected_sha256":"c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b","expected_rows":279877,"hash_match":False,"rows_match":False,"full_ledger_rebuilt":False}
url="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10599613/supplementaryFiles"
try:
    r=requests.get(url,timeout=(20,180)); receipt["http_status"]=r.status_code; r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        nested=[n for n in z.namelist() if n.lower().endswith("sciadv.adg2555_data_s1_and_s2.zip")]
        assert len(nested)==1, "exact nested ZIP absent"
        with zipfile.ZipFile(io.BytesIO(z.read(nested[0]))) as inner:
            target=[n for n in inner.namelist() if n.lower().endswith("adg2555_data_s2.rdata")]
            assert len(target)==1, "exact RData absent"
            raw=inner.read(target[0])
    receipt["sha256"]=hashlib.sha256(raw).hexdigest()
    receipt["hash_match"]=receipt["sha256"]==receipt["expected_sha256"]
    if receipt["hash_match"]:
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p=pathlib.Path(tmp)/"data.rdata"; p.write_bytes(raw)
            objs=pyreadr.read_r(str(p))
            receipt["objects"]=[{"name":str(k),"rows":len(v),"columns":list(map(str,v.columns))} for k,v in objs.items()]
            for frame in objs.values():
                if "Symmtry" in frame.columns:
                    receipt["rows"]=len(frame)
                    receipt["rows_match"]=len(frame)==receipt["expected_rows"]
                    receipt["symmetry_counts"]={str(k):int(v) for k,v in frame["Symmtry"].value_counts(dropna=False).items()}
except Exception as exc:
    receipt["error"]=str(exc)[:500]
(out/"publisher_replay.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("PUBLISHER REPLAY",json.dumps(receipt))
