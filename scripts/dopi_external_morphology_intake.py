"""Acquire public flower morphology sources and screen unpromoted NHM candidates.
Outcome-blind support audit; do not alter the frozen direct ledger.
"""
import argparse,hashlib,io,itertools,json,re,zipfile
from pathlib import Path
import pandas as pd
import requests
from dopi_congeneric_coverage import axis_values,compatible,audit,AXES
from dopi_floral_visitor_breadth import screen,traits,name,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
NHM=Path("data/v2/staging/traits/direct_llm_pilot/20260808_nhm_adept_bhl/nhm_adept_bhl_evidence.csv.gz")
def acquire(url,limit=30_000_000):
    with requests.get(url,timeout=(15,45),stream=True,headers={"User-Agent":"island-research-source-audit/1.0"}) as r:
        r.raise_for_status()
        data=bytearray()
        for b in r.iter_content(1024*1024):
            data.extend(b)
            if len(data)>limit:raise ValueError("size limit")
        return bytes(data)
def sha(b):return hashlib.sha256(b).hexdigest()
def csv_preview(b):
    for sep in (",",";","\t"):
        for enc in ("utf-8-sig","latin-1"):
            try:
                d=pd.read_csv(io.BytesIO(b),sep=sep,dtype=str,keep_default_na=False,encoding=enc)
                if len(d.columns)>2:
                    return {"rows":len(d),"columns":list(d.columns),"examples":d.head(3).to_dict("records"),"sha256":sha(b)}
            except Exception:pass
    return {"status":"unparsed","sha256":sha(b)}
def inspect_zip(b):
    out=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        for f in z.infolist():
            if f.is_dir():continue
            x={"name":f.filename,"bytes":f.file_size}
            if f.filename.lower().endswith((".csv",".tsv")) and f.file_size<15_000_000:
                x["schema"]=csv_preview(z.read(f))
            out.append(x)
    return out
def external():
    out={}
    # Exact paper-declared DOI; record API may be unavailable. Do not use credentials.
    try:
        meta=json.loads(acquire("https://zenodo.org/api/records/17157828",3_000_000))
        files=[{"key":x["key"],"size":x["size"],"checksum":x.get("checksum"),"links":x["links"]} for x in meta.get("files",[])]
        r={"status":"metadata_acquired","id":meta.get("id"),"doi":meta.get("doi"),"title":meta.get("metadata",{}).get("title"),"license":meta.get("metadata",{}).get("license"),"files":files,"schemas":[]}
        for f in files:
            if f["size"]>15_000_000 or not re.search(r"flower|morpholog|trait|appendix.?s?1",f["key"],re.I):continue
            if not f["key"].lower().endswith((".csv",".tsv",".zip")):continue
            try:
                b=acquire(f["links"]["self"],15_000_000)
                assert len(b)==f["size"]
                if str(f["checksum"]).startswith("md5:"):assert hashlib.md5(b).hexdigest()==f["checksum"][4:]
                r["schemas"].append({"file":f["key"],"sha256":sha(b),"schema":inspect_zip(b) if f["key"].lower().endswith(".zip") else csv_preview(b)})
            except Exception as e:r["schemas"].append({"file":f["key"],"error":str(e)[:300]})
        out["keasar_zenodo"]=r
    except Exception as e:out["keasar_zenodo"]={"status":"unavailable","error":str(e)[:300]}
    # Official Europe PMC supplementary archive, independent retrieval path.
    try:
        b=acquire("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12640470/supplementaryFiles",20_000_000)
        x={"status":"acquired","sha256":sha(b),"files":[]}
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            for f in z.infolist():
                if f.filename.lower().endswith(".csv") and ("s001" in f.filename.lower() or "flower" in f.filename.lower()):
                    x["files"].append({"name":f.filename,"schema":csv_preview(z.read(f))})
        out["keasar_epmc"]=x
    except Exception as e:out["keasar_epmc"]={"status":"unavailable","error":str(e)[:300]}
    try:
        b=acquire("https://zenodo.org/records/6963646/files/Data.zip?download=1",5_000_000)
        assert hashlib.md5(b).hexdigest()=="7104cd572505ab1d12a5b33a16d6f0b2"
        out["flores"]={"status":"acquired","sha256":sha(b),"files":inspect_zip(b)}
    except Exception as e:out["flores"]={"status":"unavailable","error":str(e)[:300]}
    return out
def nhm_states():
    # Narrow explicit numeric field parser, no ranges encoded as free text,
    # no inferred floral forms. Conflicting source rows are excluded.
    x=pd.read_csv(NHM,dtype=str,keep_default_na=False)
    x=x[x.trait_name.isin(AXES)&x.evidence_scope.eq("species_direct")&x.source_provider.eq("nhm_adept_bhl_2026")].copy()
    x["plant"]=x.accepted_species.map(name);x=x[x.plant.notna()]
    vals={};counts={"source_rows":len(x),"numeric_rows":0,"explicit_symmetry_rows":0,"invalid_or_intermediate":0}
    for r in x.itertuples():
        if not re.fullmatch(r"https://www\.biodiversitylibrary\.org/page/\d+",r.source_url):continue
        if r.trait_name=="tube_depth_class":
            parts=r.source_excerpt.split("; ")
            num=[]
            for p in parts:
                m=re.fullmatch(r"corolla tube (?:min|max)_ length \[cm\]:\s*(\d+(?:\.\d+)?)",p)
                if not m:break
                num.append(float(m[1])*10)
            else:
                if num and all(0<=v<=500 for v in num):
                    if max(num)<=5:s=1
                    elif min(num)>20:s=0
                    else:counts["invalid_or_intermediate"]+=1;continue
                    if AXES[r.trait_name].get(r.normalized_value)==s:
                        vals.setdefault((r.plant,r.trait_name),set()).add(s);counts["numeric_rows"]+=1
                    continue
            counts["invalid_or_intermediate"]+=1
        elif r.trait_name=="floral_symmetry":
            m=re.fullmatch(r"flower symmetry:\s*(actinomorphic|zygomorphic)",r.source_excerpt.strip(),re.I)
            if m and m[1].lower()==r.normalized_value:
                vals.setdefault((r.plant,r.trait_name),set()).add(AXES[r.trait_name][r.normalized_value]);counts["explicit_symmetry_rows"]+=1
    counts["conflicting_species_axes"]=sum(len(s)>1 for s in vals.values())
    return {k:next(iter(v)) for k,v in vals.items() if len(v)==1},counts
def known_frame(k):
    rows=[{"plant":p,"genus":p.split()[0],"A":v,"O":k[p,"tube_depth_class"]} for (p,a),v in k.items() if a=="floral_symmetry" and (p,"tube_depth_class") in k]
    return pd.DataFrame(rows,columns=["plant","genus","A","O"])
def test():
    assert known_frame({("a b","floral_symmetry"):1,("a b","tube_depth_class"):0}).O.iloc[0]==0
    print("MORPHOLOGY_INTAKE_SELFTEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.ledger)==LOCK["ledger"]
    r={"status":"external_intake_and_nhm_candidate_screen","external":external(),"warning":"Source schema only, external source values not promoted. NHM staging candidates are unreviewed extracted fields; conservative range thresholds, exact name, no conflicting candidate states. Frozen ledger unchanged; additions hypothetical until source audit. No visitor outcome fitted."}
    print("EXTERNAL_MORPHOLOGY_INTAKE",json.dumps(r["external"],allow_nan=False),flush=True)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);assert flow["eligible_named_rows"]==147313
    ledger=pd.read_csv(a.ledger,dtype=str);known,_=axis_values(ledger,False)
    nhm,nc=nhm_states();plants=set(d.plant)
    nhm={k:v for k,v in nhm.items() if k[0] in plants}
    conflict={k for k,v in nhm.items() if k in known and known[k]!=v}
    additions={k:v for k,v in nhm.items() if k not in known}
    mixed=known|additions
    r.update(source_sha256=SOURCE_SHA,ledger_sha256=LOCK["ledger"],nhm_source_sha256=digest(NHM),nhm_screen=nc,
        nhm_overlap={"candidate_axes":len(nhm),"conflict_existing_axes":len(conflict),"new_symmetry":sum(k[1]=="floral_symmetry" for k in additions),"new_depth":sum(k[1]=="tube_depth_class" for k in additions)},panels={})
    for design in ("site_year","study_year_pooled"):
        for label,k in [("baseline",known),("candidate_only_extension",mixed)]:
            q=audit(d,k,known_frame(k),design,[1,2,3]);r["panels"][design+"__"+label]=q
    dump(a.out/"receipt.json",r)
    print("NHM_CANDIDATE_SUPPORT",json.dumps({"screen":nc,"overlap":r["nhm_overlap"],"panels":r["panels"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
