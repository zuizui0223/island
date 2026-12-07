"""Measured bee mouthpart source intake; coverage only, no outcome fitting.
Public source bytes are versioned and retained only as aggregate receipts here.
Do not treat provisional species names or predicted lengths as measurements.
"""
import argparse,hashlib,json,io
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b
import marshall_bee_functional_intake as i
from marshall_bee_flora_overlap import label
REPO="kilian-fru/tropTongue-analysis"
REV="c256af02996c477ce37cdc7db021775115cd4851"
LOCKED={"03_final_data/mean_traits.csv":"4eca5bf24ee93ab832375025c1d53c9751a754fe",
        "00_R/01_data_processing.R":"eb573d4525c70063422d10182cc0d8321f91f8ce"}
SUPPLEMENTS={"cariveau2016":"10.1371/journal.pone.0151482.s003","melin2019":"10.1371/journal.pone.0217839.s005"}
def download(url,max_bytes=20_000_000):
    with requests.get(url,stream=True,timeout=(20,60)) as r:
        r.raise_for_status()
        chunks=[];n=0
        for c in r.iter_content(65536):
            n+=len(c)
            if n>max_bytes:raise ValueError("source byte cap exceeded")
            chunks.append(c)
        return b"".join(chunks),r.url
def git_blob(raw):
    return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
def parse_means(raw):
    t=pd.read_csv(io.BytesIO(raw),sep=";",decimal=",")
    fields={"family","tribe","genus","species","num","mean_IT","sd_IT","mean_PB","sd_PB"}
    assert fields<=set(t.columns)
    t["taxon"]=label(t.species)
    n=pd.to_numeric(t.num,errors="coerce")
    it=pd.to_numeric(t.mean_IT,errors="coerce")
    pb=pd.to_numeric(t.mean_PB,errors="coerce")
    ok=t.taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)
    ok&=~t.taxon.str.split().str[-1].isin(["sp","spp","cf","aff","indet"])
    ok&=t.taxon.str.split().str[0].eq(label(t.genus)).fillna(False)
    ok&=~t.taxon.duplicated(keep=False)
    ok&=n.gt(0)&np.isfinite(n)&np.isclose(n,n.round())&it.gt(0)&np.isfinite(it)&pb.gt(0)&np.isfinite(pb)
    assert n.notna().all()
    t["eligible"]=ok
    out={"rows":len(t),"sum_specimens":int(n.sum()),"exact_valid_names":int(ok.sum()),
         "excluded_rows":int((~ok).sum()),"tribes":{}}
    sets={"tropical_measured_n1":set(t.loc[ok,"taxon"]),"tropical_measured_n5":set(t.loc[ok&n.ge(5),"taxon"])}
    for k,g in t.groupby("tribe"):
        out["tribes"][str(k)]={"rows":len(g),"specimens":int(g.num.sum()),"exact_valid_names":int(g.eligible.sum())}
        sets["tropical_"+str(k).lower()]=set(g.loc[g.eligible,"taxon"])
    return out,sets
def profile_supplement(key,doi,root):
    # Do not guess column mappings for newly acquired workbooks.
    # Bounded download of publisher's cited supplement; report schema and SHA.
    try:
        raw,url=download("https://journals.plos.org/plosone/article/file?id="+doi+"&type=supplementary")
        path=root/(key+".xlsx")
        path.write_bytes(raw)
        if not raw.startswith(b"PK"):raise ValueError("not an XLSX ZIP")
        z=pd.read_excel(path,sheet_name=None,header=None,dtype=object)
        return {"status":"acquired_schema_only","doi":doi,"url":url,"sha256":hashlib.sha256(raw).hexdigest(),
                "bytes":len(raw),"sheets":{k:{"shape":list(v.shape),"first_rows":[[i.txt(x)[:200] for x in row] for row in v.iloc[:8].to_numpy().tolist()]} for k,v in z.items()}}
    except Exception as e:
        return {"status":"unavailable_or_unparsed","doi":doi,"error":str(e)[:600]}
def self_test():
    raw=b'family;tribe;genus;species;num;mean_IT;sd_IT;mean_PB;sd_PB\nApidae;Euglossini;Euglossa;Euglossa testus;5;2,5;0,1;8,5;0,2\nApidae;Euglossini;Euglossa;Euglossa sp1;2;2;0;7;0\n'
    au,sets=parse_means(raw)
    assert au["sum_specimens"]==7 and sets["tropical_measured_n5"]=={"euglossa testus"}
    assert git_blob(b"")== "e69de29bb2d1d6434b8b29ae775ad8c2e48c5391"
    print("MARSHALL_MEASURED_BEE_INTAKE_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==a.PARENT_SHA
    parent=json.loads(arg.parent.read_text())
    arg.work.mkdir(parents=True,exist_ok=True);root=arg.work/"direct_sources";root.mkdir(exist_ok=True)
    files={};contents={}
    for path,sha in LOCKED.items():
        raw,url=download("https://raw.githubusercontent.com/"+REPO+"/"+REV+"/"+path)
        if git_blob(raw)!=sha:raise ValueError("public Git blob mismatch "+path)
        files[path]={"git_blob":sha,"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"url":url}
        contents[path]=raw
    au,sets=parse_means(contents["03_final_data/mean_traits.csv"])
    # The deposited version differs from paper totals. Preserve discrepancy.
    assert au["rows"]==106 and au["sum_specimens"]==897
    sources={k:profile_supplement(k,doi,root) for k,doi in SUPPLEMENTS.items()}
    print("MARSHALL_MEASURED_BEE_SOURCE "+json.dumps({"tropical":au,"files":files,"supplements":sources},allow_nan=False),flush=True)
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    rows=[]
    for uncertain in (False,True):
        pp,cc=i.named_pairs(c,uncertain)
        for scope,d in frames.items():
            for r in i.support(d,pp,sets,cc):
                rows.append(r|{"scope":scope,"uncertain_included":uncertain})
    report={"paper_doi":"10.1093/biolinnean/blaf093","public_repo":REPO,"revision":REV,"files":files,
       "paper_reported":{"species":105,"specimens":892},"deposited_means":au,"supplements":sources,
       "parent_replayed":22,"parent_sha256":a.PARENT_SHA,"protected_source_hashes":b.LOCK,"panels":rows,
       "warning":"Coverage only. Published tropical means differ by one row and five specimens from article totals; do not silently reconcile or promote measurements pending review. Provisional names excluded, no synonyms, inferred lengths, or cross-study numeric pooling. Cariveau/Melin supplements schema-only until explicit mappings reviewed. Exact total and 50 island/10 block gates retained; non-reconciled support diagnostic only. No raw protected rows exported, no Article A/B change."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for r in rows:
        if r["field"]=="tropical_measured_n1" and r["scope"]=="all_recorded":
            print("MARSHALL_MEASURED_BEE_SUPPORT "+json.dumps(r,allow_nan=False),flush=True)
    print("MARSHALL_MEASURED_BEE_COMPLETE "+str(len(rows)),flush=True)
if __name__=="__main__":main()
