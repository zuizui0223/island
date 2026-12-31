"""Prioritize original source lineage for SC/AF/depth, retrieve public supplements.
No private ledger; no copying reference trait values into source candidates.
"""
import csv,gzip,io,json,hashlib,requests,collections,pathlib,sys,zipfile,re
from urllib.parse import quote
import xml.etree.ElementTree as ET
import openpyxl
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
TARGET=("self_incompatibility","autonomous_selfing_capacity","tube_depth_class")
def get(url,**kw):
    return requests.get(url,timeout=(15,90),**kw)
def write(n,v):(out/n).write_text(json.dumps(v,indent=2,ensure_ascii=True)+"\n")
ref=get("https://zenodo.org/api/records/22704973");ref.raise_for_status();ref=ref.json()
assert ref["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in ref["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
r=get(entry["links"].get("content") or entry["links"]["self"]);r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
rows=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(r.content)))))
assert len(rows)==46274
def parse(s):
    result={}
    for item in s.split("|"):
        t,sep,v=item.partition("=")
        if sep:
            try:result[t.strip()]=json.loads(v)
            except ValueError:pass
    return result
inv={}
for t in TARGET:
    sel=[a for a in rows if t in parse(a["trait_composition"])]
    g=collections.Counter();doi=collections.Counter();states=collections.Counter();tokens=collections.Counter()
    for a in sel:
        g[a["source_groups"]]+=1
        states[json.dumps(parse(a["trait_composition"])[t],sort_keys=True)]+=1
        for d in set(re.findall(r"10\.\d{4,9}/[a-z0-9._;()/:-]+",a["source_lineages"].lower())):doi[d.rstrip(".,;")]+=1
        for x in re.split(r"[|;]",a["source_lineages"]):
            if x.strip():tokens[re.split(r"[:/]",x.strip(),maxsplit=1)[0]]+=1
    inv[t]={"public_reference_rows":len(sel),"source_group_combinations":dict(g.most_common()),"lineage_doi_counts":dict(doi.most_common()),"lineage_prefix_counts":dict(tokens.most_common()),"state_sets":dict(states)}
write("priority_inventory.json",inv)
print("PRIORITY INVENTORY",json.dumps(inv),flush=True)
# Source-specific official endpoints. For non-CC sources record metadata/access only.
base="https://pmc-oa-opendata.s3.amazonaws.com/"
sources=[("razanajatovo2016","10.1038/ncomms13313","PMC5095580"),("grossenbacher2017","10.1111/nph.14534",None),("hassa2023","10.1186/s12870-023-04437-y",None)]
receipts=[]
def schema(raw,name):
    if name.lower().endswith(".xlsx"):
        w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
        return [{"sheet":s.title,"rows":s.max_row,"cols":s.max_column,"first_rows":[[str(v)[:150] if v is not None else None for v in row] for row in s.iter_rows(min_row=1,max_row=min(3,s.max_row or 3),values_only=True)]} for s in w]
    if name.lower().endswith(".csv"):
        return {"header":next(csv.reader(io.StringIO(raw.decode("utf-8-sig",errors="replace"))))}
    if name.lower().endswith(".zip"):
        return {"members":zipfile.ZipFile(io.BytesIO(raw)).namelist()}
    return {}
for key,doi,pmc in sources:
    rec={"source":key,"doi":doi,"attempts":[]};receipts.append(rec)
    try:
        if not pmc and key=="hassa2023":
            q=get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",params={"query":"DOI:"+doi,"format":"json"});q.raise_for_status()
            found=[v for v in q.json()["resultList"]["result"] if v.get("doi")==doi and v.get("pmcid")]
            if len(found)==1:pmc=found[0]["pmcid"]
        urls=[]
        if pmc:
            q=get(base,params={"list-type":"2","prefix":pmc});q.raise_for_status()
            keys=[v.text for v in ET.fromstring(q.content).findall(".//{*}Contents/{*}Key") if v.text]
            rec["pmc_keys"]=keys
            urls=[(k.rsplit("/",1)[-1],base+quote(k,safe="/")) for k in keys if k.lower().endswith((".xlsx",".xls",".csv",".tsv",".zip"))]
        if key=="grossenbacher2017":
            urls=[("nph14534-sup-0002-TablesS1-S3.xlsx","https://nph.onlinelibrary.wiley.com/doi/suppl/10.1111/nph.14534/supinfo/nph14534-sup-0002-TablesS1-S3.xlsx")]
        for name,url in urls[:12]:
            a={"name":name,"url":url};rec["attempts"].append(a)
            try:
                q=get(url);a["http"]=q.status_code;a["bytes"]=len(q.content);a["content_type"]=q.headers.get("Content-Type")
                if q.status_code!=200:continue
                a["sha256"]=hashlib.sha256(q.content).hexdigest()
                a["schema"]=schema(q.content,name)
                # Only explicitly CC-BY article supplements archived for local follow-up.
                if key in ("razanajatovo2016","hassa2023") and a["schema"]:
                    d=out/key;d.mkdir(exist_ok=True);(d/pathlib.Path(name).name).write_bytes(q.content)
            except Exception as e:a["error"]=str(e)[:350]
    except Exception as e:rec["error"]=str(e)[:350]
    write("source_receipts.json",receipts)
print("SOURCE RECEIPTS",json.dumps(receipts),flush=True)
