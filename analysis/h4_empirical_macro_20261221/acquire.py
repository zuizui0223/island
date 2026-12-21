import hashlib, json, re, pathlib, concurrent.futures, io, zipfile
from urllib.parse import urljoin, urlsplit, unquote
import requests, pandas as pd
from bs4 import BeautifulSoup
out=pathlib.Path("h4_empirical_out"); out.mkdir(exist_ok=True)
allowed={".xlsx",".xls",".csv",".tsv",".txt",".zip",".rds",".rdata",".sav"}
def get(url):
    r=requests.get(url,timeout=(8,35),headers={"User-Agent":"Island-H4 research data retrieval (public records)"})
    r.raise_for_status(); return r
def fetch_file(url,folder,name,md5=None):
    name=pathlib.Path(unquote(name)).name
    if pathlib.Path(name).suffix.lower() not in allowed: return None
    r=get(url); b=r.content
    if r.headers.get("Content-Type","").startswith("text/html") or b[:200].lower().find(b"<html")>=0: raise ValueError("HTML, not data")
    digest=hashlib.md5(b).hexdigest()
    if md5 and digest!=md5: raise ValueError("MD5 mismatch")
    path=folder/name; path.write_bytes(b)
    return {"file":name,"url":r.url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":digest}
def figshare(folder,id):
    data=get(f"https://api.figshare.com/v2/articles/{id}").json()
    (folder/"metadata.json").write_text(json.dumps(data,indent=2))
    result=[]
    for f in data.get("files",[]):
        try:
            value=fetch_file(f["download_url"],folder,f["name"],f.get("computed_md5"))
            if value: result.append(value)
        except Exception as ex: result.append({"file":f["name"],"error":str(ex)})
    return result
def ratto(folder):
    doi="10.5258/SOTON/D0826"; data=get("https://api.datacite.org/dois/"+doi).json()
    (folder/"metadata.json").write_text(json.dumps(data,indent=2))
    attr=data["data"]["attributes"]; urls=set(attr.get("contentUrl") or [])
    landing=get(attr["url"]); (folder/"landing.html").write_text(landing.text)
    for a in BeautifulSoup(landing.text,"html.parser").find_all("a",href=True):
        u=urljoin(landing.url,a["href"]); ext=pathlib.Path(unquote(urlsplit(u).path)).suffix.lower()
        if ext in allowed: urls.add(u)
    results=[]
    for i,u in enumerate(sorted(urls)):
        name=pathlib.Path(unquote(urlsplit(u).path)).name
        if pathlib.Path(name).suffix.lower() not in allowed: continue
        try: 
            value=fetch_file(u,folder,name)
            if value: results.append(value)
        except Exception as ex: results.append({"url":u,"error":str(ex)})
    return results
def dryad(folder,doi):
    from urllib.parse import quote
    base="https://datadryad.org"
    data=get(base+"/api/v2/datasets/"+quote("doi:"+doi,safe="")).json()
    (folder/"metadata.json").write_text(json.dumps(data,indent=2))
    href=data["_links"]["stash:version"]["href"]
    files=get(base+href+"/files").json()["_embedded"]["stash:files"]
    result=[]
    for f in files:
        try:
            v=fetch_file(base+f["_links"]["stash:download"]["href"],folder,f["path"])
            if v: result.append(v)
        except Exception as ex: result.append({"file":f.get("path"),"error":str(ex)})
    return result
def schema(name,b):
    ext=pathlib.Path(name).suffix.lower()
    if ext in {".xlsx",".xls"}: tables=pd.read_excel(io.BytesIO(b),sheet_name=None,header=None)
    elif ext in {".csv",".tsv",".txt"}: tables={"table":pd.read_csv(io.BytesIO(b),sep=None,engine="python",header=None,encoding_errors="replace")}
    elif ext==".zip":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            return {n:schema(n,z.read(n)) for n in z.namelist() if pathlib.Path(n).suffix.lower() in {".xlsx",".xls",".csv",".tsv",".txt"} and z.getinfo(n).file_size<50_000_000}
    else: return {"status":"manual inspection needed"}
    return {k:{"shape":list(v.shape),"first_rows":v.head(4).fillna("").astype(str).values.tolist()} for k,v in tables.items()}
def run(source,method,arg):
    folder=out/source; folder.mkdir(exist_ok=True)
    try: files=method(folder,arg) if arg is not None else method(folder)
    except Exception as ex: files=[{"error":str(ex)}]
    audit={}
    for f in files:
        if f.get("sha256"):
            try: audit[f["file"]]=schema(f["file"],(folder/f["file"]).read_bytes())
            except Exception as ex: audit[f["file"]]={"error":str(ex)}
    return source,{"files":files,"schema":audit}
jobs=[("rodger2021",figshare,14607882),("ratto2018",ratto,None),("galapagos2018",figshare,6142373),("sulawesi",dryad,"10.5061/dryad.j74b646"),("dominica",dryad,"10.5061/dryad.5732bd7"),("island_network2025",dryad,"10.5061/dryad.t76hdr8bj")]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
    audit=dict(pool.map(lambda j:run(*j),jobs))
(out/"audit.json").write_text(json.dumps(audit,indent=2,ensure_ascii=False))
for k,v in audit.items(): print(k,[(f.get("file"),f.get("bytes"),f.get("error")) for f in v["files"]])
if not any(f.get("sha256") for v in audit.values() for f in v["files"]): raise SystemExit("No public source data retrieved; no empirical test possible")
