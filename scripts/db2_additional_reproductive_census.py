"""Acquire public reproductive trait datasets; preserve authentic bytes, disclose access failures.
No row-level source material is published; the workflow encrypts the source bundle."""
import hashlib,json,pathlib,sys,io,zipfile,re,concurrent.futures as F
import requests,pandas as pd
P=pathlib.Path
out,work=map(P,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
def get(u,**kw):
 r=requests.get(u,timeout=(12,75),headers={"User-Agent":"island-reproductive-traits-acquisition/2.0","Accept":"*/*"},**kw)
 r.raise_for_status();return r
def source(item):
 label,doi,kind,urls=item; errors=[]
 for url in urls:
  try:
   r=get(url);b=r.content
   if kind in ("xlsx","zip"):
    assert zipfile.is_zipfile(io.BytesIO(b)),"response not ZIP"
    z=zipfile.ZipFile(io.BytesIO(b))
    if kind=="xlsx":
     f=pd.ExcelFile(io.BytesIO(b));schema={sheet:{"size":list(f.parse(sheet,header=None).shape),"first_rows":f.parse(sheet,header=None,nrows=4).fillna("").astype(str).values.tolist()} for sheet in f.sheet_names}
    else:schema={"members":z.namelist()[:100]}
   else:
    assert not b.lstrip().startswith((b"<",b"{")),"response not CSV"
    f=pd.read_csv(io.BytesIO(b),encoding="latin-1",dtype=str); assert f.shape[0]>20 and f.shape[1]>1
    schema={"rows":len(f),"columns":list(f)}
   (work/(label+"."+kind)).write_bytes(b)
   (work/(label+"_schema.json")).write_text(json.dumps(schema,default=str))
   return label,{"doi":doi,"status":"retrieved","requested_url":url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"schema":{k:v for k,v in schema.items() if k!="first_rows"} if kind!="xlsx" else {"sheets":{k:v["size"] for k,v in schema.items()}}}
  except Exception as e:errors.append({"url":url,"error":type(e).__name__,"status":getattr(getattr(e,"response",None),"status_code",None),"message":str(e)[:180]})
 return label,{"doi":doi,"status":"not_retrieved","failures":errors}
def dryad(id):return ["https://datadryad.org/api/v2/files/"+str(id)+"/download","https://datadryad.org/downloads/file_stream/"+str(id)]
items=[
 ("lanuza_2023","10.5281/zenodo.6705621","xlsx",["https://raw.githubusercontent.com/JoseBSL/Reproductive-traits/v.1.0.1/Data/Trait_data_raw/Trait_data_final.xlsx","https://raw.githubusercontent.com/joseblanuza/Reproductive-traits/master/Data/Trait_data_raw/Trait_data_final.xlsx"]),
 ("wang_sex_2021","10.5061/dryad.s1rn8pk7n","csv",dryad(835904)),
 ("moeller_2018","10.5061/dryad.577q1","csv",dryad(30086)),
 ("grossenbacher_2015","10.5061/dryad.hv117","zip",dryad(2659)),
]
with F.ThreadPoolExecutor(max_workers=4) as ex: results=dict(ex.map(source,items))
try:
 versions=get("https://gift.uni-goettingen.de/api/index.php?query=versions").json()
 (work/"gift_versions.json").write_text(json.dumps(versions))
 # The beta endpoint is used only as a metadata discovery fallback, not as pinned data.
 url="https://gift.uni-goettingen.de/api/extended/index.php?query=traits_meta"
 rr=get(url);meta=rr.json();assert isinstance(meta,list) and meta
 (work/"gift_meta.json").write_bytes(rr.content)
 pat=re.compile("pollinat|breeding|mating|self|sex|reproduc|flower|floral",re.I)
 relevant=[a for a in meta if pat.search(str(a.get("Trait1",""))+" "+str(a.get("Trait2","")))]
 results["GIFT_metadata"]={"status":"retrieved","version_response":versions,"query_url":url,"relevant_traits":relevant}
except Exception as e:results["GIFT_metadata"]={"status":"failed","error":str(e)[:250]}
(out/"reproductive_source_census.json").write_text(json.dumps(results,indent=2,default=str)+"\n")
print(json.dumps(results,default=str),flush=True)
