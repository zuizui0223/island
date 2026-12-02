"""Source-wide, bounded public DCSR API schema pilot. No protected inputs."""
import argparse,hashlib,json,re,urllib.request,urllib.parse,urllib.error
from collections import Counter
from pathlib import Path
BASE="https://api.biodiversitydata.nl/v2/taxon/"
QUERY={"sourceSystem.code":"DCSR","defaultClassification.kingdom":"Plantae"}
def get(path,params=None):
    url=BASE+path+("?" + urllib.parse.urlencode(params) if params else "")
    rec={"path":path,"query":params or {}}
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"Island-B public data schema audit (bounded requests)","Accept":"application/json"})
        with urllib.request.urlopen(req,timeout=50) as r:
            b=r.read(10_000_001);rec.update(http_status=r.status,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        if len(b)>10_000_000:raise ValueError("response cap")
        return rec,json.loads(b)
    except urllib.error.HTTPError as e:
        rec.update(http_status=e.code,error_type="HTTPError")
    except Exception as e:rec["error_type"]=type(e).__name__
    return rec,None
def paths(o,p=""):
    if isinstance(o,dict):
        for k,v in o.items():yield from paths(v,p+"."+k if p else k)
    elif isinstance(o,list):
        for v in o:yield from paths(v,p+"[]")
    else:yield p,type(o).__name__,o
def records(q):
    # Inspect actual result container and distinguish hit wrappers.
    if isinstance(q,list):xs=q
    elif isinstance(q,dict):
        xs=next((q[k] for k in ("resultSet","results","items","records") if isinstance(q.get(k),list)),[])
    else:xs=[]
    return [x.get("item",x) for x in xs if isinstance(x,dict) and isinstance(x.get("item",x),dict)]
def main(out):
    cr,c=get("count/",QUERY)
    qr,q=get("query/",dict(QUERY,_size=20,_sortFields="id"))
    mr,m=get("metadata/getFieldInfo")
    rs=records(q)
    keys=Counter();types={};enumerations={}
    for x in rs:
        for p,t,v in paths(x):
            keys[p]+=1;types.setdefault(p,set()).add(t)
            # Only public, short categorical status/island/characteristic fields.
            # Never return scientific names, citations, URLs, text descriptions or IDs.
            if re.search(r'(status|island|presence|indigenous|introduced|attribute|trait|characteristic)',p,re.I) and not re.search(r'(id|uri|url|description|text|scientificName|reference|name)',p,re.I):
                if isinstance(v,(bool,int,float)) or (isinstance(v,str) and len(v)<=64):
                    z=enumerations.setdefault(p,Counter())
                    if len(z)<=20:z[str(v)]+=1
    meta_paths=[]
    if m is not None:
        for p,_,v in paths(m):
            if isinstance(v,str) and len(v)<=150 and re.search(r'(presence|island|trait|characteristic|establishment|indigenous|introduced|attribute)',v,re.I) and re.fullmatch(r'[\w.\[\]-]+',v):
                meta_paths.append(v)
    result=dict(status="public_schema_pilot_only",count_request=cr,query_request=qr,metadata_request=mr,
        count_value=c if isinstance(c,(int,float)) else None,
        response_top_keys=sorted(q.keys()) if isinstance(q,dict) else [],
        response_total_fields={k:v for k,v in q.items() if isinstance(v,(int,float))} if isinstance(q,dict) else {},
        records_parsed=len(rs),record_key_paths={k:{"occurrences":v,"types":sorted(types[k])} for k,v in sorted(keys.items())},
        candidate_status_enumerations={k:dict(v) for k,v in enumerations.items() if len(v)<=20},
        metadata_candidate_paths=sorted(set(meta_paths))[:200],
        note="Schema evidence only; no private query names, no island-level origin inference or status promotion. Limited sample cannot establish full provider coverage.")
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print("DCSR public count/query/metadata response audit written")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);main(p.parse_args().output)
