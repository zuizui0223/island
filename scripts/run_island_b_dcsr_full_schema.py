"""Complete bounded public DCSR source query and supported filter schema."""
import argparse,hashlib,json,re,urllib.request,urllib.parse,urllib.error
from collections import Counter
from pathlib import Path
from bs4 import BeautifulSoup
from run_island_b_dcsr_api_pilot import records,paths,BASE,QUERY
PORTAL="https://www.dutchcaribbeanspecies.org/linnaeus_ng/app/views/search/nsr_search_extended.php"
def fetch(url,accept,cap):
    rec={"endpoint":url}
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"Island-B source scope audit","Accept":accept})
        with urllib.request.urlopen(req,timeout=75) as r:
            b=r.read(cap+1);rec.update(http_status=r.status,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        if len(b)>cap:raise ValueError("response too large")
        return rec,b
    except urllib.error.HTTPError as e:rec.update(http_status=e.code,error_type="HTTPError")
    except Exception as e:rec["error_type"]=type(e).__name__
    return rec,None
def main(out):
    qurl=BASE+"query/?"+urllib.parse.urlencode(dict(QUERY,_size=3000,_sortFields="id"))
    qrec,b=fetch(qurl,"application/json",30_000_000)
    status={}
    if b is not None:
        try:
            q=json.loads(b);rs=records(q);total=q.get("totalSize") if isinstance(q,dict) else None
            ids=[x.get("id") for x in rs]
            exact=bool(isinstance(total,int) and total<=3000 and len(rs)==total and len(set(ids))==len(rs) and None not in ids
                       and all(x.get("sourceSystem",{}).get("code")=="DCSR" and x.get("defaultClassification",{}).get("kingdom")=="Plantae" for x in rs))
            ct=Counter();island=Counter();rank=Counter();occ=Counter()
            for x in rs:
                rank[str(x.get("taxonRank",""))]+=1
                for p,t,v in paths(x):
                    ct[p]+=1
                    if re.search(r'(island|location|distribution|establishment|presence|occurrenceStatus|trait|characteristic|attribute)',p,re.I):
                        island[p]+=1
                v=x.get("occurrenceStatusVerbatim")
                if isinstance(v,str) and len(v)<100:occ[v]+=1
            status=dict(total=total,parsed=len(rs),complete_source=exact,taxon_rank_counts=dict(rank),
                 candidate_scope_field_paths=dict(island),occurrence_status_vocabularies=dict(occ),
                 all_leaf_paths=dict(ct))
        except Exception as e:status={"complete_source":False,"parse_error":type(e).__name__}
    else:status={"complete_source":False}
    prec,h=fetch(PORTAL,"text/html",4_000_000);portal={}
    if h is not None:
        soup=BeautifulSoup(h,"html.parser")
        options=[]
        for o in soup.find_all("option"):
            name=" ".join(o.get_text(" ",strip=True).split())
            if re.match(r"^(Indigenous \(1\)|Introduced \(2\))\s*[-–]",name):
                par=o.find_parent("select")
                options.append(dict(label=name,option_attributes={k:v for k,v in o.attrs.items() if k in ("id","name","value","class") or k.startswith("data-")},
                    select_attributes={k:v for k,v in (par.attrs if par else {}).items() if k in ("id","name","class") or k.startswith("data-")}))
        exports=[]
        for a in soup.find_all("a"):
            if "export" in a.get_text(" ",strip=True).casefold() and "csv" in a.get_text(" ",strip=True).casefold():
                u=urllib.parse.urlparse(str(a.get("href","")))
                exports.append(dict(path=u.path,query_parameter_names=sorted(urllib.parse.parse_qs(u.query).keys()),has_onclick=bool(a.get("onclick"))))
        portal=dict(combined_island_status_options=options,official_csv_controls=exports,options_found=len(options))
    result=dict(status="public_source_scope_only",query_receipt=qrec,sourcewide=status,portal_receipt=prec,portal=portal,
       no_private_taxon_queries=True,no_labels_promoted=True)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
    print("Bounded source-wide and public filter schema receipt complete")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);main(p.parse_args().output)
