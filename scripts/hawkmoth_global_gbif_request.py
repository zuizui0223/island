"""Single bounded GBIF download for the hawkmoth-to-own-flora support bridge.
No biological fits; no unrecorded species absences; no raw occurrence or own-flora export.
"""
import argparse,csv,hashlib,json,os,time
from pathlib import Path
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import requests

API="https://api.gbif.org/v1"
LIMIT=2500000
TRAIT_SHA="dff03d9008204d4239f62bb31388bc54b2fc51a6a91ed08bc43f83a7d5c26af1"
UA={"User-Agent":"island-hawkmoth-GBIF-research/1.0"}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def fetch(path,params=None):
    for i in range(3):
        try:
            r=requests.get(API+path,params=params,headers=UA,timeout=(15,45))
            r.raise_for_status(); return r.json()
        except requests.RequestException:
            if i==2:raise
            time.sleep(2**i)

def taxon(name,rank="SPECIES"):
    a=fetch("/species/match",{"name":name,"rank":rank,"strict":"true"})
    row={"query":name,"match_type":a.get("matchType"),"rank":a.get("rank"),"matched":a.get("canonicalName"),"status":a.get("status"),"key":None}
    if a.get("matchType")!="EXACT" or a.get("rank")!=rank or a.get("canonicalName")!=name:
        row["reason"]="not_exact";return row
    if rank=="SPECIES" and a.get("family")!="Sphingidae":
        row["reason"]="not_sphingidae";return row
    k=a.get("acceptedUsageKey") or a.get("usageKey")
    if not isinstance(k,int):
        row["reason"]="key_unavailable";return row
    b=fetch("/species/"+str(k))
    if b.get("rank")!=rank or b.get("taxonomicStatus")!="ACCEPTED" or (rank=="SPECIES" and b.get("family")!="Sphingidae"):
        row["reason"]="accepted_key_not_verified";return row
    row.update(key=k,accepted=b.get("canonicalName"),genus=b.get("genus"),reason="verified")
    return row

def main():
    p=argparse.ArgumentParser();p.add_argument("--traits",required=True);p.add_argument("--out",required=True);p.add_argument("--resume-key");a=p.parse_args()
    o=Path(a.out);o.mkdir(parents=True,exist_ok=True)
    assert sha(a.traits)==TRAIT_SHA,"trait hash mismatch"
    rows=list(csv.DictReader(open(a.traits)));assert len(rows)==166 and len({r["species"] for r in rows})==166
    family=taxon("Sphingidae","FAMILY")
    if family["key"] is None:raise RuntimeError("family key not verified")
    with ThreadPoolExecutor(max_workers=4) as e:
        match=list(e.map(lambda r:taxon(r["species"]),rows))
    by=defaultdict(list)
    lengths={r["species"]:float(r["proboscis_mm"]) for r in rows}
    for r in match:
        if r["key"] is not None:by[r["key"]].append(r)
    # Reject all colliding source taxa rather than average their traits.
    usable=[dict(v[0],proboscis_mm=lengths[v[0]["query"]]) for k,v in sorted(by.items()) if len(v)==1]
    n=sum(len(v) for v in by.values() if len(v)>1)
    dump(o/"taxonomy.json",{"family":family,"matches":match,"accepted_unique":usable,"collision_rows":n})
    params=[("year","2010,2025"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("occurrenceStatus","PRESENT"),("limit",0)]
    total=fetch("/occurrence/search",params+[("taxonKey",family["key"])])["count"]
    measured=fetch("/occurrence/search",params+[("taxonKey",v["key"]) for v in usable])["count"] if usable else 0
    scope="family" if 0<total<=LIMIT else "measured_only"
    keys=[family["key"]] if scope=="family" else [v["key"] for v in usable]
    count=total if scope=="family" else measured
    pre={"family_key":family["key"],"family_search_count":total,"measured_search_count":measured,"scope":scope,"selected_search_count":count,"taxonomy_input":166,"unique_accepted":len(usable),"collision_rows":n,"limit":LIMIT,"years":[2010,2025],"state":"preflight"}
    dump(o/"receipt.json",pre);print(json.dumps(pre),flush=True)
    if not 0<count<=LIMIT or len(usable)<100:
        pre["state"]="source_or_budget_gate_failed";dump(o/"receipt.json",pre);return
    pred={"type":"and","predicates":[{"type":"in","key":"TAXON_KEY","values":[str(k) for k in keys]},
        *[{"type":"equals","key":k,"value":v} for k,v in [("HAS_COORDINATE","true"),("HAS_GEOSPATIAL_ISSUE","false"),("OCCURRENCE_STATUS","PRESENT")]],
        {"type":"greaterThanOrEquals","key":"YEAR","value":"2010"},{"type":"lessThanOrEquals","key":"YEAR","value":"2025"}]}
    payload={"sendNotification":False,"format":"SIMPLE_CSV","predicate":pred}
    dump(o/"request.json",payload)
    if a.resume_key:
        key=a.resume_key
        status=fetch("/occurrence/download/"+key)
        # The collector must compare this archived predicate before reading a resume key.
        actual=status.get("request",{}).get("predicate")
        if actual!=pred:raise ValueError("resume predicate not identical")
    else:
        user=os.environ.get("GBIF_USERNAME");password=os.environ.get("GBIF_PASSWORD")
        if not user or not password:
            pre["state"]="credentials_unavailable";dump(o/"receipt.json",pre);return
        # Exactly ONE POST; no automatic retry or duplicate submission.
        r=requests.post(API+"/occurrence/download/request",json=payload,auth=(user,password),headers=UA,timeout=(20,90))
        if r.status_code not in (200,201,202):
            pre.update(state="submission_failed",http_status=r.status_code);dump(o/"receipt.json",pre);return
        key=r.text.strip().strip('"')
        if not key or len(key)>100 or not all(c.isdigit() or c=="-" for c in key):
            pre["state"]="unexpected_download_key";dump(o/"receipt.json",pre);return
    pre.update(state="submitted",download_key=key);dump(o/"receipt.json",pre);print(json.dumps(pre),flush=True)
    for i in range(30):
        s=fetch("/occurrence/download/"+key)
        pre.update(state=s.get("status"),doi=s.get("doi"),total_records=s.get("totalRecords"),download_link=s.get("downloadLink"),size=s.get("size"))
        dump(o/"receipt.json",pre)
        if s.get("status") in ("SUCCEEDED","FAILED","KILLED","CANCELLED"):break
        time.sleep(12)
    print(json.dumps(pre),flush=True)
if __name__=="__main__":main()
