"""Reacquire original NHM ADEPT BHL structured tube measurements by frozen record ID.
No OCR inference. Reproduce historical source-specific midpoint class (5/20 mm);
compare against staging candidate and public resolved axis separately.
"""
import requests,csv,gzip,io,hashlib,json,re,pathlib,sys,collections,concurrent.futures
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
src=pathlib.Path("data/v2/staging/traits/direct_llm_pilot/20260808_nhm_adept_bhl/nhm_adept_bhl_evidence.csv.gz")
rid="cc636680-abfb-4143-9b99-62dcb562f8da"
api="https://data.nhm.ac.uk/api/3/action/datastore_search"
fields=["_id","taxon","source_id","corolla tube min_ length [cm]","corolla tube max_ length [cm]"]
def digest(b):return hashlib.sha256(b).hexdigest()
def write(n,v):(out/n).write_text(json.dumps(v,indent=2)+"\n")
old=[r for r in csv.DictReader(gzip.open(src,"rt")) if r["trait_name"]=="tube_depth_class"]
assert len(old)==3148
scaffold={};expected=collections.defaultdict(set)
for r in old:
    m=re.fullmatch(r"nhm:([A-Za-z0-9_-]+):tube_depth_class",r["source_record_id"])
    assert m,r["source_record_id"]
    i=m[1];k=(r["accepted_species"],r["source_lineage"])
    if i in scaffold:assert scaffold[i]==k
    scaffold[i]=k;expected[i].add(r["normalized_value"])
ids=sorted(scaffold)
receipt={"doi":"10.5519/p3dm31kc","resource_id":rid,"historical_evidence_sha256":digest(src.read_bytes()),"historical_staging_rows":len(old),"unique_record_ids":len(ids),"source_rule":"original prepare_nhm_adept_bhl_source_package_20260808.py: midpoint <=5 mm shallow; <=20 intermediate; else deep","provider_license_page":"https://data.nhm.ac.uk/dataset/angiosperm-functional-traits-extracted-from-botanical-descriptions","retrieval_receipts":[]}
def batch(batch):
    a={"requested":len(batch),"first":batch[0],"last":batch[-1]}
    try:
        q=requests.get(api,params={"resource_id":rid,"limit":len(batch),"fields":",".join(fields),"filters":json.dumps({"_id":batch})},timeout=(15,75))
        a.update(http=q.status_code,sha256=digest(q.content))
        q.raise_for_status();j=q.json();assert j.get("success")
        rows=j["result"]["records"];a["received"]=len(rows)
        if not all(str(r["_id"]) in batch for r in rows):raise ValueError("filter returned unexpected IDs")
        return a,rows
    except Exception as e:a["error"]=str(e)[:300];return a,[]
# Probe first so a blocked endpoint does not trigger dozens of redundant requests.
batches=[ids[i:i+100] for i in range(0,len(ids),100)]
first=batch(batches[0]);results=[first]
if first[1]:
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as p:results+=list(p.map(batch,batches[1:]))
rows={}
for a,rr in results:
    receipt["retrieval_receipts"].append(a)
    for r in rr:
        i=int(r["_id"])
        if i in rows:assert rows[i]==r
        rows[i]=r
# If the legacy IDs no longer resolve, obtain the provider's public bulk resource.
# Only exact species/page joins are allowed, and only one distinct measurement vector.
if not rows:
    try:
        m=requests.get("https://data.nhm.ac.uk/api/3/action/resource_show",params={"id":rid},timeout=(15,60))
        m.raise_for_status();meta=m.json()["result"];assert meta["id"]==rid
        url=meta["url"];receipt["current_resource"]={k:meta.get(k) for k in ("id","name","url","last_modified","created","hash","format")}
        assert url.startswith("https://data.nhm.ac.uk/"),"Unexpected provider host"
        q=requests.get(url,stream=True,timeout=(20,120));q.raise_for_status()
        buf=bytearray()
        for chunk in q.iter_content(1024*1024):
            buf.extend(chunk)
            if len(buf)>300_000_000:raise ValueError("bulk resource exceeds size cap")
        receipt["bulk_download"]={"sha256":digest(buf),"bytes":len(buf),"content_type":q.headers.get("Content-Type")}
        rr=csv.DictReader(io.StringIO(buf.decode("utf-8-sig",errors="replace")))
        assert set(fields[1:])<=set(rr.fieldnames or []),rr.fieldnames
        wanted=set(scaffold.values());bykey=collections.defaultdict(dict);n=0
        for r in rr:
            n+=1;k=(str(r["taxon"]).strip(),"bhl:page:"+str(r["source_id"]).strip())
            if k in wanted:
                # Dedupe identical structured measurements, not competing vectors.
                v=tuple(str(r.get(f) or "") for f in fields[3:])
                bykey[k][v]=r
        receipt["bulk_rows"]=n;receipt["bulk_exact_page_name_keys"]=len(bykey)
        receipt["bulk_ambiguous_measurement_keys"]=sum(len(v)>1 for v in bykey.values())
        for i,k in scaffold.items():
            v=bykey.get(k,{})
            if len(v)==1:rows[i]=next(iter(v.values()))
        receipt["bulk_unique_page_name_recovery"]=len(rows)
    except Exception as e:receipt["bulk_error"]=str(e)[:500]
# The published datastore cursor was the historical acquisition route.
# Diagnose its schema and cursor on the first unfiltered response. Use it only
# if it actually exposes the expected public resource and stable cursor.
if not rows:
    try:
        wanted=set(scaffold.values());bykey=collections.defaultdict(dict)
        byid={};offset=0;after=None;total=None;seen=set();pages=[]
        while total is None or offset<total:
            params={"resource_id":rid,"limit":1000,"fields":",".join(fields)}
            if after is None:params["offset"]=offset
            else:params["after"]=json.dumps(after)
            q=requests.get(api,params=params,timeout=(15,75));q.raise_for_status()
            j=q.json();assert j.get("success");result=j["result"]
            if total is None:
                total=int(result["total"]);assert 100000<=total<=120000,total
                receipt["cursor_first_schema"]=[{"id":x.get("id"),"type":x.get("type")} for x in result.get("fields",[])]
                receipt["cursor_total"]=total
            assert int(result["total"])==total,"resource changed mid-replay"
            rr=result["records"];assert rr,"empty page before total"
            for r in rr:
                i=str(r["_id"]);assert i not in seen,"repeated record ID";seen.add(i)
                k=(str(r["taxon"]).strip(),"bhl:page:"+str(r["source_id"]).strip())
                if i in scaffold and k==scaffold[i]:byid[i]=r
                if k in wanted:
                    v=tuple(str(r.get(f) or "") for f in fields[3:])
                    bykey[k][v]=r
            pages.append({"offset":offset,"n":len(rr),"sha256":digest(q.content)})
            offset+=len(rr);after=result.get("after")
            if offset<total:assert after,"original cursor unavailable; stop rather than cross unsupported offsets"
            if len(pages)%20==0:print("NHM CURSOR",offset,total,flush=True)
        receipt["cursor_pages"]=pages;receipt["cursor_rows"]=offset
        receipt["cursor_exact_record_id_matches"]=len(byid)
        receipt["cursor_exact_page_name_keys"]=len(bykey)
        receipt["cursor_ambiguous_measurement_keys"]=sum(len(v)>1 for v in bykey.values())
        rows.update(byid)
        for i,k in scaffold.items():
            v=bykey.get(k,{})
            if i not in rows and len(v)==1:rows[i]=next(iter(v.values()))
        receipt["cursor_page_name_or_id_recovery"]=len(rows)
    except Exception as e:receipt["cursor_error"]=str(e)[:500]
cand={};identity_conflicts=0;numeric_absent=0
for i,r in rows.items():
    name,page=scaffold[i]
    if str(r["taxon"]).strip()!=name or "bhl:page:"+str(r["source_id"]).strip()!=page:
        identity_conflicts+=1;continue
    nums=[]
    for f in fields[3:]:nums.extend(float(x)*10 for x in re.findall(r"\d+(?:\.\d+)?",str(r.get(f) or "")))
    if not nums:numeric_absent+=1;continue
    midpoint=sum(nums)/len(nums)
    v="shallow" if midpoint<=5 else "intermediate" if midpoint<=20 else "deep"
    cand[i]=(name,page,nums,midpoint,v)
s=collections.Counter()
for i,v in expected.items():
    s["eligible"]+=1
    if i not in cand:s["missing"]+=1
    elif {cand[i][-1]}==v:s["exact"]+=1
    elif cand[i][-1] in v:s["partial"]+=1
    else:s["disjoint"]+=1
receipt.update(retrieved_records=len(rows),identity_conflicts=identity_conflicts,numeric_absent=numeric_absent,staging_comparison=dict(s),candidate_states=dict(collections.Counter(r[-1] for r in cand.values())))
with (out/"tube_depth_candidate_matrix.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["record_id","accepted_species","bhl_lineage","tube_measurements_mm","midpoint_mm","source_class"])
    for i,(n,p,num,mid,v) in sorted(cand.items()):w.writerow([i,n,p,json.dumps(num),mid,v])
write("receipt.json",receipt);print("NHM REPLAY",json.dumps(receipt),flush=True)
# Public comparison requires exact page plus taxon, avoids attributing another species from the same page.
def get(url):
    r=requests.get(url,timeout=(15,90));r.raise_for_status();return r.content
meta=json.loads(get("https://zenodo.org/api/records/22704973"));assert meta["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in meta["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
b=get(entry["links"].get("content") or entry["links"]["self"]);assert digest(b)=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
ref=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)))));assert len(ref)==46274
staging={(n,p) for n,p in scaffold.values()}
actual=collections.defaultdict(set)
for n,p,num,mid,v in cand.values():actual[(n,p)].add(v)
expected_public=collections.defaultdict(set)
for a in ref:
    states=None
    for item in a["trait_composition"].split("|"):
        t,sep,v=item.partition("=")
        if t.strip()=="tube_depth_class" and sep:states=set(json.loads(v))
    if states:
        for page in set(re.findall(r"bhl:page:\d+",a["source_lineages"])):
            k=(a["accepted_species"],page)
            if k in staging:expected_public[k].update(states)
sc=collections.Counter()
for k,v in expected_public.items():
    a=actual.get(k,set());sc["eligible"]+=1
    if not a:sc["missing"]+=1
    elif a==v:sc["exact"]+=1
    elif a&v:sc["partial"]+=1
    else:sc["disjoint"]+=1
receipt["public_page_species_comparison"]=dict(sc)
receipt["scope"]="Archived staging record IDs and species/page keys used only as scaffold. Classification from refreshed public structured measurements. No assertion of historical raw byte equality, no private resolved data or new model fitting."
write("receipt.json",receipt);print("NHM PUBLIC COMPARISON",json.dumps({k:v for k,v in receipt.items() if k!="retrieval_receipts"}),flush=True)
