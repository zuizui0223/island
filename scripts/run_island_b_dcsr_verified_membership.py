"""Verify actual public DCSR filtered TSV membership; only anonymous protected join."""
from __future__ import annotations
import argparse,csv,hashlib,io,json,re,time,urllib.parse,urllib.robotparser
from collections import Counter,defaultdict
from pathlib import Path
import pandas as pd
import requests
from bs4 import BeautifulSoup
from playwright.sync_api import sync_playwright,TimeoutError as PWTimeout
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import _complete_direct,_by_genus,strict_direct_928_flora
from run_island_b_dcsr_api_pilot import BASE,QUERY,records
PORTAL="https://www.dutchcaribbeanspecies.org/linnaeus_ng/app/views/search/nsr_search_extended.php"
HOSTS={"www.dutchcaribbeanspecies.org","dutchcaribbeanspecies.org"}
UA="IslandBResearch/1.0 (public checklist reconciliation)"
SLOTS=(("Aruba","Indigenous","227"),("Aruba","Introduced","228"),("Bonaire","Indigenous","230"),("Bonaire","Introduced","231"))
OPTIONS={"227","228","230","231","243","246","233","234","244","247","221","222","245","248","218","219","224","225"}
ANCHORS={"Aruba":(-69.97,12.5,180),"Bonaire":(-68.25,12+10/60,281)}
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(x):return " ".join(str(x or "").split())
def nhead(x):return re.sub(r"[^a-z]","",norm(x).casefold())
def taxid(url):
    p=urllib.parse.urlsplit(norm(url))
    if p.scheme not in ("http","https") or p.netloc not in HOSTS or not p.path.endswith("/views/species/nsr_taxon.php"):return None
    v=urllib.parse.parse_qs(p.query).get("id",[])
    return v[0] if len(v)==1 and re.fullmatch(r"\d+",v[0]) else None

def parse_export(b):
    """Preserve schema failures; positive rows do not require a complete list."""
    out={"bytes":len(b),"sha256":sha(b)}
    txt=None
    for enc in ("utf-8-sig","utf-16","cp1252"):
        try:
            x=b.decode(enc)
            if "\t" in x and "\0" not in x:txt=x;out["encoding"]=enc;break
        except UnicodeError:pass
    if txt is None or txt.lstrip().lower().startswith(("<html","<!doctype")):return [],dict(out,reason="not_tsv")
    rows=[x for x in csv.reader(io.StringIO(txt),delimiter="\t") if any(norm(y) for y in x)]
    out["raw_width_counts"]=dict(Counter(str(len(x)) for x in rows))
    def trim(x):
        y=list(x)
        while len(y)>3 and not norm(y[-1]):y.pop()
        return y
    rr=[trim(x) for x in rows]
    out["trimmed_width_counts"]=dict(Counter(str(len(x)) for x in rr))
    if not rr:return [],dict(out,reason="empty")
    # Only recognize a real header with identified scientific-name and URL fields.
    hdr=rr[0];h=[nhead(x) for x in hdr]
    sci=[i for i,k in enumerate(h) if k in ("scientificname","scientificnaam","wetenschappelijkenaam","scientific","taxonname","scientificnames","taxon","name")]
    urls=[i for i,k in enumerate(h) if k in ("url","link","taxonurl","urltotaxon","urltaxon","website","webpage","urltothewebpageofthetaxon")]
    header=len(sci)==1 and len(urls)==1 and sci[0]!=urls[0]
    out["header_present"]=header
    if header:
        ni,ui=sci[0],urls[0];width=len(hdr);rr=rr[1:]
        out["header_columns"]=width
        out["extra_header_columns"]=max(width-3,0)
        out["normalized_header_fields"]=h
    else:
        # Documented three-field ordering, including the first row.
        # Never guess a header or nonempty extra-field semantics.
        ni,ui,width=0,2,3
        out["recognized_header"]=False
    out["data_rows"]=len(rr)
    valid=[];bad=Counter()
    for x in rr:
        if len(x)!=width:
            bad["unexpected_width"]+=1;continue
        if not norm(x[ni]):
            bad["empty_scientific_name"]+=1;continue
        t=taxid(x[ui])
        if t is None:
            bad["invalid_provider_detail_url"]+=1;continue
        valid.append((t,norm(x[ni]),norm(x[ui])))
    # Exact duplicate rows may be collapsed for positive membership only;
    # conflicting names for one provider ID are excluded entirely.
    by=defaultdict(list)
    for x in valid:by[x[0]].append(x)
    kept=[]
    for xs in by.values():
        if len({v[1] for v in xs})!=1:
            bad["conflicting_duplicate_id"]+=len(xs);continue
        kept.append(xs[0]);bad["redundant_duplicate_id"]+=len(xs)-1
    out.update(valid_detail_url_rows=len(valid),unique_valid_records=len(kept),
               rejected_rows=sum(bad.values()),rejection_counts=dict(bad),
               all_rows_valid=len(kept)==len(rr))
    assert len(kept)+sum(bad.values())==len(rr)
    # Schema shapes only; no names/URLs/record rows exported.
    if rr:
        out["first_row_field_kinds"]=[
            "provider_detail_url" if taxid(x) else
            "empty" if not norm(x) else
            "other_url" if norm(x).startswith(("https://","http://")) else "text"
            for x in rr[0]]
    return kept,dict(out,reason="schema_valid" if kept else "no_valid_provider_rows")

def taxonomy():
    q=BASE+"query/?"+urllib.parse.urlencode(dict(QUERY,_size=3000,_sortFields="id"))
    rr=requests.get(q,headers={"Accept":"application/json","User-Agent":UA},timeout=90)
    rr.raise_for_status()
    assert len(rr.content)<30_000_000
    d=rr.json();rs=records(d);assert len(rs)==d["totalSize"]<=3000 and len({x["id"] for x in rs})==len(rs)
    assert all(x["sourceSystem"]["code"]=="DCSR" and x["defaultClassification"]["kingdom"]=="Plantae" for x in rs)
    counts=Counter();byid={}
    for x in rs:
        a=x.get("acceptedName",{});s=norm(a.get("taxonomicStatus")).casefold()
        counts["status:"+s]+=1
        if x.get("taxonRank")!="species" or s!="accepted name" or norm(a.get("infraspecificEpithet")):continue
        bi=norm(a.get("genusOrMonomial"))+" "+norm(a.get("specificEpithet"))
        if not re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",bi):continue
        i=norm(x.get("sourceSystemId"))
        if not re.fullmatch(r"\d+",i) or norm(x.get("id"))!=i+"@DCSR":
            counts["source_id_or_combined_id_mismatch"]+=1;continue
        rid=taxid(x.get("recordURI"))
        if rid is not None and rid!=i:
            counts["record_URI_id_conflict"]+=1;continue
        counts["record_URI_id_valid" if rid==i else "record_URI_not_parsed"]+=1
        if i in byid:raise ValueError("duplicate plant provider identity")
        names={bi,norm(a.get("fullScientificName"))}
        for key in ("author","authorshipVerbatim"):
            v=norm(a.get(key))
            if v:names.add(bi+" "+v)
        byid[i]=(bi,names)
    return byid,dict(total=len(rs),response_sha256=sha(rr.content),exact_accepted_species_ids=len(byid),taxonomy_status_counts=dict(counts))

def match_plants(rows,api):
    out=[];disagree=0
    for i,n,u in rows:
        if i not in api:continue
        bi,exact_names=api[i]
        if n not in exact_names:
            disagree+=1;continue
        out.append((i,bi,u))
    return out,disagree

def traits(url):
    return urllib.parse.parse_qs(urllib.parse.urlsplit(url).query).get("traits",[])

def count_results(body):
    patterns=[r"(?i)(?:search results|results found|number of results|total results)\s*[:(]?\s*([0-9][0-9,.]*)",
              r"(?i)\b([0-9][0-9,.]*)\s+(?:search results|results found|species found|taxa found)\b",
              r"(?i)\b(?:showing|displaying|results)\s+\d+\s*[-–]\s*\d+\s+(?:of|out of)\s+([0-9][0-9,.]*)"]
    ns={int(re.sub(r"\D","",m)) for p in patterns for m in re.findall(p,body)}
    return next(iter(ns)) if len(ns)==1 else None

def verify_details(plants,expected):
    # Stable source-wide selection, not matched to the protected roster.
    selected=sorted(plants,key=lambda x:sha(x[0].encode()))[:3]
    if len(selected)<3:return dict(checked=0,passed=0,required=3)
    s=requests.Session();s.headers["User-Agent"]=UA;rp=urllib.robotparser.RobotFileParser()
    try:
        r=s.get("https://www.dutchcaribbeanspecies.org/robots.txt",timeout=20)
        if r.status_code==200:rp.parse(r.text.splitlines())
        elif r.status_code==404:rp.allow_all=True
        else:return dict(checked=0,passed=0,required=3,reason="robots_unavailable")
    except requests.RequestException:return dict(checked=0,passed=0,required=3,reason="robots_unavailable")
    checks=[]
    for i,n,u in selected:
        if not rp.can_fetch("IslandBResearch",u):checks.append(False);continue
        try:
            time.sleep(1.25);r=s.get(u,timeout=25)
            if r.status_code!=200 or taxid(r.url)!=i:checks.append(False);continue
            q=BeautifulSoup(r.content,"html.parser")
            titles=" ".join(norm(x.get_text(" ",strip=True)) for x in q.find_all(["h1","h2","title"]))
            body=q.get_text("\n",strip=True)
            p=re.search(r"(?im)^\s*Presence status\s*$",body)
            if not p:checks.append(False);continue
            section=body[p.end():]
            stop=re.search(r"(?im)^\s*(?:Distribution description|Notes on presence status|Publications|Partner organisations)\b",section)
            if stop:section=section[:stop.start()]
            checks.append(bool(re.search(r"\b"+re.escape(n)+r"\b",titles) and expected in [norm(x) for x in section.splitlines()]))
        except requests.RequestException:checks.append(False)
    return dict(checked=len(checks),passed=sum(checks),required=3)

def one(browser,unit,state,opt,api):
    rec=dict(public_unit=unit,status_filter=state,option=opt,verified_positive_membership=False,complete_list=False)
    ctx=browser.new_context(accept_downloads=True,user_agent=UA)
    try:
        page=ctx.new_page();resp=page.goto(PORTAL,wait_until="domcontentloaded",timeout=60000)
        rec["http"]=resp.status if resp else None
        sel=page.locator("#trait-21");sel.wait_for(state="attached",timeout=20000)
        expected=state+" ("+("1" if state=="Indigenous" else "2")+") - "+unit
        for label in ("Filter search","Presence and distribution"):
            if sel.is_visible():break
            q=page.get_by_text(label,exact=True)
            vis=[q.nth(i) for i in range(q.count()) if q.nth(i).is_visible()]
            if len(vis)==1:vis[0].click(timeout=10000);page.wait_for_timeout(400)
        if not sel.is_visible() or norm(sel.locator("option[value='"+opt+"']").inner_text())!=expected:
            return rec|{"reason":"filter_unavailable"},[]
        exp=page.get_by_role("link",name=re.compile(r"Export \(as CSV\)",re.I))
        old=exp.get_attribute("href");oldurl=page.url
        initial_traits=traits(oldurl)
        sel.select_option(value=opt,timeout=20000)
        try:page.wait_for_load_state("networkidle",timeout=15000)
        except PWTimeout:pass
        for _ in range(10):
            href=exp.get_attribute("href") or ""
            body=page.locator("body").inner_text()
            visible=page.get_by_text(expected,exact=False)
            applied=visible.evaluate_all("(xs)=>xs.filter(x=>!['OPTION','SELECT'].includes(x.tagName)&&x.getClientRects().length>0&&x.textContent.trim().length<150).length")>0
            changed=href!=old or page.url!=oldurl
            if applied and changed:break
            time.sleep(1)
        export_url=urllib.parse.urljoin(page.url,href)
        pt,et=traits(page.url),traits(export_url)
        # Actual public filter strings are opaque; do not guess their codec.
        # Bind via the observed UI action/label and matching export state.
        binding=bool(pt and pt==et and pt!=initial_traits and applied and changed)
        rec.update(applied_label=bool(applied),export_state_changed=bool(changed),
            same_serialized_traits=bool(pt and pt==et),initial_traits_changed=bool(pt!=initial_traits),
            serialized_filter_sha256=sha(json.dumps(pt,sort_keys=True).encode()),
            serialized_filter_length=sum(len(x) for x in pt),filter_binding_verified=binding)
        if not binding:return rec|{"reason":"filter_binding_unverified"},[]
        current=page.locator("a[href*='nsr_taxon.php?id=']").evaluate_all("(xs)=>xs.filter(x=>x.getClientRects().length>0).map(x=>x.href)")
        ui={t for t in map(taxid,current) if t}
        total=count_results(body);rec["explicit_result_count"]=total
        if total is not None and total>5000:return rec|{"reason":"provider_cap"},[]
        with page.expect_download(timeout=60000) as info:exp.click(timeout=15000)
        b=Path(info.value.path()).read_bytes()
        if len(b)>15_000_000:return rec|{"reason":"file_cap"},[]
        rr,a=parse_export(b);rec["export"]=a
        if a["reason"]!="schema_valid":return rec|{"reason":a["reason"]},[]
        rid={x[0] for x in rr};rec["visible_result_ids"]=len(ui);rec["visible_ids_in_export"]=len(ui&rid)
        if not ui or not ui<=rid:return rec|{"reason":"visible_rows_not_replayed"},[]
        plants,dis=match_plants(rr,api)
        rec["exact_accepted_plant_records"]=len(plants);rec["id_matched_name_disagreements"]=dis
        check=verify_details(plants,expected);rec["public_detail_check"]=check
        if check["checked"]!=3 or check["passed"]!=3:return rec|{"reason":"detail_status_not_verified"},[]
        rec["complete_list"]=bool(total is not None and total==len(rr) and len(rr)<5000 and a["all_rows_valid"])
        rec["verified_positive_membership"]=True;rec["reason"]="verified_positive_membership_only" if not rec["complete_list"] else "verified_complete_export"
        return rec,[(unit,state,n) for _,n,_ in plants]
    except Exception as e:return rec|{"reason":type(e).__name__},[]
    finally:ctx.close()

def join(root,polygons,records):
    import geopandas as gpd
    from shapely.geometry import Point
    for p,h in INPUTS.items():
        assert sha((root/p).read_bytes())==h
    l=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    f=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species","origin_status"])
    ori,gate=strict_direct_928_flora(l,f);triple=_complete_direct(l)
    ori=ori[ori.accepted_species.isin(triple.index)]
    assert gate["n_original_eligible_islands"]==928 and len(triple)==2234 and len(ori)==81635
    g=gpd.read_file(polygons).to_crs(4326);assert len(g)==8265 and g.island_id.is_unique and set(ori.island_id)<=set(g.island_id)
    out=[]
    for unit,(lon,lat,area) in ANCHORS.items():
        hit=g[g.geometry.contains(Point(lon,lat))]
        ok=len(hit)==1 and .75<=float(hit.area_km2.iloc[0])/area<=1.25
        slot=dict(public_unit=unit,unique_polygon_area_gate=bool(ok),provider_includes_adjacent_islets=True)
        if not ok:out.append(slot);continue
        i=hit.island_id.iloc[0];q=ori[ori.island_id==i]
        slot["original_parent_eligible"]=bool(len(q));slot["original_direct_rows"]=len(q)
        n={sp for u,s,sp in records if u==unit and s=="Indigenous"};a={sp for u,s,sp in records if u==unit and s=="Introduced"}
        conflict=n&a;n-=conflict;a-=conflict
        slot.update(provider_status_conflicts=len(conflict),matched_indigenous_code_rows=int(q.accepted_species.isin(n).sum()),
                    matched_introduced_code_rows=int(q.accepted_species.isin(a).sum()),
                    unresolved_indigenous_code_candidates=int((q.origin_status.eq("unresolved")&q.accepted_species.isin(n)).sum()),
                    unresolved_introduced_code_candidates=int((q.origin_status.eq("unresolved")&q.accepted_species.isin(a)).sum()),
                    prior_status_disagreements=int(((q.origin_status.eq("introduced")&q.accepted_species.isin(n))|(q.origin_status.eq("native")&q.accepted_species.isin(a))).sum()),
                    old_documented_native_genera=len(_by_genus(set(q.loc[q.origin_status.eq("native"),"accepted_species"]))),
                    expanded_code_compatible_genera=len(_by_genus(set(q.loc[q.origin_status.eq("native")|(q.origin_status.eq("unresolved")&q.accepted_species.isin(n)),"accepted_species"]))))
        out.append(slot)
    return out

def selftest():
    u="https://www.dutchcaribbeanspecies.org/linnaeus_ng/app/views/species/nsr_taxon.php?id=123"
    v=u.replace("123","456")
    row=f"Genus species\t\t{u}\t\n"
    parsed,p=parse_export(row.encode())
    assert len(parsed)==1 and parsed[0][0]=="123" and p["all_rows_valid"]
    t="Scientific name\tEnglish preferred name\tURL\n"+row+"malformed\tcell\n"+f"Other species\t\t{v}\n"
    parsed,p=parse_export(t.encode())
    assert len(parsed)==2 and p["rejected_rows"]==1 and not p["all_rows_valid"]
    q=match_plants(parsed,{"123":("Genus species",{"Genus species"}),"456":("Other species",{"Other species"})})
    assert len(q[0])==2 and q[1]==0
    r,p=parse_export((row+row.replace("Genus species","Conflicting species")).encode())
    assert not r and p["rejection_counts"]["conflicting_duplicate_id"]==2

def main(root,polygons,output):
    selftest()
    api,receipt=taxonomy()
    with sync_playwright() as p:
        b=p.chromium.launch(headless=True);results=[one(b,*x,api) for x in SLOTS];b.close()
    rs=[x[0] for x in results]
    digests=[x.get("serialized_filter_sha256") for x in rs]
    distinct=all(digests) and len(set(digests))==len(SLOTS)
    if not distinct:
        for x in rs:
            x.update(verified_positive_membership=False,complete_list=False,reason="four_distinct_filter_states_not_verified")
    positive=[z for x in results for z in x[1]] if distinct else []
    result=dict(status="DCSR_filtered_positive_candidate_verification_only",taxonomy=receipt,slots=rs,
        four_distinct_filter_states=bool(distinct),verified_positive_slots=sum(x["verified_positive_membership"] for x in rs),complete_slots=sum(x["complete_list"] for x in rs),
        protected_join=join(root,polygons,positive),new_status_promoted=0,new_traits_promoted=0,new_roster_rows=0,
        no_protected_external_queries=True,limitations="DCSR codes include arrivals/escapes and geographic scope includes bordering islets; positive candidates only, not literal native promotion or complete native flora.")
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("island_id","accepted_species","entity_ID","spatial_block","source_signature","longitude","latitude"))
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(txt+"\n")
    print("DCSR positive membership and protected candidate join receipt completed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:main(a.root,a.polygons,a.output)
    except Exception as e:raise SystemExit("DCSR verification stopped: "+type(e).__name__) from None
