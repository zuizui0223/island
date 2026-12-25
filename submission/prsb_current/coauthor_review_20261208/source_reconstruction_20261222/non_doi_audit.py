"""BHL CC0 bulk metadata join, and bounded provider access checks; no page OCR or text export."""
import argparse,collections,csv,io,json,re,tempfile,zipfile
from pathlib import Path
from audit import NOW,HERE,fetch_file,write
import requests
from urllib.parse import urlsplit
def unique_rows(z,table,field,keys,cols):
    ns=[n for n in z.namelist() if n.rsplit("/",1)[-1].lower()==table.lower()+".txt"]
    if len(ns)!=1:raise ValueError(f"missing/ambiguous {table}")
    result={}
    with z.open(ns[0]) as f,io.TextIOWrapper(f,encoding="utf-8-sig",errors="replace",newline="") as h:
        rr=csv.DictReader(h,delimiter="\t")
        if field not in (rr.fieldnames or []):raise ValueError(f"schema mismatch {table}")
        for r in rr:
            if r[field] in keys: result[r[field]]={k:r.get(k,"") for k in cols}
    return result
def bhl(out):
    with (HERE/"bhl_public_page_ids.tsv").open() as f: pages={x["page_id"] for x in csv.DictReader(f,delimiter="\t")}
    assert len(pages)==18581
    s={"n_requested":len(pages),"source_url":"https://www.biodiversitylibrary.org/data/TSV/data.zip","retrieval_utc":NOW,"metadata_license":"CC0","historical_page_text_reconstructed":False}
    with tempfile.TemporaryDirectory() as d:
        fp=Path(d)/"data.zip"
        s["download"]=fetch_file(s["source_url"],fp,4_500_000_000)
        write(out/"bhl_summary.json",s)
        if s["download"]["status"]!="downloaded":
            print("BHL SUMMARY",json.dumps(s),flush=True);return
        try:
            with zipfile.ZipFile(fp) as z:
                p=unique_rows(z,"Page","PageID",pages,["ItemID","SequenceOrder","Year","Volume","Issue","PagePrefix","PageNumber"])
                items=unique_rows(z,"Item","ItemID",{v["ItemID"] for v in p.values()},["TitleID","VolumeInfo","Year","InstitutionName","CopyrightStatus","RightsStatement","LicenseType","RightsHolder"])
                titles=unique_rows(z,"Title","TitleID",{v["TitleID"] for v in items.values()},["FullTitle","PublicationDetails","StartYear","EndYear","TL2Author","TitleURL"])
            fields=["page_id","item_id","title_id","page_number","page_year","volume","issue","full_title","publication_details","start_year","end_year","author","institution","copyright_status","license_type","rights_statement","rights_holder","title_url","match_status"]
            counts=collections.Counter()
            with (out/"bhl_page_bibliography.tsv").open("w") as f:
                w=csv.DictWriter(f,fieldnames=fields,delimiter="\t");w.writeheader()
                for pid in sorted(pages,key=int):
                    x=p.get(pid,{});i=items.get(x.get("ItemID"),{});t=titles.get(i.get("TitleID"),{});status="page_item_title_matched" if x and i and t else "incomplete_match";counts[status]+=1
                    w.writerow(dict(page_id=pid,item_id=x.get("ItemID"),title_id=i.get("TitleID"),page_number=x.get("PageNumber"),page_year=x.get("Year"),volume=x.get("Volume") or i.get("VolumeInfo"),issue=x.get("Issue"),full_title=t.get("FullTitle"),publication_details=t.get("PublicationDetails"),start_year=t.get("StartYear"),end_year=t.get("EndYear"),author=t.get("TL2Author"),institution=i.get("InstitutionName"),copyright_status=i.get("CopyrightStatus"),license_type=i.get("LicenseType"),rights_statement=i.get("RightsStatement"),rights_holder=i.get("RightsHolder"),title_url=t.get("TitleURL"),match_status=status))
            s.update(page_matched=len(p),unique_items=len(items),unique_titles=len(titles),match_counts=counts,item_copyright_status_counts=collections.Counter(v["CopyrightStatus"] or "missing" for v in items.values()),item_license_counts=collections.Counter(v["LicenseType"] or "missing" for v in items.values()))
        except (OSError,ValueError,zipfile.BadZipFile,csv.Error) as e:s["parse_error"]=type(e).__name__+":"+str(e)[:160]
    write(out/"bhl_summary.json",s);print("BHL SUMMARY",json.dumps(s),flush=True)
def providers(out):
    with (HERE/"non_doi_group_inventory.tsv").open() as f: inventory=list(csv.DictReader(f,delimiter="\t"))
    # Host names only, no source row or species paths; bounded one HEAD per provider.
    def one(r):
        url="https://"+r["group"][4:]+"/";ans={"host":r["group"][4:],"url":url,"status":"unresolved","unique_source_tokens":int(r["unique_tokens"]),"historical_version_verified":False,"use_permission":"not_established"}
        # Do not connect to unknown IP, private network or arbitrary path.
        h=ans["host"]
        if not re.fullmatch(r"[a-z][a-z0-9.-]+\.[a-z]{2,}",h):return ans
        try:
            # No follow redirects to an unreviewed host.
            with requests.head(url,headers={"User-Agent":"island-source-bibliography-audit/1.0"},timeout=(8,12),allow_redirects=False) as q:
                ans.update(status="http_"+str(q.status_code),last_modified=q.headers.get("Last-Modified"),content_type=q.headers.get("Content-Type"))
        except requests.RequestException as e:ans["status"]=type(e).__name__
        return ans
    from audit import many
    rows=many([r for r in inventory if r["group"].startswith("url:")],one,3)
    write(out/"provider_host_access.json",rows)
    with (HERE/"efloras_public_treatment_ids.tsv").open() as f:
        floras=collections.Counter(x["flora_id"] for x in csv.DictReader(f,delimiter="\t"))
    s={"provider_groups":len(inventory),"host_probes":len(rows),"host_http_responses":sum(x["status"].startswith("http_") for x in rows),"efloras_public_treatment_ids":sum(floras.values()),"efloras_flora_ids":dict(floras),"efloras_text_or_version_verified":False,"full_non_doi_bibliography_verified":False}
    write(out/"non_doi_summary.json",s);print("NON DOI SUMMARY",json.dumps(s),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("phase",choices=["bhl","providers"]);p.add_argument("--out",required=True,type=Path);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);(bhl if a.phase=="bhl" else providers)(a.out)
