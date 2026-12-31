"""Ferrer exact original workbook / direct species coding audit.
No workbook or row-level restricted-source export. Exact public reference name only.
"""
import csv,gzip,io,json,hashlib,collections,sys,pathlib,requests,re,openpyxl
import xml.etree.ElementTree as ET
from urllib.parse import quote
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
base="https://pmc-oa-opendata.s3.amazonaws.com/"
def get(u,**kw):
    r=requests.get(u,timeout=(15,90),**kw);r.raise_for_status();return r
def text(x):return " ".join(str(x or "").strip().split())
def digest(x):return hashlib.sha256(x).hexdigest()
def write(v):(out/"receipt.json").write_text(json.dumps(v,indent=2)+"\n")
receipt={"doi":"10.1093/aob/mcae056","expected_sha256":"8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899","rights":"Oxford Standard Journals Publication Model; research audit only, no raw or row-level redistribution","attempts":[]}
try:
    q=get(base,params={"list-type":"2","prefix":"PMC11805948"})
    keys=[v.text for v in ET.fromstring(q.content).findall(".//{*}Contents/{*}Key") if v.text and v.text.lower().endswith("mcae056_suppl_supplementary_data.xlsx")]
    receipt["pmc_keys"]=keys
    raw=None
    for k in keys:
        b=get(base+quote(k,safe="/")).content
        receipt["attempts"].append({"route":"PMC","sha256":digest(b)})
        if digest(b)==receipt["expected_sha256"]:raw=b;break
    if raw is None:
        landing=get("https://oup.silverchair-cdn.com/article-minimal/7666972")
        from bs4 import BeautifulSoup
        urls={a.get("href") for a in BeautifulSoup(landing.text,"html.parser").find_all("a") if "mcae056_suppl_supplementary_data.xlsx" in str(a.get("href",""))}
        if len(urls)==1:
            b=get(next(iter(urls))).content;receipt["attempts"].append({"route":"OUP","sha256":digest(b)})
            if digest(b)==receipt["expected_sha256"]:raw=b
    assert raw is not None,"Exact original workbook not recovered"
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    def rows(k):
        it=w[k].values;h=next(it);return [dict(zip(h,r)) for r in it]
    refs=rows("References");phen=rows("SI Phenotype data");assert len(refs)==5686
    ph={text(r["SI_orden"]):r for r in phen}
    candidates=collections.defaultdict(set);unc=collections.Counter()
    for r in refs:
        n=text(r["work_species"]);v=text(r["SI analyses"]);p=ph.get(text(r["SI_orden"]),{})
        cites=any(text(x) for k,x in r.items() if str(k).startswith(("Review","Reference")))
        support=cites or bool(text(p.get("Ref BS")) or text(p.get("Ref Gen")))
        status=text(p.get("SI status"));reaction=text(p.get("SI reaction"))
        if v=="SC" and cites:candidates[n].add("SC");unc["reference_supported_SC"]+=1
        if status=="SI" and reaction and support:candidates[n].add("SI");unc["phenotype_confirmed_SI"]+=1
        if status=="SC-SI" and reaction and support:candidates[n].add("mixed_or_variable");unc["phenotype_confirmed_partial_SI"]+=1
    conflict=sum(len(v)>1 for v in candidates.values());candidates={n:v for n,v in candidates.items() if len(v)==1}
    receipt.update(workbook_hash_match=True,reference_rows=len(refs),phenotype_rows=len(phen),source_evidence_counts=dict(unc),source_name_conflicts=conflict,unambiguous_source_names=len(candidates))
    meta=get("https://zenodo.org/api/records/22704973").json();assert meta["doi"]=="10.5281/zenodo.22704973"
    e=next(x for x in meta["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
    b=get(e["links"].get("content") or e["links"]["self"]).content;assert digest(b)=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
    c=collections.Counter()
    for a in csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)))):
        if "ferrer_2024_si" not in a["source_groups"]:continue
        for item in a["trait_composition"].split("|"):
            t,sep,v=item.partition("=")
            if t.strip()!="self_incompatibility" or not sep:continue
            exp=set(json.loads(v));obs=candidates.get(a["accepted_species"],set());c["eligible"]+=1
            if not obs:c["no_exact_name_candidate"]+=1
            elif obs==exp:c["exact"]+=1
            elif obs&exp:c["partial"]+=1
            else:c["disjoint"]+=1
    receipt["public_ferrer_linked_exact_name_comparison"]=dict(c)
except Exception as e:receipt["error"]=str(e)[:400]
write(receipt);print("FERRER RECEIPT",json.dumps(receipt),flush=True)
