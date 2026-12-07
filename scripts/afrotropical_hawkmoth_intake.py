"""Bounded public-source intake for an eventual own-flora bridge; not a retention test."""
import csv
import hashlib
from html.parser import HTMLParser
import io
import json
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote, urljoin

import requests

OUT = Path("hawkmoth_intake")
DOI = "doi:10.5061/dryad.m37pvmdg3"
DRYAD = "https://datadryad.org"
AFRO = "https://ipt.biodiversity.be/archive.do?r=afromoths"
TARGET = "Proboscis_CM_NEW_outgroups_coded_newnames.csv"
ISLAND_COUNTRIES = {"MG", "KM", "MU", "SC", "RE", "YT", "ST", "CV"}
NAMES = {"madagascar":"MG", "comoros":"KM", "mauritius":"MU", "seychelles":"SC",
         "reunion":"RE", "réunion":"RE", "mayotte":"YT", "sao tome and principe":"ST",
         "são tomé and príncipe":"ST", "cabo verde":"CV", "cape verde":"CV"}
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "island-hawkmoth-source-audit/1.0 (scientific reproducibility)"
def sha(b):
    return hashlib.sha256(b).hexdigest()

def get(url, limit=40_000_000):
    with SESSION.get(url, timeout=(20, 90), stream=True) as r:
        r.raise_for_status()
        chunks = bytearray()
        for part in r.iter_content(65536):
            chunks.extend(part)
            if len(chunks)>limit:
                raise ValueError("bounded download size exceeded")
        return bytes(chunks)

def data_json(url):
    return json.loads(get(url, 5_000_000))

def binomial(s):
    s = s.replace("_"," ").strip()
    p = s.split()
    if len(p)<2 or not re.fullmatch(r"[A-Z][a-z]+",p[0]) or not re.fullmatch(r"[a-z][a-z-]+",p[1]):
        return None
    if p[1] in {"sp","spp","cf","aff"}:
        return None
    return " ".join(p[:2])

def norm(s):
    return re.sub(r"[^a-z0-9]","",str(s).lower())

def length_rows(raw):
    table=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    columns=table.fieldnames or []
    names=[c for c in columns if norm(c) in {"tipnames","tipname","taxon","taxa","species","name","scientificname"}]
    vals=[c for c in columns if norm(c) in {"length","lengthmm","proboscis","proboscislength","proboscislengthmm","proboscismm"}]
    if len(names)!=1 or len(vals)!=1:
        return {}, {"columns":columns,"status":"schema_review_required"}
    groups=defaultdict(list)
    counts=Counter()
    for row in table:
        counts["rows"]+=1
        # Reject non-binomial tips: subspecies, replicate tip labels or unknown suffixes require review.
        name=binomial(row[names[0]])
        if not name or len(row[names[0]].replace("_"," ").split())!=2:
            counts["ambiguous_tip"]+=1
            continue
        try:
            v=float(row[vals[0]])
        except (ValueError,TypeError):
            counts["missing_or_non_numeric"]+=1
            continue
        if not 0<=v<=500:
            counts["out_of_range"]+=1
            continue
        groups[name].append(v)
    result={n:v[0] for n,v in groups.items() if len(set(v))==1}
    counts["conflicting_names"]=sum(len(set(v))>1 for v in groups.values())
    counts["unique_unambiguous_species"]=len(result)
    return result, {"columns":columns,"status":"parsed","counts":dict(counts),"unit":"mm per Dryad README; do not infer from filename"}

def dryad():
    base=f"{DRYAD}/api/v2/datasets/{quote(DOI,safe='')}"
    meta=data_json(base)
    versions=data_json(base+"/versions")
    v=versions.get("_embedded",{}).get("stash:versions",[])
    if not v:
        raise ValueError("version list unavailable")
    # Source page shows a single 12 February 2026 deposit. Fail closed if not uniquely identifiable.
    cand=[x for x in v if str(x.get("publicationDate","")).startswith("2026-02-12")]
    if len(cand)!=1:
        return {}, {"status":"version_review_required","versions":[{k:x.get(k) for k in ("versionNumber","publicationDate","id")} for x in v]}
    version=cand[0]
    link=version.get("_links",{}).get("stash:files",{}).get("href")
    if not link:
        link=f"/api/v2/versions/{version['id']}/files"
    listing=data_json(urljoin(DRYAD,link))
    files=listing.get("_embedded",{}).get("stash:files",[])
    hits=[x for x in files if Path(x.get("path","")).name==TARGET]
    if len(hits)!=1:
        return {}, {"status":"file_review_required","files":[x.get("path") for x in files]}
    f=hits[0]
    download=f.get("_links",{}).get("stash:download",{}).get("href")
    if not download:
        raise ValueError("file download link unavailable")
    try:
        raw=get(urljoin(DRYAD,download),1_000_000)
        route='api'
    except requests.HTTPError as exc:
        if exc.response.status_code not in {401,403}: raise
        page=get(DRYAD+'/dataset/'+quote(DOI,safe=':'),3_000_000)
        class Links(HTMLParser):
            def __init__(self):
                super().__init__(); self.hrefs=[]
            def handle_starttag(self,tag,attrs):
                if tag=='a': self.hrefs.extend(v for k,v in attrs if k=='href' and v)
        parser=Links(); parser.feed(page.decode('utf-8',errors='replace'))
        file_id=download.rstrip('/').split('/')[-2]
        exact={urljoin(DRYAD,h) for h in parser.hrefs if h.rstrip('/').endswith('/file_stream/'+file_id)}
        exact={u for u in exact if u.startswith(DRYAD+'/stash/downloads/') or u.startswith(DRYAD+'/downloads/')}
        if len(exact)!=1:
            return {},{'status':'public_download_link_not_confirmed','file_id':file_id,'file':TARGET,'version_id':version.get('id')}
        raw=get(exact.pop(),1_000_000)
        route='publisher_public_file_link'
    traits, report=length_rows(raw)
    report['download_route']=route
    report.update({"doi":DOI,"dataset_title":meta.get("title"),"version_id":version.get("id"),
                   "version_number":version.get("versionNumber"),"published":version.get("publicationDate"),
                   "file":TARGET,"sha256":sha(raw),"bytes":len(raw)})
    return traits,report

def local(tag):
    return tag.rsplit("}",1)[-1]

def archive_rows(z, node):
    locations=[n.text for n in node.iter() if local(n.tag)=="location"]
    if len(locations)!=1 or locations[0] not in z.namelist():
        raise ValueError("unsupported DwCA location")
    fields={int(x.attrib["index"]):x.attrib["term"].rsplit("/",1)[-1]
            for x in node if local(x.tag)=="field" and "index" in x.attrib}
    idnodes=[x for x in node if local(x.tag) in {"id","coreid"}]
    if len(idnodes)!=1:
        raise ValueError("missing unique archive ID")
    ix=int(idnodes[0].attrib["index"])
    delimiter=node.attrib.get("fieldsTerminatedBy",r"\t").replace(r"\t","\t")
    enc=node.attrib.get("encoding","UTF-8")
    quotechar=node.attrib.get("fieldsEnclosedBy","")
    opts={"delimiter":delimiter}
    if quotechar:
        opts["quotechar"]=quotechar
    else:
        opts["quoting"]=csv.QUOTE_NONE
    def gen():
        with z.open(locations[0]) as f:
            reader=csv.reader(io.TextIOWrapper(f,encoding=enc,newline=""),**opts)
            for _ in range(int(node.attrib.get("ignoreHeaderLines","0"))):
                next(reader)
            for row in reader:
                if ix>=len(row): continue
                yield row[ix],{key:row[i] if i<len(row) else "" for i,key in fields.items()}
    return sorted(set(fields.values())),gen()

def country(row):
    c=row.get("countryCode","").strip().upper()
    if c in ISLAND_COUNTRIES:
        return c
    return NAMES.get(row.get("country","").strip().lower()) or NAMES.get(row.get("locality","").strip().lower())

def afro():
    raw=get(AFRO)
    if sha(raw)!='93fd95b319b5bfb9270654739ec99d8f3ae98e925712a7d292b9b67e00bb046f':
        return {},{'status':'archive_changed_review_required','sha256':sha(raw),'bytes':len(raw)}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        if z.testzip() is not None:
            raise ValueError("archive CRC failure")
        meta=ET.fromstring(z.read("meta.xml"))
        nodes=[n for n in meta if local(n.tag) in {"core","extension"}]
        report={"sha256":sha(raw),"bytes":len(raw),"source":AFRO,"tables":[]}
        accepted={}
        core=[n for n in nodes if local(n.tag)=="core"]
        if len(core)!=1:
            raise ValueError("expected one DwCA core")
        cols,rows=archive_rows(z,core[0])
        report["tables"].append({"type":core[0].attrib.get("rowType"),"columns":cols})
        required={"taxonID","parentNameUsageID","taxonRank","scientificName","taxonomicStatus"}
        if not required.issubset(cols):
            report["status"]="taxon_schema_review_required"
            return {},report
        by_id={}
        keyed=[]
        for key,row in rows:
            tid=row["taxonID"].strip()
            if tid in by_id: raise ValueError("non-unique taxonID")
            by_id[tid]=row
            keyed.append((key,row))
        def is_sphingid(row):
            seen=set()
            while row:
                tid=row["taxonID"].strip()
                if tid in seen: return False
                seen.add(tid)
                if row["taxonRank"].strip().casefold()=="family":
                    return row["scientificName"].split()[0].casefold()=="sphingidae"
                row=by_id.get(row["parentNameUsageID"].strip())
            return False
        statuses=Counter()
        for key,row in keyed:
            if row["taxonRank"].strip().casefold()=="species" and is_sphingid(row):
                statuses[row["taxonomicStatus"].strip().casefold()]+=1
                if row["taxonomicStatus"].strip().casefold()=="accepted":
                    name=binomial(row["scientificName"])
                    if name: accepted[key]=name
        report["sphingid_taxonomic_status_counts"]=dict(statuses)
        report["accepted_sphingid_species"]=len(set(accepted.values()))
        incidence=defaultdict(set)
        statuses=Counter()
        distributions=0
        unspecified_incidence=defaultdict(set)
        for n in nodes:
            if local(n.tag)!="extension": continue
            cols,rows=archive_rows(z,n)
            report["tables"].append({"type":n.attrib.get("rowType"),"columns":cols})
            if not n.attrib.get("rowType","").lower().endswith("distribution"):
                continue
            distributions+=1
            for key,row in rows:
                if key not in accepted: continue
                statuses[(row.get("occurrenceStatus","").strip().lower() or "unspecified",row.get("establishmentMeans","").strip().lower() or "unspecified")]+=1
                c=country(row)
                if not c: continue
                status=row.get("occurrenceStatus","").strip().lower()
                if status=="present": incidence[c].add(accepted[key])
                elif not status: unspecified_incidence[c].add(accepted[key])
        report["distribution_tables"]=distributions
        report["country_unspecified_status_species_counts"]={c:len(v) for c,v in sorted(unspecified_incidence.items())}
        report["country_explicit_present_species_counts"]={c:len(v) for c,v in sorted(incidence.items())}
        report["status_counts"]=[{"occurrence":a,"establishment":b,"rows":n} for (a,b),n in sorted(statuses.items())]
        report["status"]="parsed_positive_country_records" if incidence else "distribution_support_unavailable"
        return incidence,report

def compare(incidence,traits):
    # Descriptive support only. Countries/archipelagos are not individual islands.
    return [{"country_or_archipelago_code":c,"recorded_accepted_species":len(s),
             "measured_species":len(s & traits.keys()),"coverage":len(s & traits.keys())/len(s)}
            for c,s in sorted(incidence.items()) if s]

def test():
    t,r=length_rows(b"Tip Names,Length\nAgrius_convolvuli,50\nAgrius_convolvuli,50\nAcherontia_atropos,10\nAcherontia_atropos,20\nGenus_sp,1\n")
    assert t=={"Agrius convolvuli":50}
    assert r["counts"]["conflicting_names"]==1
    assert compare({"MG":{"Agrius convolvuli","Other species"}},t)[0]["coverage"]==.5
    assert country({"countryCode":"MG"})=="MG"
    assert country({"locality":"Mauritius"})=="MU"
    assert country({"locality":"Indian Ocean"}) is None
    print("synthetic checks passed")

def main():
    OUT.mkdir(exist_ok=True)
    report={"scope":"source support only, no biological slope or inference",
            "future_owner":"island only for mixed own-flora bridge; external-only evidence belongs to fd"}
    traits,incidence={},{}
    for key,func in [("dryad",dryad),("afromoths",afro)]:
        try:
            data,receipt=func()
            report[key]=receipt
            if key=="dryad": traits=data
            else: incidence=data
        except Exception as e:
            report[key]={"status":"blocked","exception":type(e).__name__,"message":str(e)[:300]}
    report["country_support"]=compare(incidence,traits)
    report["next_gate"]="Review exact source schema, versions and rights; independently establish native/source-matched island geography and checklist coverage before any fit."
    (OUT/"receipt.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    if "--self-test" in sys.argv: test()
    else: main()
