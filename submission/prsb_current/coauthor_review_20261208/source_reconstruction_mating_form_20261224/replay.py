"""Prioritize original source lineage for SC/AF/depth, retrieve public supplements.
No private ledger; no copying reference trait values into source candidates.
"""
import csv,gzip,io,json,hashlib,requests,collections,pathlib,sys,zipfile,re
from urllib.parse import quote
import xml.etree.ElementTree as ET

out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
TARGET=("mating_system","floral_form","flower_primary_color")
def get(url,**kw):
    return requests.get(url,timeout=(15,90),**kw)
def write(n,v):(out/n).write_text(json.dumps(v,indent=2,ensure_ascii=True)+"\n")
ref=get("https://zenodo.org/api/records/22704973");ref.raise_for_status();ref=ref.json()
assert ref["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in ref["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
r=get(entry["links"].get("content") or entry["links"]["self"]);r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
rows=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(r.content)))))
assert len(rows)==46274
def parse(s):
    result={}
    for item in s.split("|"):
        t,sep,v=item.partition("=")
        if sep:
            try:result[t.strip()]=json.loads(v)
            except ValueError:pass
    return result
inv={}
for t in TARGET:
    sel=[a for a in rows if t in parse(a["trait_composition"])]
    g=collections.Counter();doi=collections.Counter();states=collections.Counter();tokens=collections.Counter()
    for a in sel:
        g[a["source_groups"]]+=1
        states[json.dumps(parse(a["trait_composition"])[t],sort_keys=True)]+=1
        for d in set(re.findall(r"10\.\d{4,9}/[a-z0-9._;()/:-]+",a["source_lineages"].lower())):doi[d.rstrip(".,;")]+=1
        for x in re.split(r"[|;]",a["source_lineages"]):
            if x.strip():tokens[re.split(r"[:/]",x.strip(),maxsplit=1)[0]]+=1
    inv[t]={"public_reference_rows":len(sel),"source_group_combinations":dict(g.most_common()),"lineage_doi_counts":dict(doi.most_common()),"lineage_prefix_counts":dict(tokens.most_common()),"state_sets":dict(states)}
write("priority_inventory.json",inv)
print("PRIORITY INVENTORY",json.dumps({t:{"rows":v["public_reference_rows"],"groups":list(v["source_group_combinations"].items())[:15],"states":v["state_sets"]} for t,v in inv.items()}),flush=True)

# Historical public workbook, independently fetched when available. No source trait
# values copied from comparator. Class cutoffs are sensitivity definitions, not
# a claimed reproduction of the original expert coding.
from bs4 import BeautifulSoup
from urllib.parse import quote
import time
reference=collections.defaultdict(set)
for a in rows:
    for t,v in parse(a["trait_composition"]).items():
        if t in TARGET and isinstance(v,list):
            reference[(a["accepted_species"],t)].update(v)
def compare(pred,t,keys=None):
    keys=set(keys) if keys is not None else {k for k in reference if k[1]==t}
    c=collections.Counter()
    for k in keys:
        c["eligible"]+=1
        p=pred.get(k,set());v=reference[k]
        c["no_candidate" if not p else "exact" if p==v else "overlap" if p&v else "disjoint"]+=1
    return dict(c)
src=pathlib.Path("data/v2/external/traits/goodwillie_2005")
digest="9ec35a0d56bc695c5792f5037cfd325f465a01737c7666f3eb042cc587f0fdc9"
assert hashlib.sha256((src/"mixed_mating_outcrossing_rate_database.xls").read_bytes()).hexdigest()==digest
norm=(src/"mixed_mating_outcrossing_rate_database_normalized.csv").read_text().replace("\r\n","\n")
assert hashlib.sha256(norm.encode()).hexdigest()=="7e2a72856f85f9f7db25b9d3888248b575f4502a0d1713407592fb1c95d5fbff"
rr=list(csv.DictReader(io.StringIO(norm)));assert len(rr)==469
g={"doi":"10.5061/dryad.292q34fp","source_rows":len(rr),"committed_workbook_verified":True,"live_exact":False,"attempts":[]}
try:
    q=get("https://datadryad.org/api/v2/files/27237/download")
    d=hashlib.sha256(q.content).hexdigest()
    g["attempts"].append({"status":q.status_code,"sha256":d,"bytes":len(q.content)})
    g["live_exact"]=q.status_code==200 and d==digest
except Exception as e:g["attempts"].append({"error":str(e)[:250]})
rates=collections.defaultdict(list)
for a in rr:
    if a["PopType (0=natural, 1= experimental, 2=seed orchard, 3=agricultural)"]!="0":continue
    n=" ".join(a["Genus species"].split())
    try:v=float(a["Mean-tm"])
    except ValueError:continue
    if not 0<=v<=1:continue
    rates[n].append(v)
g["natural_population_species"]=len(rates)
g["natural_population_rows"]=sum(map(len,rates.values()))
g["thresholds"]={}
for cut in (0.1,0.2):
    pred={};conflicts=0
    for n,vs in rates.items():
        states={"predominantly_selfing" if v<=cut else "predominantly_outcrossing" if v>=1-cut else "mixed_mating" for v in vs}
        if len(states)==1:pred[(n,"mating_system")]=states
        else:conflicts+=1
    g["thresholds"][str(cut)]={"unanimous_species":len(pred),"within_species_discordance":conflicts,"among_public_overlap":compare(pred,"mating_system",set(pred)&set(reference)),"all_public":compare(pred,"mating_system")}
write("goodwillie_receipt.json",g)
print("GOODWILLIE RECEIPT",json.dumps(g),flush=True)
# Pladias: bounded, deterministic original-source diagnostic only. No raw
# feature text or restricted species-wise values distributed. The comparator
# chooses an eligible name set, never sets a source state.
linked=collections.defaultdict(set)
for a in rows:
    if "pladias" not in (a["source_groups"]+" "+a["source_lineages"]).lower():continue
    for t in ("mating_system","floral_form"):
        k=(a["accepted_species"],t)
        if k in reference:linked[t].add(k)
order=lambda k:hashlib.sha256(("mating-form-20261224|"+k[0]).encode()).hexdigest()
sample={t:set(sorted(ks,key=order)[:40]) for t,ks in linked.items()}
names=sorted({k[0] for ks in sample.values() for k in ks})
pred={};status=collections.Counter();labels=collections.Counter()
form={"tubular":"tubular","filiform":"tubular","funnel-shaped":"funnel_trumpet","rotate":"open_radial","campanulate":"bell_campanulate","bilabiate":"bilabiate","personate":"bilabiate","hypocrateriform":"salverform","urceolate":"urn_urceolate","ligulate":"other_described","special type":"other_described"}
def norm_states(label,raw):
    vs={x.strip().casefold() for x in raw.split(",") if x.strip()}
    if label=="Shape of the sympetalous corolla or syntepalous perianth":
        return "floral_form",{form[x] for x in vs if x in form} if vs<=set(form) else set()
    if label!="Generative reproduction type":return "",set()
    if any("apomixis" in x or x=="sterility" for x in vs):return "mating_system",set()
    allo=bool(vs&{"allogamy","allogamy self-incompatibility","facultative allogamy"})
    auto=bool(vs&{"autogamy","facultative autogamy"})
    if "mixed mating" in vs or (allo and auto):v="mixed_mating"
    elif "facultative autogamy" in vs:v="predominantly_selfing"
    elif "autogamy" in vs:v="obligate_selfing"
    elif allo:v="predominantly_outcrossing"
    else:return "mating_system",set()
    return "mating_system",{v}
for n in names:
    try:
        q=requests.get("https://pladias.cz/en/taxon/data/"+quote(n,safe=""),timeout=(7,12),headers={"User-Agent":"island-trait-source-package/1.0 (+https://github.com/zuizui0223/island)"})
        status[str(q.status_code)]+=1
        if q.status_code in (403,429):status["stopped_at_provider_limit"]+=1;break
        if q.status_code!=200:continue
        soup=BeautifulSoup(q.text,"html.parser")
        h=soup.select_one("div.container.content h1")
        if h is None or " ".join(h.get_text(" ",strip=True).split())!=n:status["identity_unverified"]+=1;continue
        status["exact_identity"]+=1
        for item in soup.select("li.featureDetail"):
            d=item.find("div",recursive=False)
            if not d:continue
            l=d.select_one("span.font-italic");v=d.find("b")
            if not l or not v:continue
            label=" ".join(l.get_text(" ",strip=True).split())
            t,states=norm_states(label," ".join(v.get_text(" ",strip=True).split()))
            if t:labels[t]+=1
            if states and (n,t) in sample.get(t,set()):pred.setdefault((n,t),set()).update(states)
    except requests.RequestException:status["network_error"]+=1
    finally:time.sleep(1)
p={"scope":"bounded 40 keys per trait; public axis-lineage membership not proven trait-specific attribution; no restricted row output","usage_terms":"https://pladias.cz/en/download/features","contact_before_publication":True,"eligible_by_trait":{t:len(ks) for t,ks in linked.items()},"sample_by_trait":{t:len(ks) for t,ks in sample.items()},"unique_names":len(names),"http":dict(status),"feature_labels":dict(labels),"comparison":{t:compare(pred,t,ks) for t,ks in sample.items()}}
write("pladias_receipt.json",p)
print("PLADIAS RECEIPT",json.dumps(p),flush=True)
