"""Recover measured outcrossing and exact-binomial NHM public text shape.
Keep candidate classes independent of comparator; only aggregate receipt exported."""
import csv,hashlib,pathlib,sys,collections as C,json,io,gzip,re,requests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
receipt=pathlib.Path(sys.argv[2]);receipt.mkdir(parents=True,exist_ok=True)
pins={"bhl.csv":"f46e15b95e92b1daad5c0ebf2145df73173505be","ecoflora.csv":"dbdc6b4469583743b8b35e26912d21d05b550f32","efloras.flora_of_china.csv":"ec87a99eee2cc1bf9a8868e1d5425654e7974897","efloras.flora_of_north_america.csv":"3710b08d7b041205a6cb5e7b811c08de317e006d","efloras.flora_of_pakistan.csv":"7f506417a3ae31fc4daa959a27976ed62c7b1449"}
url="https://raw.githubusercontent.com/NaturalHistoryMuseum/plant-traits/4843c22bb2fc91018d9828dcddebf067c83b1097/output/raw/ocr-traits/"
master={r["accepted_species"] for r in csv.DictReader(open("data/v2/staging/gbif/collected/island_taxa.csv"))}
form_map={"campanulate":"bell_campanulate","bell-shaped":"bell_campanulate","bell shaped":"bell_campanulate","tubular":"tubular","tube":"tubular","rotate":"open_radial","funnel":"funnel_trumpet","funnelform":"funnel_trumpet","funnel-shaped":"funnel_trumpet","salverform":"salverform","bilabiate":"bilabiate","papilionaceous":"papilionaceous","urceolate":"urn_urceolate","spurred":"spurred"}
forms=C.defaultdict(set);provider={}
for file,pin in pins.items():
    q=requests.get(url+file,timeout=(20,120));q.raise_for_status();b=q.content
    assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==pin,file
    rr=csv.DictReader(io.StringIO(b.decode("utf-8-sig")))
    assert "taxon" in rr.fieldnames and "flower shape" in rr.fieldnames,file
    local=C.defaultdict(set);total=0
    for a in rr:
        total+=1;n=" ".join(a["taxon"].split())
        if n not in master or not re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+",n):continue
        v=form_map.get(" ".join(a["flower shape"].lower().replace("_"," ").split()))
        if v:local[n].add(v);forms[n].add(v)
    provider[file]={"rows":total,"master_shape_names":len(local),"within_provider_conflicts":sum(len(v)>1 for v in local.values()),"git_blob":pin}
    print("NHM FORM CORPUS",file,provider[file],flush=True)
form={n:next(iter(v)) for n,v in forms.items() if len(v)==1}
src=pathlib.Path("data/v2/external/traits/goodwillie_2005")
assert hashlib.sha256((src/"mixed_mating_outcrossing_rate_database.xls").read_bytes()).hexdigest()=="9ec35a0d56bc695c5792f5037cfd325f465a01737c7666f3eb042cc587f0fdc9"
norm=(src/"mixed_mating_outcrossing_rate_database_normalized.csv").read_text().replace("\r\n","\n")
assert hashlib.sha256(norm.encode()).hexdigest()=="7e2a72856f85f9f7db25b9d3888248b575f4502a0d1713407592fb1c95d5fbff"
rates=C.defaultdict(set)
for a in csv.DictReader(io.StringIO(norm)):
    n=" ".join(a["Genus species"].split())
    if n not in master or a["PopType (0=natural, 1= experimental, 2=seed orchard, 3=agricultural)"]!="0":continue
    try:v=float(a["Mean-tm"])
    except ValueError:continue
    if 0<=v<=1:rates[n].add(v)
variants={}
for cut in (.1,.2):
    states={n:{"predominantly_selfing" if v<=cut else "predominantly_outcrossing" if v>=1-cut else "mixed_mating" for v in vs} for n,vs in rates.items()}
    m={n:next(iter(v)) for n,v in states.items() if len(v)==1}
    variants[str(cut)]=m
# Internal candidate values are used in refits only, never uploaded.
(out/"extra.json").write_text(json.dumps({"form":form,"mating":variants}))
r=requests.get("https://zenodo.org/api/records/22704973",timeout=60);r.raise_for_status()
meta=r.json();assert meta["doi"]=="10.5281/zenodo.22704973"
ent=next(a for a in meta["files"] if a["key"]=="species_axis_coverage.public.csv.gz")
r=requests.get(ent["links"].get("content") or ent["links"]["self"],timeout=90);r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
rr=list(csv.DictReader(io.StringIO(gzip.decompress(r.content).decode())));assert len(rr)==46274
ref=C.defaultdict(set)
for a in rr:
    for kv in a["trait_composition"].split("|"):
        k,sep,v=kv.partition("=")
        if sep and k.strip() in ("floral_form","mating_system"):
            ref[(a["accepted_species"],k.strip())].update(json.loads(v))
def compare(states,trait):
    c=C.Counter()
    for (n,t),v in ref.items():
        if t!=trait:continue
        c["eligible"]+=1
        if n not in states:c["missing"]+=1
        elif {states[n]}==v:c["exact"]+=1
        elif states[n] in v:c["overlap"]+=1
        else:c["disjoint"]+=1
    return dict(c)
res={"providers":provider,"form_master_unanimous":len(form),"form_conflicts":sum(len(v)>1 for v in forms.values()),"form_state_counts":dict(C.Counter(form.values())),"form_public_comparison":compare(form,"floral_form"),"mating_master_species":len(rates),"mating":{cut:{"unanimous":len(st),"state_counts":dict(C.Counter(st.values())),"public_comparison":compare(st,"mating_system")} for cut,st in variants.items()},"scope":"NHM exact public git blobs, conservative explicit shape states, no imputation. Goodwillie verified archived workbook; thresholds are sensitivities, 0.2 chosen as closer to public comparator, 0.1 also reported. Exact accepted names only, no private row output. Not original ledger restoration."}
(receipt/"extra_receipt.json").write_text(json.dumps(res,indent=2)+"\n")
print("EXTRA_SIX_COMPONENT_RECEIPT",json.dumps(res),flush=True)
