"""Rebuild two original direct breeding trait candidate matrices from pinned public source.
Historical name audit used ONLY for taxonomic reconciliation, never as trait input.
Then compare source-derived states to historical source-specific candidate matrix and public resolved reference.
"""
import csv,gzip,io,json,hashlib,collections,pathlib,sys,requests,math,openpyxl
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
root=pathlib.Path("data/v2/staging/traits/bulk")
def get(url):
    r=requests.get(url,timeout=(20,120));r.raise_for_status();return r.content
def sha(b):return hashlib.sha256(b).hexdigest()
def readgz(p):return list(csv.DictReader(gzip.open(p,"rt",encoding="utf-8-sig")))
def text(s):return " ".join(str(s or "").strip().split())
def namekey(s):return text(s).casefold()
def audit(src):
    p=root/src/"name_match_audit.csv.gz"
    d=collections.defaultdict(set)
    for a in readgz(p):
        if a["match_status"]=="matched":
            assert a["name_match_method"] in ("accepted_name_exact","gbif_exact_synonym_to_accepted")
            d[namekey(a["source_scientific_name"])].add(a["accepted_species"])
    return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sha(p.read_bytes())
def historical(src):
    p=root/src/"trait_candidates.csv.gz"
    d=collections.defaultdict(set)
    for a in readgz(p):d[(a["accepted_species"],a["trait_name"])].add(a["standardized_value"])
    return d,sha(p.read_bytes())
def compare(expected,cand):
    c=collections.Counter()
    for k,v in expected.items():
        w=cand.get(k,set());c["eligible"]+=1
        if not w:c["no_candidate"]+=1
        elif w==v:c["exact"]+=1
        elif w&v:c["partial"]+=1
        else:c["disjoint"]+=1
    c["extra_keys"]=len(set(cand)-set(expected))
    return dict(c)
def parse(s):
    d={}
    for item in s.split("|"):
        t,sep,v=item.partition("=")
        if sep:
            try:d[t.strip()]=set(json.loads(v))
            except ValueError:pass
    return d
def sc(v):
    if not v:return None
    if all(x>=.8 for x in v):return "SC"
    if any(x>.2 for x in v):return "mixed_or_variable"
def af(v):
    if not v:return None
    if all(x<=.2 for x in v):return "absent"
    if all(x>=.8 for x in v):return "autonomous"
    return "mixed_or_variable"
def vals(row,cols):
    result=[]
    for k in cols:
        try:
            x=float(row[k])
            if math.isfinite(x):result.append(x)
        except (ValueError,TypeError):pass
    return result
def write(name,v):(out/name).write_text(json.dumps(v,indent=2)+"\n")
target=sys.argv[2]
if target=="raza":
    src="razanajatovo_2016_reproductive_traits";group="razanajatovo_2016";doi="10.1038/ncomms13313"
    raw=get("https://pmc-oa-opendata.s3.amazonaws.com/PMC5095580.1/ncomms13313-s2.xlsx")
    assert sha(raw)=="cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0"
    ws=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)["Razanajatovo_etal_data"]
    it=ws.values;header=next(it);rows=[dict(zip(header,r)) for r in it]
    assert len(rows)==1890
    mapping,maphash=audit(src);s=collections.defaultdict(lambda:[[],[],set()])
    for r in rows:
        n=text(r["Species"]).replace("_"," ");k=mapping.get(namekey(n))
        if not k:continue
        s[k][0]+=vals(r,["Self-compatibility_index_FS","Self-compatibility_index_SFL"])
        s[k][1]+=vals(r,["Autofertility_index_FS","Autofertility_index_SFL"])
        s[k][2].add(n)
    candidates={};numeric={}
    for k,(sv,av,names) in s.items():
        for tr,values,v in [("self_incompatibility",sv,sc(sv)),("autonomous_selfing_capacity",av,af(av))]:
            if v:candidates[(k,tr)]={v};numeric[(k,tr)]=sorted(values)
    licence="CC-BY-4.0"
elif target=="meyer":
    src="meyer_2026_reproductive_traits";group="meyer_2026";doi="10.5061/dryad.cc2fqz6hr"
    raw=get("https://raw.githubusercontent.com/elenacicada/interesting_flowers/e1f6dc237ae58234738ef4ae98d7a98e7ea37f5a/Output_Data_MS.csv")
    # Archived source pin is normalized for line endings by original acquisition.
    expected="dbc454103faa2d1677586b5b690b8ccc3e6b1a99fb39cdc0b00181703b4c6b56"
    assert expected in (sha(raw),sha(raw.replace(b"\r\n",b"\n"))),(sha(raw),sha(raw.replace(b"\r\n",b"\n")))
    rows=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))));assert len(rows)==4324
    mapping,maphash=audit(src);s=collections.defaultdict(set)
    exc={"Arcoa gonavensis","Ateleia herbert-smithii","Bauhinia macranthera","Ceratonia oreothauma"}
    for r in rows:
        n=text(r["genus_species"]);v=text(r["mating_system"]).lower();k=mapping.get(namekey(n))
        if k and n not in exc and v in ("si","sc"):s[(k,"self_incompatibility")].add(v.upper())
    candidates={k:v for k,v in s.items() if len(v)==1};numeric={};licence="CC0-1.0"
else:raise ValueError(target)
# Compare to frozen SOURCE candidate states; not used in extraction.
old,oldhash=historical(src)
comparison=compare(old,candidates)
receipt={"source":target,"doi":doi,"licence":licence,"source_sha256":sha(raw),"source_rows":len(rows),"historical_name_audit_sha256":maphash,"historical_candidate_sha256":oldhash,"candidate_keys":len(candidates),"source_candidate_comparison":comparison,"candidate_state_counts":dict(collections.Counter(t+":"+v for (_,t),vv in candidates.items() for v in vv))}
with (out/"source_candidate_matrix.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["accepted_species","trait_name","source_states","source_numeric_values","doi","source_sha256"])
    for (n,t),v in sorted(candidates.items()):w.writerow([n,t,json.dumps(sorted(v)),json.dumps(numeric.get((n,t),[])),doi,sha(raw)])
write("receipt.json",receipt)
print("SOURCE CANDIDATE REPLAY",json.dumps(receipt),flush=True)
# Public derivative separately, including source-group link only at resolved-axis level.
meta=json.loads(get("https://zenodo.org/api/records/22704973"));assert meta["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in meta["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
b=get(entry["links"].get("content") or entry["links"]["self"])
assert sha(b)=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
ref=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)))));assert len(ref)==46274
linked=collections.defaultdict(set);overlap=collections.defaultdict(set)
for r in ref:
    for t,v in parse(r["trait_composition"]).items():
        if t not in ("self_incompatibility","autonomous_selfing_capacity"):continue
        k=(r["accepted_species"],t)
        if group in r["source_groups"].lower() or doi in r["source_lineages"].lower():linked[k].update(v)
        if k in candidates:overlap[k].update(v)
receipt["public_source_linked"]=compare(linked,candidates)
receipt["public_same_species_trait_overlap"]=compare(overlap,candidates)
receipt["scope"]="Historical names from pinned audit; source-only values; no full resolved private matrix or model refit."
write("receipt.json",receipt)
print("PUBLIC COMPARISON",json.dumps(receipt),flush=True)
