"""Integrate independent source candidates, not the final historical ledger.
Public reference used only as a name scaffold and post-extraction benchmark.
Publish aggregate receipts only; no row-level redistribution.
"""
import collections as C
import csv, gzip, hashlib, io, json, pathlib, sys, unicodedata
import requests

root=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
def digest(b): return hashlib.sha256(b).hexdigest()
def get(url):
    r=requests.get(url,timeout=(20,120));r.raise_for_status();return r.content
def rows(p): return csv.DictReader(open(p,encoding="utf-8"),delimiter="\t")
def namehash(s):return digest(" ".join(unicodedata.normalize("NFKC",s).split()).lower().encode())
traits=("self_incompatibility","autonomous_selfing_capacity","tube_depth_class","floral_symmetry")
def parse(s):
    ans={}
    for it in s.split("|"):
        k,sep,v=it.partition("=")
        if sep and k.strip() in traits:ans[k.strip()]=set(json.loads(v))
    return ans
meta=json.loads(get("https://zenodo.org/api/records/22704973"))
assert meta["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in meta["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
b=get(entry["links"].get("content") or entry["links"]["self"])
assert digest(b)=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
ref=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(b)))))
assert len(ref)==46274
expected={};quality={}
for a in ref:
    for t,s in parse(a["trait_composition"]).items():
        k=(a["accepted_species"],t)
        assert k not in expected or expected[k]==s
        expected[k]=s;quality[k]=a["quality"]
cand=C.defaultdict(lambda:C.defaultdict(set));inputs={}
for src,n,hashes in [
    ("meyer",2509,{"dbc454103faa2d1677586b5b690b8ccc3e6b1a99fb39cdc0b00181703b4c6b56"}),
    ("raza",920,{"cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0"})]:
    p=root/src/"source_candidate_matrix.tsv"; rr=list(rows(p));assert len(rr)==n
    receipt=json.loads((root/src/"receipt.json").read_text())
    assert receipt["candidate_keys"]==n
    # Meyer original acquisition normalizes CRLF; receipt has exact source replay evidence.
    assert all(a["source_sha256"]==receipt["source_sha256"] for a in rr)
    if src=="raza":assert receipt["source_sha256"] in hashes
    for a in rr:cand[(a["accepted_species"],a["trait_name"])][src].update(json.loads(a["source_states"]))
    inputs[src]={"rows":n,"matrix_sha256":digest(p.read_bytes()),"source_sha256":receipt["source_sha256"]}
p=root/"nhm"/"tube_depth_candidate_matrix.tsv";rr=list(rows(p));assert len(rr)==3148
for a in rr:cand[(a["accepted_species"],"tube_depth_class")]["nhm:"+a["bhl_lineage"]].add(a["source_class"])
inputs["nhm"]={"rows":len(rr),"matrix_sha256":digest(p.read_bytes())}
p=root/"wang"/"wang_public_candidate_matrix.tsv"
assert digest(p.read_bytes())=="7336b8bd48dcf5b396c583c294e01652579b8ca7fe8910d8a351f9447fe7f7c7"
rr=list(rows(p));assert len(rr)==21155
for a in rr:
    v=set(json.loads(a["source_candidate_states"]))
    if v:cand[(a["accepted_species_public_scaffold"],"floral_symmetry")]["wang"].update(v)
inputs["wang"]={"scaffold_rows":len(rr),"matrix_sha256":digest(p.read_bytes())}
# Extra independent Wang queries on names already identified through the other original sources.
p=root/"wang_full"/"wang_public_namehash_symmetry.tsv.gz"
pr=json.loads((p.parent/"pmc_replay.json").read_text())
assert pr["sha256"]=="c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b" and pr["hash_match"]
wang=C.defaultdict(set)
for a in csv.DictReader(gzip.open(p,"rt"),delimiter="\t"):
    wang[a["name_sha256"]].add(a["state"])
names={k[0] for k in cand if k[1]!="floral_symmetry"}
extra=0
for n in names:
    v=wang.get(namehash(n),set())
    if v:
        k=(n,"floral_symmetry")
        if k not in cand:extra+=1
        cand[k]["wang"].update(v)
inputs["wang_full"]={"matrix_sha256":digest(p.read_bytes()),"other_source_species_queried":len(names),"additional_candidates":extra}

# Conservative subset rule: no inferred values, no majority voting, no unknown historical
# rankings assigned. All source lineage candidates must agree exactly, singleton state only
# for binary model score. Mixed/variable and intermediate retained in state audit.
resolved={};audit=C.defaultdict(C.Counter);public=C.defaultdict(C.Counter)
for k,srcs in cand.items():
    t=k[1]; a=audit[t];a["candidate_keys"]+=1
    sets={tuple(sorted(v)) for v in srcs.values() if v}
    a["multiple_lineages" if len(srcs)>1 else "single_lineage"]+=1
    if len(sets)!=1:
        a["conflicting_lineages"]+=1
        continue
    states=set(next(iter(sets)))
    resolved[k]=states
    a["unanimous_state_set"]+=1
    if len(states)==1:a["single_state"]+=1
    for v in states:a["state:"+v]+=1
for k,v in expected.items():
    t=k[1]; q="direct" if quality[k] in ("high","medium") else "other"
    for group in (t,t+":"+q):
        a=public[group];a["reference_keys"]+=1
        if k not in cand:a["no_candidate"]+=1
        elif k not in resolved:a["conflict_excluded"]+=1
        elif resolved[k]==v:a["exact"]+=1
        elif resolved[k]&v:a["partial"]+=1
        else:a["disjoint"]+=1
# Trait overlap matters for H2 and Fig4: same taxon, not sums of cells.
binary={"self_incompatibility":{"SC","SI"},"autonomous_selfing_capacity":{"autonomous","absent"},"tube_depth_class":{"shallow","deep"},"floral_symmetry":{"actinomorphic","zygomorphic"}}
eligible={t:{n for (n,k),v in resolved.items() if k==t and len(v)==1 and bool(v&binary[t])} for t in traits}
pairs={a+" + "+b:len(eligible[a]&eligible[b]) for i,a in enumerate(traits) for b in traits[i+1:]}
# Exact roster lock. Never substitute different island composition.
flora=pathlib.Path("work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz")
lock="6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a"
roster={"path":str(flora),"expected_sha256":lock,"status":"missing"}
if flora.exists():
    roster["actual_sha256"]=digest(flora.read_bytes())
    roster["status"]="exact" if roster["actual_sha256"]==lock else "hash_mismatch"
    if roster["status"]=="exact":
        rr=csv.DictReader(gzip.open(flora,"rt"))
        assert {"island_id","accepted_species"}<=set(rr.fieldnames)
        island=C.defaultdict(set)
        for a in rr:island[a["island_id"]].add(a["accepted_species"])
        roster["islands"]=len(island)
        roster["coverage_counts"]={t:{"at_least_one":sum(bool(s&v) for s in island.values()),"at_least_ten":sum(len(s&v)>=10 for s in island.values())} for t,v in eligible.items()}
receipt={"inputs":inputs,"source_candidate_resolution":{k:dict(v) for k,v in audit.items()},"public_reference_comparison":{k:dict(v) for k,v in public.items()},"binary_eligible_species":{k:len(v) for k,v in eligible.items()},"binary_pair_species_overlap":pairs,"distinct_resolved_species":len({n for n,t in resolved}),"zenodo_file_inventory":[x["key"] for x in meta["files"]],"flora":roster,"full_resolved_ledger_reconstructed":False,"original_models_refit":False,"ferrer":"separate aggregate-only audit; omitted from row integration pending redistribution decision","rule":"Conservative unanimous source-state subset; original full source quality/cultivar/variable and low-confidence cascade not restored. Public reference only post-extraction benchmark, Wang also uses public name scaffold."}
(out/"integration_receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
print("INTEGRATION_RECEIPT "+json.dumps(receipt,sort_keys=True),flush=True)
