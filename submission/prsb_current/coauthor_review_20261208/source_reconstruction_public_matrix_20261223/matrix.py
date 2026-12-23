"""Materialize source-derived Wang symmetry candidate table on public name scaffold.
Reference trait values are used only to score after generating candidates.
No private ledger or quality flags; no claim of whole-axis reconstruction.
"""
import csv,gzip,hashlib,io,json,pathlib,sys,collections,unicodedata,re
import requests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
source=pathlib.Path(sys.argv[2]);receipt=json.load(open(source.parent/"pmc_replay.json"))
assert receipt["sha256"]=="c381206d3f99825fc766e66425a123cea055682432e448358727ecf831d5c45b" and receipt["rows"]==279877
assert receipt["hash_match"] and receipt["rows_match"]
def nh(s):return hashlib.sha256(" ".join(unicodedata.normalize("NFKC",s).split()).lower().encode()).hexdigest()
def parse(s):
    result={}
    for item in s.split("|"):
        trait,sep,value=item.partition("=")
        if not sep:continue
        try:v=json.loads(value)
        except json.JSONDecodeError:continue
        if isinstance(v,list):result[trait.strip()]={str(a) for a in v}
    return result
meta=requests.get("https://zenodo.org/api/records/22704973",timeout=(20,90));meta.raise_for_status();meta=meta.json()
assert meta["doi"]=="10.5281/zenodo.22704973"
entry=next(x for x in meta["files"] if x["key"]=="species_axis_coverage.public.csv.gz")
r=requests.get(entry["links"].get("content") or entry["links"]["self"],timeout=(20,90));r.raise_for_status()
assert hashlib.sha256(r.content).hexdigest()=="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
rows=list(csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(r.content)))))
assert len(rows)==46274
wang=collections.defaultdict(set)
for a in csv.DictReader(gzip.open(source,"rt"),delimiter="\t"):
    assert a["state"] in ("actinomorphic","zygomorphic")
    wang[a["name_sha256"]].add(a["state"])
# Only public name and source-lineage membership used to select scaffold.
scaffold={};expected={};groups=collections.Counter();traits=collections.Counter()
for a in rows:
    st=parse(a["trait_composition"])
    for t in st:traits[t]+=1
    groups[a["source_groups"]]+=1
    if "floral_symmetry" not in st:continue
    if "wang" in a["source_groups"].lower() or "ghx3ffbrh" in a["source_lineages"].lower():
        k=nh(a["accepted_species"])
        assert k not in scaffold or scaffold[k]==a["accepted_species"]
        scaffold[k]=a["accepted_species"];expected[k]=st["floral_symmetry"]
assert len(scaffold)==21155
generated={k:wang.get(k,set()) for k in scaffold}
# Write independent candidate values, including no-candidate rows.
with (out/"wang_public_candidate_matrix.tsv").open("w") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["accepted_species_public_scaffold","name_sha256","trait_name","source_candidate_states","candidate_status","source_doi","source_data_sha256"])
    for k in sorted(scaffold,key=lambda k:scaffold[k]):
        v=generated[k];w.writerow([scaffold[k],k,"floral_symmetry",json.dumps(sorted(v)),("unresolved" if not v else "single_state" if len(v)==1 else "multiple_states"),receipt["article_doi"],receipt["sha256"]])
scores=collections.Counter();candidate_status=collections.Counter()
for k,v in generated.items():
    scores["eligible"]+=1
    candidate_status["missing" if not v else "single_state" if len(v)==1 else "multiple_states"]+=1
    if not v:scores["no_candidate"]+=1
    elif v==expected[k]:scores["exact_state_set"]+=1
    elif v&expected[k]:scores["partial_overlap"]+=1
    else:scores["disjoint"]+=1
result={"source_doi":receipt["article_doi"],"source_sha256":receipt["sha256"],"public_reference_cells":len(rows),"wang_source_pairs":sum(map(len,wang.values())),"candidate_status":dict(candidate_status),"scores":dict(scores),"public_trait_row_counts":dict(traits),"full_original_matrix_reconstructed":False,"note":"Public scaffold includes names with Wang-linked resolved symmetry. Candidate values come only from independent original Wang file. Source membership and trait presence are taken from public reference, so not independent discovery of coverage, coding quality or complete trait axis."}
(out/"candidate_matrix_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
print("MATRIX",json.dumps(result),flush=True)
