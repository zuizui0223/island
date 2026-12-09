"""Read-only transport of objects already published in two pinned Git commits.

Never access an Actions biological archive, private Drive, provider credentials,
or data generated in the owner-side replay. Output is a partial Git object pack
plus the exact public replay scripts and public prior aggregate receipt.
"""
import argparse, hashlib, json, re, subprocess, shutil
from pathlib import Path
HIST="82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b"
CUSTODY="8371866119e5012cade52ed9e77df4013e5ab371"
ROOTS=("data/v2/staging/traits/direct_llm_pilot/","data/v2/staging/traits/open_web_pilot/")
EXCLUDE=re.compile(r"queue|holdout|candidate|invalidated|exclusion|summary|manifest|index|inventory|raw_|source_cells|failed|unreviewed|rejected|species_axis|conflicts",re.I)
SCRIPTS=(
"run_island_b_historical_legacy_schema_recovery.py",
"run_island_b_historical_package_membership.py",
"run_island_b_historical_trait_packet_audit.py",
"run_island_b_upstream_metadata_audit.py",
"run_island_b_native_status_budget.py",
"run_b_trait_evidence_tier_overlap_20261209.py",
"run_b_trait_evidence_tier_overlap_offline_20261209.py")
def git(h,*args):return subprocess.check_output(["git","-C",str(h),*args])
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main():
    p=argparse.ArgumentParser()
    for k in ("historical","receipt","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();h=a.historical.resolve();o=a.output.resolve();o.mkdir(parents=True,exist_ok=False)
    assert git(h,"rev-parse","HEAD").decode().strip()==HIST
    assert blob(a.receipt.read_bytes())=="5fe281bdc05b183c894c8919d690c306a849f00f"
    rec=json.loads(a.receipt.read_bytes())["result"]
    tree=git(h,"ls-tree","-r","-t","-z","HEAD")
    blobs={};trees={git(h,"rev-parse","HEAD^{tree}").decode().strip()}
    for entry in tree.split(b"\0"):
        if not entry:continue
        info,rel=entry.decode().split("\t",1);mode,kind,oid=info.split()
        if kind=="tree":trees.add(oid)
        elif kind=="blob":blobs[rel]=(mode,oid)
    selected=set();candidates=set()
    for rel,(mode,oid) in blobs.items():
        name=Path(rel).name.lower()
        if rel.startswith(ROOTS):
            if rel.endswith((".csv",".csv.gz",".tsv",".tsv.gz")):
                a1="audit" in name and not EXCLUDE.search(name)
                e1=bool(re.search(r"evidence|curated|reviewed_records",name)) and "audit" not in name and not EXCLUDE.search(name)
                if a1 or e1:candidates.add(rel)
            if rel.endswith(".json") and "manifest" in name:selected.add(rel)
        if rel.startswith(("src/island_v2/","analysis/")) and rel.endswith((".py",".yml",".yaml",".json")):
            selected.add(rel)
    assert len(candidates)==263
    selected|=candidates
    selected.update(["config/trait_ontology.yml","data/v2/staging/gbif/collected/island_taxa.csv","data/v2/staging/traits/open_web_pilot/direct_evidence_exclusions_20260811.csv"])
    for rel in tuple(selected):
        if not rel.startswith(ROOTS) or not rel.endswith(".json") or "manifest" not in Path(rel).name:continue
        data=json.loads(git(h,"show","HEAD:"+rel))
        if not isinstance(data,dict) or not isinstance(data.get("source_package_gate"),dict):continue
        hashes=data.get("output_hashes")
        if not isinstance(hashes,dict):continue
        for n in hashes:
            if not n.endswith((".csv",".csv.gz")):continue
            if "evidence" not in n and "audit" not in n:continue
            f=str(Path(rel).parent/n)
            if f in blobs:selected.add(f)
    for w in rec["workflow_head_chain"]:
        for pair in w["pairs"]:
            for field in pair["fields"]:
                rel=field["path"]
                assert blobs[rel][1]==field["run_head_blob"]
                selected.add(rel)
    assert selected<=set(blobs)
    assert all(blobs[x][0]=="100644" for x in selected)
    # Pack contains original commit, all tree objects and selected blobs.
    # No parent histories, private artifacts, .git configs or credentials.
    objects=sorted(trees|{HIST}|{blobs[x][1] for x in selected})
    pack=o/"historical-public.pack"
    with pack.open("wb") as out:
        subprocess.run(["git","-C",str(h),"pack-objects","--stdout","--no-reuse-delta","--no-reuse-object"],
            input=("\n".join(objects)+"\n").encode(),stdout=out,check=True)
    scripts=o/"scripts";scripts.mkdir()
    for n in SCRIPTS:
        content=git(Path.cwd(),"show","HEAD:scripts/"+n)
        expected=git(Path.cwd(),"rev-parse","HEAD:scripts/"+n).decode().strip()
        assert blob(content)==expected
        (scripts/n).write_bytes(content)
    shutil.copyfile(a.receipt,o/"prior-package-receipt.json")
    inventory={"historical_commit":HIST,"custody_code_commit":CUSTODY,
       "public_candidate_paths":len(candidates),"public_selected_paths":len(selected),
       "objects":len(objects),"pack_sha256":sha(pack),"pack_bytes":pack.stat().st_size,
       "files":{x:blobs[x][1] for x in sorted(selected)},
       "scripts":{n:blob((scripts/n).read_bytes()) for n in SCRIPTS},
       "private_input_opened":False,"new_biological_fits":0}
    (o/"transport-manifest.json").write_text(json.dumps(inventory,sort_keys=True,indent=2)+"\n")
    print(json.dumps({k:v for k,v in inventory.items() if k not in ("files","scripts")},sort_keys=True))
if __name__=="__main__":main()
