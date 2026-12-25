"""Source-only subset resolver copied from verified integration run 51276489759.
No Zenodo access needed for joining independently extracted candidate states.
"""
import csv, gzip, hashlib,json,collections as C,unicodedata,pathlib

def digest(b):return hashlib.sha256(b).hexdigest()
def namehash(s):return digest(" ".join(unicodedata.normalize("NFKC",s).split()).lower().encode())
def rows(p):return csv.DictReader(open(p,encoding="utf-8"),delimiter="\t")
traits=("self_incompatibility","autonomous_selfing_capacity","tube_depth_class","floral_symmetry")
def resolve(root, ferrer=None):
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
    
    # Expanded autonomy file already reconciles Raza, Rodger and Goodwillie.
    for k in list(cand):
        if k[1]=="autonomous_selfing_capacity":del cand[k]
    p=root/"breeding"/"historical_source_subset.tsv"
    b=json.loads((p.parent/"breeding_extension_receipt.json").read_text())
    assert b["rodger"]["raw_redownload_exact"] and b["rodger"]["historical_state_matches"]==495
    rr=list(rows(p));assert len(rr)==668
    for a in rr:cand[(a["accepted_species"],a["trait_name"])]["reconciled_breeding"].add(a["state"])
    inputs["breeding"]={"rows":len(rr),"matrix_sha256":digest(p.read_bytes())}
    p=root/"austraits"/"austraits_source_candidates.tsv"
    b=json.loads((p.parent/"austraits_receipt.json").read_text())
    assert b["exact_source_retrieved"] and b["archive_sha256"]=="2995fb9e5eebf9271f9241b5a6c2e2cbb7b45e8eda5ce4db43c14c68f95e2f3f"
    rr=list(rows(p));assert len(rr)==4622
    for a in rr:
        if a["trait_name"]=="floral_symmetry":cand[(a["accepted_species"],a["trait_name"])]["austraits"].update(json.loads(a["source_states"]))
    inputs["austraits"]={"rows":len(rr),"matrix_sha256":digest(p.read_bytes())}
    if ferrer is not None:
        for a in ferrer.to_dict("records"):
            cand[(a["accepted_species"],"self_incompatibility")]["ferrer"].add(a["standardized_value"])
        inputs["ferrer"]={"rows":len(ferrer),"source_sha256":"8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"}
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
    return resolved,inputs
