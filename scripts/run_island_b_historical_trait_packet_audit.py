"""Find archived original-era floral evidence leads for frozen B values.

Not a reconstruction of the missing promoted ledger. Candidate agreement and
archived individual review are distinct from historical selection identity.
Only aggregate counts leave the source runner.
"""
import argparse,ast,collections,csv,gzip,hashlib,json,re,subprocess,traceback
from pathlib import Path
from urllib.parse import urlparse
import pandas as pd
from run_island_b_native_status_budget import INPUTS,TRAITS,load

HIST="82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b"
ROOTS=("data/v2/staging/traits/direct_llm_pilot/","data/v2/staging/traits/open_web_pilot/")
EVID={"accepted_species","trait_name","normalized_value","evidence_quality","evidence_scope","source_url","source_citation","source_excerpt","source_lineage"}
AUDIT={"candidate_id","decision","species_identity_correct","value_correct","provenance_complete","cultivar_contamination","reviewer","reviewed_at_utc","supporting_excerpt","normalized_excerpt_sha256","content_fingerprint"}
EXCLUDE=re.compile(r"queue|holdout|candidate|invalidated|exclusion|summary|manifest|index|inventory|raw_|source_cells|failed|unreviewed|rejected|species_axis|conflicts",re.I)
def digest(x):return hashlib.sha256(x.encode()).hexdigest()
def txt(x):return str(x or "").strip()
def yes(x):return txt(x).casefold() in ("true","1","yes","y")
def validurl(x):
    try:return urlparse(x).scheme in ("http","https") and bool(urlparse(x).hostname)
    except ValueError:return False
def rows(p):
    op=gzip.open if p.name.endswith(".gz") else open
    with op(p,"rt",encoding="utf-8-sig",newline="") as f:
        r=csv.DictReader(f,delimiter="\t" if p.name.endswith((".tsv",".tsv.gz")) else ",")
        yield set(r.fieldnames or ())
        for x in r:yield x
def blob(p):
    b=p.read_bytes()
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def audit_item(r):
    e=" ".join(txt(r["supporting_excerpt"]).split())
    if (txt(r["decision"]).casefold()=="accept" and all(yes(r[k]) for k in ("species_identity_correct","value_correct","provenance_complete"))
       and txt(r["cultivar_contamination"]).casefold() in ("false","0","no","n") and txt(r["reviewer"]) and txt(r["reviewed_at_utc"])
       and e and digest(e.casefold())==txt(r["normalized_excerpt_sha256"])):
        return (txt(r["candidate_id"]),e,txt(r["content_fingerprint"]))
    return None
def evidence_item(r):
    k=(txt(r["accepted_species"]),txt(r["trait_name"]))
    if r["evidence_scope"]!="species_direct" or r["evidence_quality"] not in ("high","medium"):return None
    val=txt(r["normalized_value"])
    if not val or "|" in val or txt(r.get("inference_rule")):return None
    line=txt(r["source_lineage"]);e=" ".join(txt(r["source_excerpt"]).split())
    if not (line and e and validurl(txt(r["source_url"])) and txt(r["source_citation"])):return None
    ident=digest("|".join([*k,val,line]))[:24]
    fingerprint=digest(line+"\n"+e.casefold())
    integrity=(txt(r.get("candidate_id"))==ident and re.fullmatch("[a-f0-9]{64}",txt(r.get("content_sha256")).lower()) is not None
      and bool(txt(r.get("content_sha256_basis"))) and re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?Z",txt(r.get("retrieved_at_utc"))) is not None)
    return k,val,txt(r["evidence_quality"]),line,integrity,(ident,e,fingerprint)
def fixture():
    k=("Abca alba","floral_form");e="Example flower shape"
    line="url:https://example.org/flora"
    ident=digest("|".join([*k,"bell",line]))[:24]
    r=dict(accepted_species=k[0],trait_name=k[1],normalized_value="bell",evidence_quality="medium",evidence_scope="species_direct",
       source_lineage=line,source_url="https://example.org/flora",source_citation="Example",source_excerpt=e,candidate_id=ident,
       content_sha256="a"*64,content_sha256_basis="excerpt",retrieved_at_utc="2026-08-01T00:00:00Z")
    z=evidence_item(r);assert z[4] and z[5][0]==ident
    a=dict(candidate_id=ident,decision="accept",species_identity_correct="true",value_correct="true",provenance_complete="true",cultivar_contamination="false",
      reviewer="reviewer",reviewed_at_utc="2026-08-01",supporting_excerpt=e,normalized_excerpt_sha256=digest(e.casefold()),content_fingerprint=digest(line+"\n"+e.casefold()))
    assert audit_item(a)==z[5]
    assert audit_item(dict(a,cultivar_contamination="")) is None
    assert evidence_item(dict(r,evidence_scope="genus_inference")) is None
    print("Historical packet, review matching and no-inference fixtures passed")
def run(root,hist):
    d,f=load(root);assert len(d)==928 and len(f)==81635
    v=pd.read_csv(root/next(iter(INPUTS)),dtype=str,keep_default_na=False)
    v=v[v.trait_name.isin(TRAITS)&v.evidence_scope.eq("species_direct")&v.evidence_quality.isin(("high","medium"))&v.normalized_value.ne("")&~v.normalized_value.str.contains("|",regex=False)]
    p=v.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    B={(r.accepted_species,r.trait_name):(r.normalized_value,r.evidence_quality) for r in v[v.accepted_species.isin(p.index)].itertuples()}
    assert len(p)==2234 and len(B)==6702
    reference_species=tuple(p.index)
    assert subprocess.check_output(["git","-C",str(hist),"rev-parse","HEAD"],text=True).strip()==HIST
    raw=subprocess.check_output(["git","-C",str(hist),"ls-tree","-r","-z","HEAD"])
    paths=[]
    for item in raw.split(b"\0"):
        if not item:continue
        fields,rel=item.decode().split("\t",1)
        if not rel.startswith(ROOTS) or not rel.endswith((".csv",".csv.gz",".tsv",".tsv.gz")):continue
        name=Path(rel).name.lower()
        audit="audit" in name and not EXCLUDE.search(name)
        evidence=bool(re.search(r"evidence|curated|reviewed_records",name)) and "audit" not in name and not EXCLUDE.search(name)
        if evidence or audit:paths.append((rel,fields.split()[2],audit))
    n=collections.Counter();good=set();conflict=set();accepted=set()
    manifest=hashlib.sha256()
    # Complete historical file list fixed by path rule at original commit.
    for rel,h,audit in sorted(paths):
        p=hist/rel;assert blob(p)==h
        manifest.update((rel+"\t"+h+"\n").encode())
        n["authenticated_files"]+=1
        if not audit:continue
        n["audit_candidate_files"]+=1
        it=rows(p);head=next(it)
        if not AUDIT<=head:
            n["audit_schema_ineligible_files"]+=1;continue
        n["audit_schema_eligible_files"]+=1
        for r in it:
            n["audit_rows_read"]+=1
            z=audit_item(r)
            if z:accepted.add(z)
            elif txt(r["candidate_id"]):conflict.add(txt(r["candidate_id"]))
    stage=collections.defaultdict(set);src=collections.defaultdict(set);qsrc=collections.defaultdict(set);other=set();seen=set()
    for rel,h,audit in sorted(paths):
        if audit:continue
        n["evidence_candidate_files"]+=1
        it=rows(hist/rel);head=next(it)
        if not EVID<=head:
            n["evidence_schema_ineligible_files"]+=1;continue
        n["evidence_schema_eligible_files"]+=1
        for r in it:
            n["evidence_rows_read"]+=1
            k=(txt(r["accepted_species"]),txt(r["trait_name"]))
            if k not in B:continue
            stage["key_present"].add(k)
            z=evidence_item(r)
            if not z:continue
            _,val,quality,line,integrity,token=z
            stage["direct_locator_key"].add(k)
            if val!=B[k][0]:
                other.add(k);continue
            stage["state_locator"].add(k);src[k].add(line)
            seen.add((k,val,quality,line))
            if quality!=B[k][1]:continue
            stage["state_quality_locator"].add(k);qsrc[k].add(line)
            if integrity:stage["state_quality_candidate_metadata"].add(k)
            if integrity and token in accepted and token[0] not in conflict:stage["state_quality_individual_review"].add(k)
    # All reported counts refer to cells, not source-row duplication.
    def stats(keys):
        keys=set(keys);return {"cells":len(keys),"species_with_all_three":sum(all((s,t) in keys for t in TRAITS) for s in reference_species),
           "by_trait":{t:sum(k[1]==t for k in keys) for t in TRAITS}}
    out={"status":"historical_packet_evidence_leads_not_original_selection_or_rights",
         "historical_commit":HIST,"five_original_hashes_verified":True,"reference_species":2234,"reference_cells":6702,
         "file_manifest_sha256":manifest.hexdigest(),"file_accounting":dict(n),"unique_accepted_audit_tokens":len(accepted),
         "unique_state_matched_quality_lineage_records":len(seen),"coverage":{k:stats(stage[k]) for k in ("key_present","direct_locator_key","state_locator","state_quality_locator","state_quality_candidate_metadata","state_quality_individual_review")},
         "state_match_with_alternative_single_state_lead":stats(stage["state_locator"]&other),
         "state_quality_multiple_lineage_leads":stats({k for k,s in qsrc.items() if len(s)>1}),
         "original_observation_identity_certified_cells":0,"actual_b_redistribution_permission_certified_cells":0,
         "new_trait_or_origin_labels":0,"new_biological_fits":0,"protected_identifiers_exported":False,
         "limits":"Archive packets at the historical source-run checkout are candidates for original evidence. Exact name/state/quality plus source metadata and archived individual review does not identify which record was selected by the missing promoted ledger. Some source packets may have been excluded or overlap. No original source observation independently checked, no rights grant or transfer from later axis ledger, no identifiers exported. Scope is the two fixed historical directories and filename/schema rules, not all possible sources."}
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","historical","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            r=run(a.root,a.historical);s=json.dumps(r,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        f=traceback.extract_tb(e.__traceback__);last=next((x for x in reversed(f) if Path(x.filename).name==Path(__file__).name),f[-1])
        raise SystemExit("Historical packet audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
