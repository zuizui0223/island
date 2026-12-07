"""Replay historical package approval and workflow-declared input membership.

Only checks preserved original-era packages, not ecological models. A passing
source-package gate is NOT the missing final historical observation selection.
All target identifiers and selected records remain inside source custody.
"""
import argparse,base64,collections,hashlib,json,os,re,subprocess,sys,traceback
from pathlib import Path
import pandas as pd
from run_island_b_historical_trait_packet_audit import HIST,ROOTS,EVID,blob,txt,evidence_item,load,INPUTS,TRAITS
from run_island_b_historical_legacy_schema_recovery import LEGACY,legacy_common,exclusion_match,EXCLUSION_FILE

REPO="zuizui0223/island"
START=32702160934
STOP=31666705636
def api(path):
    return json.loads(subprocess.check_output(["gh","api",path],stderr=subprocess.DEVNULL,text=True))
def git(h,*args):
    return subprocess.check_output(["git","-C",str(h),*args],text=True).strip()
def sha(p,normalize=False):
    b=p.read_bytes()
    if normalize and p.suffix in (".csv",".json",".md",".txt"):b=b.replace(b"\r\n",b"\n")
    return hashlib.sha256(b).hexdigest()
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def stat(ks,sp):
    ks=set(ks);return {"cells":len(ks),"all_three_species":sum(all((s,t) in ks for t in TRAITS) for s in sp),
                     "by_trait":{t:sum(k[1]==t for k in ks) for t in TRAITS}}
def path_safe(p):
    q=Path(p)
    return not q.is_absolute() and ".." not in q.parts and p.startswith(ROOTS)
def env_default(text,k):
    m=re.search(r"(?m)^      "+k+r":\s*([^\n]*(?:\n[ \t]+\$\{\{[^}]*\}\})?)",text)
    if not m:return None
    q=re.search(r"\|\|\s*'([^']*)'",m[1]) or re.match(r'\s*"([^"]+)"',m[1])
    return q[1] if q else None
def workflow_chain(h):
    # Stop at the first dispatch because the effective dispatch inputs
    # are not recovered. Never assume its defaults were actually used.
    r=START;entries=[];seen=set()
    while r and r not in seen and len(entries)<20:
        seen.add(r);j=api(f"repos/{REPO}/actions/runs/{r}")
        assert j["conclusion"]=="success"
        if j["event"]=="workflow_dispatch":
            assert r==STOP
            return entries,{"run":r,"reason":"dispatch inputs unavailable; historical logs returned 410"}
        assert j["event"] in ("pull_request","push")
        c=api(f"repos/{REPO}/contents/{j['path']}?ref={j['head_sha']}")
        assert c["encoding"]=="base64"
        text=base64.b64decode(c["content"]).decode()
        pri=env_default(text,"PRIOR_PUBLIC_WEB_RUN_ID")
        pairs=[]
        for e,a,kind in (("CURATED_EVIDENCE_CSV_PATH","CURATED_AUDIT_CSV_PATH","curated"),("SOURCE_PACKAGE_EVIDENCE_CSV_PATH","SOURCE_PACKAGE_AUDIT_CSV_PATH","package")):
            ep,ap=env_default(text,e),env_default(text,a)
            if not ep and not ap:continue
            assert ep and ap and path_safe(ep) and path_safe(ap)
            # Compare historical run HEAD file blob against preserved final
            # historical HEAD. PR default merge checkout cannot be recovered
            # from the expired job logs; this is a workflow-head trace.
            fields=[]
            for p in (ep,ap):
                v=api(f"repos/{REPO}/contents/{p}?ref={j['head_sha']}")
                assert isinstance(v,dict) and "sha" in v
                fields.append({"path":p,"run_head_blob":v["sha"],"current_matches":(h/p).is_file() and blob(h/p)==v["sha"]})
            pairs.append({"kind":kind,"fields":fields,"both_match":all(v["current_matches"] for v in fields)})
        entries.append({"run":r,"head":j["head_sha"],"event":j["event"],"workflow":j["path"],"workflow_blob":c["sha"],"prior":int(pri) if pri else None,"pairs":pairs})
        r=int(pri) if pri else None
    return entries,{"run":r,"reason":"bounded chain or missing prior setting"}
def manifest_pairs(h,tree):
    # Explicit output_hashes + gate summary only. Never infer evidence/audit
    # pair merely from neighbouring filenames. Other manifest formats remain
    # unassessed. CSV raw or producer LF-normalized hashes are documented.
    for rel in sorted(tree):
        if not rel.startswith(ROOTS) or not rel.endswith(".json") or "manifest" not in Path(rel).name:continue
        p=h/rel
        if not p.is_file():continue
        assert blob(p)==tree[rel]
        j=json.loads(p.read_text(encoding="utf-8-sig"))
        if not isinstance(j,dict) or not isinstance(j.get("source_package_gate"),dict):continue
        oh=j.get("output_hashes")
        if not isinstance(oh,dict):continue
        e=[n for n in oh if n.endswith((".csv",".csv.gz")) and "evidence" in n and "audit" not in n]
        a=[n for n in oh if n.endswith((".csv",".csv.gz")) and "audit" in n and "trait_audit" not in n]
        if len(e)!=1 or len(a)!=1:
            yield rel,j,None,"ambiguous_output_pair";continue
        ep,ap=p.parent/e[0],p.parent/a[0]
        if not ep.is_file() or not ap.is_file():
            yield rel,j,None,"missing_output";continue
        if not all(isinstance(oh[n],str) and oh[n] in {sha(pth),sha(pth,True)} for n,pth in ((e[0],ep),(a[0],ap))):
            yield rel,j,None,"output_hash_mismatch";continue
        yield rel,j,(ep,ap),None
def run(root,h):
    d,f=load(root);assert len(d)==928 and len(f)==81635
    v=read(root/next(iter(INPUTS)))
    v=v[v.trait_name.isin(TRAITS)&v.evidence_scope.eq("species_direct")&v.evidence_quality.isin(("high","medium"))&v.normalized_value.ne("")&~v.normalized_value.str.contains("|",regex=False)]
    p=v.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    sp=tuple(p.index);B={(r.accepted_species,r.trait_name):(r.normalized_value,r.evidence_quality) for r in v[v.accepted_species.isin(sp)].itertuples()}
    assert len(B)==6702 and len(sp)==2234 and git(h,"rev-parse","HEAD")==HIST
    tree={}
    for item in subprocess.check_output(["git","-C",str(h),"ls-tree","-r","-z","HEAD"]).split(b"\0"):
        if item:
            fields,rel=item.decode().split("\t",1);tree[rel]=fields.split()[2]
    sys.path.insert(0,str(h/"src"))
    from island_v2.open_web_common import reviewed_source_package_evidence
    from island_v2.open_web_finalize import validate_individually_reviewed_evidence
    from island_v2.direct_evidence_exclusions import apply_direct_evidence_exclusions
    master=read(h/"data/v2/staging/gbif/collected/island_taxa.csv")
    ontology=h/"config/trait_ontology.yml"
    ex=read(h/EXCLUSION_FILE)
    # Source records counted only with unchanged name, state and quality,
    # explicit species_direct and full source locator.
    def keys(frame,kind):
        q=frame.copy()
        if kind=="package":
            q["evidence_quality"]=q["quality"]
        q,_=apply_direct_evidence_exclusions(q,ex)
        out=set();lineage=set()
        for r in q.to_dict("records"):
            k=(txt(r.get("accepted_species")),txt(r.get("trait_name")))
            if k not in B:continue
            z=evidence_item(r)
            if z and (z[1],z[2])==B[k]:
                out.add(k);lineage.add((k,z[3]))
        return out,lineage
    manifests=[];pkg_cache={};P=set();PL=set()
    for rel,j,pair,reason in manifest_pairs(h,tree):
        rec={"manifest":rel,"manifest_blob":tree[rel]}
        if reason:manifests.append(dict(rec,status=reason));continue
        ep,ap=pair
        try:
            ev,au=read(ep),read(ap);sel,sc,summary=reviewed_source_package_evidence(ev,au)
        except (ValueError,KeyError,AssertionError,TypeError) as e:
            manifests.append(dict(rec,status="producer_replay_failed",error_type=type(e).__name__));continue
        # Compare every manifest summary field exactly, including approved traits.
        orig=j["source_package_gate"]
        mismatch=[k for k,x in orig.items() if k not in summary or summary[k]!=x]
        if "selected_evidence_rows" in j and len(sel)!=j["selected_evidence_rows"]:mismatch.append("outer_selected_evidence_rows")
        if not summary["package_gate_passed"] or mismatch:
            manifests.append(dict(rec,status="summary_or_gate_mismatch",mismatch_fields=sorted(set(mismatch))));continue
        kk,ll=keys(sel,"package");P|=kk;PL|=ll
        pkg_cache[(str(ep.relative_to(h)),str(ap.relative_to(h)))]=(kk,ll)
        manifests.append(dict(rec,status="exact_manifest_gate_replay",selected_rows=len(sel),reference_cell_count=len(kk)))
    chain,bound=workflow_chain(h)
    C=set();CL=set();D=set();DL=set();chainresults=[]
    for x in chain:
        for pair in x["pairs"]:
            rr={"run":x["run"],"kind":pair["kind"],"both_input_blobs_match":pair["both_match"]}
            if not pair["both_match"]:
                chainresults.append(dict(rr,status="preserved_blob_mismatch"));continue
            e,a=[h/v["path"] for v in pair["fields"]]
            try:
                ev,au=read(e),read(a)
                if pair["kind"]=="curated":
                    sel=validate_individually_reviewed_evidence(ev,au,master,ontology)
                    kk,ll=keys(sel,"curated");C|=kk;CL|=ll
                else:
                    sel,_,summary=reviewed_source_package_evidence(ev,au)
                    if not summary["package_gate_passed"]:
                        chainresults.append(dict(rr,status="source_gate_failed"));continue
                    kk,ll=keys(sel,"package");D|=kk;DL|=ll
            except (ValueError,KeyError,AssertionError,TypeError) as exn:
                chainresults.append(dict(rr,status="producer_replay_failed",error_type=type(exn).__name__));continue
            chainresults.append(dict(rr,status="producer_gate_replay_passed",selected_rows=len(sel),reference_cell_count=len(kk)))
    return {"status":"historical_package_approval_and_workflow_head_membership_not_final_selection",
        "historical_commit":HIST,"reference_cells":6702,"reference_species":2234,"five_frozen_hashes_verified":True,
        "manifest_results":manifests,"manifest_outcomes":dict(collections.Counter(r["status"] for r in manifests)),
        "workflow_head_chain":chain,"chain_boundary":bound,"chain_replay_results":chainresults,
        "coverage":{"manifest_gate_cells":stat(P,sp),"workflow_head_curated_cells":stat(C,sp),"workflow_head_package_cells":stat(D,sp),
                    "workflow_head_union":stat(C|D,sp),"all_package_and_workflow_head_union":stat(P|C|D,sp),
                    "manifest_and_workflow_overlap":stat(P&(C|D),sp)},
        "distinct_cell_lineage_leads":{"manifest":len(PL),"workflow_head_curated":len(CL),"workflow_head_package":len(DL),"all_union":len(PL|CL|DL)},
        "original_final_selection_certified_cells":0,"redistribution_permission_certified_cells":0,
        "protected_identifiers_exported":False,"new_biological_fits":0,"new_trait_origin_labels":0,
        "limits":"Manifest replay verifies package-level approval only. Workflow head traces establish declared fixed/default inputs for successful PR/push runs, not recovered runtime merge-tree bytes. Producer replay uses preserved final original-era implementation and historical master/ontology. Missing dispatch input values and logs stop the chain. Actual subsequent novelty filters, exclusions, lineage deduplication and conflict resolution may change membership. No claim that any candidate was the final selected observation or that a licence permits redistribution."}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","historical","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:
        q=run(a.root,a.historical);s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
        a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((x for x in reversed(fs) if Path(x.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Package membership audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
