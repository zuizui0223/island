"""Public-domain Hillebrand OCR source-wide lead audit (not accepted trait evidence)."""
import argparse,hashlib,json,re,urllib.robotparser,time
from pathlib import Path
from collections import Counter
import requests
from run_island_b_hawaii_form_acquisition import targets,FORMS,PAT
from run_island_b_bishop_form_acquisition import form_candidate
UA="IslandBResearch/1.0 (public domain scholarly flora retrieval)"
SOURCE="https://www.biodiversitylibrary.org/itemtext/53378"
IA="https://archive.org/metadata/mobot31753003034128"
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch():
    s=requests.Session();s.headers["User-Agent"]=UA
    # BHL officially exposes whole-item OCR. If unavailable use the same
    # public-domain edition's advertised Internet Archive metadata files.
    receipts=[]
    try:
        r=s.get(SOURCE,timeout=90)
        receipts.append(dict(provider="BHL",http=r.status_code,bytes=len(r.content),sha256=sha(r.content)))
        if r.status_code==200 and 100000<len(r.content)<30_000_000 and not r.content.lstrip().lower().startswith((b"<html",b"<!doctype")):
            t=r.content.decode("utf-8-sig",errors="strict")
            if "hillebrand" in t[:30000].lower() and "hawaiian" in t[:30000].lower():return t,receipts
    except Exception as e:receipts.append(dict(provider="BHL",error=type(e).__name__))
    try:
        r=s.get(IA,timeout=60);r.raise_for_status();d=r.json()
        receipts.append(dict(provider="IA_metadata",http=r.status_code,sha256=sha(r.content)))
        assert d["metadata"]["identifier"]=="mobot31753003034128" and "hawaiian" in str(d["metadata"]["title"]).lower()
        files=[x for x in d["files"] if x["name"].endswith("_djvu.txt") and x.get("format")=="DjVuTXT"]
        if len(files)!=1:return None,receipts+[dict(reason="no_unique_provider_OCR")]
        name=files[0]["name"]
        assert re.fullmatch(r"mobot31753003034128_djvu\.txt",name)
        u="https://archive.org/download/mobot31753003034128/"+name
        r=s.get(u,timeout=90)
        receipts.append(dict(provider="IA_OCR",http=r.status_code,bytes=len(r.content),sha256=sha(r.content)))
        if r.status_code==200 and 100000<len(r.content)<30_000_000:
            b=r.content
            if files[0].get("md5") and hashlib.md5(b).hexdigest()!=files[0]["md5"]:return None,receipts+[dict(reason="provider_digest_mismatch")]
            t=b.decode("utf-8-sig",errors="strict")
            if "hillebrand" in t[:30000].lower() and "hawaiian" in t[:30000].lower():return t,receipts
    except Exception as e:receipts.append(dict(provider="IA",error=type(e).__name__))
    return None,receipts

def run(root,folder,polygons,out):
    ts,multi=targets(root,folder,polygons);assert len(ts)==49
    t,receipts=fetch();counts=Counter();states=Counter();packet=[]
    result=dict(status="public_domain_historical_OCR_leads_only",target_cells=49,source_doi="10.5962/bhl.title.15785",
        source_year=1888,baseline_verified=True,source_receipts=receipts,new_traits_promoted=0,new_status_promoted=0,new_roster_rows=0)
    if t is None:counts["whole_source_unavailable"]=49
    else:
        # Only an explicit full binomial at a numbered treatment heading.
        # Do not infer abbreviated genus identities or use index occurrences.
        lines=t.splitlines();head=re.compile(r"^\s*\d{1,3}\.\s+([A-Z][a-z]+ [a-z][a-z-]+)\b")
        hs=[(i,m.group(1)) for i,line in enumerate(lines) if (m:=head.match(line))]
        result.update(source_text_characters=len(t),numbered_full_binomial_headings=len(hs))
        by={}
        for j,(i,n) in enumerate(hs):
            end=min(hs[j+1][0] if j+1<len(hs) else len(lines),i+100)
            by.setdefault(n,[]).append((i,end))
        for n in sorted(ts):
            if n in multi:counts["existing_multistate_not_collapsed"]+=1;continue
            if n not in by:counts["no_exact_numbered_treatment_heading"]+=1;continue
            if len(by[n])!=1:counts["ambiguous_treatment_heading"]+=1;continue
            i,e=by[n][0]
            if e-i<2:counts["empty_treatment"]+=1;continue
            # Truncation/abbreviated headings may contaminate following species.
            # Stop at any next numbered heading or genus/family heading.
            stop=next((j for j in range(i+1,e) if re.match(r"^\s*\d{1,3}\.\s+\S",lines[j])),e)
            desc=" ".join(x.strip() for x in lines[i:stop])
            c,why=form_candidate(desc)
            counts[why]+=1
            if c:
                state,excerpt=c;states[state]+=1
                packet.append(dict(species=n,source_line=i+1,form=state,excerpt=excerpt))
    assert sum(counts.values())==49
    result.update(outcome_counts=dict(counts),candidate_form_counts=dict(states),OCR_review_leads=len(packet),
      packet_sha256=sha(json.dumps(packet,sort_keys=True,ensure_ascii=False).encode()),
      limitations="Historical OCR leads only; printed page and modern taxon circumscription required. No review packet released or traits accepted.")
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print("Historical whole-flora acquisition receipt completed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.root,a.folder,a.polygons,a.output)
    except Exception as e:raise SystemExit("Historical flora audit stopped: "+type(e).__name__) from None
