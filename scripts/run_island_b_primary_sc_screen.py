"""One bounded new-primary-literature overlap screen. No private identifiers leave custody."""
import argparse, hashlib, io, json, re, traceback, zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import pymupdf
from run_island_b_native_status_budget import INPUTS, TRAITS, load
import run_island_b_native_n15_selection_envelope as env
import run_island_b_atomic_sc_recovery as audit
from run_island_ab_common_carrier_bridge import GEO_SHA

# Published study-side names, not a list of protected target species.
# Explicit author SC/SI interpretations in controlled-pollination experiments.
# Article/abstract screen only: no automatic promotion, no synonym expansion.
PRIMARY=[
 ("10.1007/s10530-026-03841-3","Senna obtusifolia","SC","hand self and outcross; authors report full compatibility in two studied ranges"),
 ("10.1002/ajb2.70148","Cubanicula xanthorrhizos","SC","controlled pollination; abstract reports compatibility and pollinator dependence"),
 ("10.1038/s41598-025-29571-5","Scopolia carniolica","SI","hand crosses; authors report self rejection and nonviable geitonogamous seeds"),
 ("10.1016/j.flora.2025.152683","Dubautia menziesii","SI","original study title and author abstract; complete methods review pending"),
 ("10.1590/2175-7860202475042","Blepharocalyx salicifolius","SI","author interpretation of controlled pollination and pollen tube growth"),
 ("10.1590/2175-7860202475042","Myrcia neoregeliana","SI","same experimental study"),
 ("10.1590/2175-7860202475042","Eugenia punicifolia","SI","same experimental study"),
 ("10.1590/2175-7860202475042","Psidium brownianum","SI","same experimental study")]
# Excluded: Myrcia sylvatica authors call inconclusive; Couroupita 2026
# mechanism unresolved / self-sterility; partial compatibility and threshold-
# only SI in the 2025 sunbird study. Never recode as strict SC/SI.

def norm(x):return " ".join(str(x).split())
def names_in_text(s,universe):
    # Exact full binomial textual match, no synonym or abbreviation expansion.
    txt=norm(s)
    return {n for n in universe if re.search(r"(?<![\w.-])"+re.escape(n)+r"(?![\w.-])",txt)}
def region_text(path,kind,universe):
    if not path.is_file():
        return dict(status="not_retrieved"),set()
    raw=path.read_bytes()
    try:
        if kind=="gran_sabana":
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                hits=[n for n in z.namelist() if n.lower().endswith(".pdf") and "plz032" in n.lower() and ("suppl" in n.lower() or "supplement" in n.lower())]
                if len(hits)!=1: return dict(status="supplement_identity_unresolved",members=len(hits)),set()
                data=z.read(hits[0])
        else:data=raw
        doc=pymupdf.open(stream=data,filetype="pdf")
        pages=[p.get_text() for p in doc]
        if not pages or sum(map(len,pages))<2000:raise ValueError("no text")
        # Region source retrieval is a NAME discovery audit, not a species-state
        # table extraction. Count matches in the complete verified public file;
        # names may occur in other appendices, captions or literature.
        txt="\n".join(pages)
        names=names_in_text(txt,universe)
        return dict(status="text_name_discovery_only",file_sha256=hashlib.sha256(data).hexdigest(),
                    pages=len(pages),exact_reference_name_mentions=len(names),
                    limitations="Text mentions in entire source, not confirmed experimental rows. No SC/SI assignment from PDF."),names
    except Exception as e:
        return dict(status="retrieval_or_parse_failed",error_type=type(e).__name__),set()

def run(a):
    for p,h in INPUTS.items():assert audit.digest(a.root/p)==h
    assert audit.digest(a.geo)==GEO_SHA and audit.digest(a.prior_bridge)==audit.BRIDGE_SHA
    assert audit.digest(a.prior_atomic)=="045efb250ac8f542c4dd191514a489ab5f7e12615aa7dfa444cdface4a006fe1"
    prior=json.loads(a.prior_bridge.read_text())
    atomic=json.loads(a.prior_atomic.read_text())
    assert atomic["conservative_single_state_review_leads"]==23 and atomic["adopted_traits"]==0
    d,f=load(a.root);assert len(d)==928 and len(f)==81635
    led=pd.read_csv(a.root/next(iter(INPUTS)),dtype=str)
    strict=led[led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.astype(str).str.contains("|",regex=False)]
    x=strict[strict.trait_name.isin(TRAITS)]
    assert not x.duplicated(["accepted_species","trait_name"]).any()
    tr=x.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr);universe=set(tr.index)
    sc=strict[strict.accepted_species.isin(universe)&strict.trait_name.eq("self_incompatibility")&strict.normalized_value.isin(audit.STATES)]
    assert not sc.duplicated("accepted_species").any()
    old=sc.set_index("accepted_species").normalized_value.to_dict()
    assert len(old)==759
    raw=led[led.accepted_species.isin(universe)&led.trait_name.eq("self_incompatibility")]
    other=set(raw.loc[audit.nonempty(raw.normalized_value),"accepted_species"])-set(old)
    assert len(other)==12
    missing=universe-set(old)-other
    by=defaultdict(dict)
    for doi,sp,state,note in PRIMARY:
        assert sp not in by[doi]
        by[doi][sp]=state
    union=defaultdict(set);sources=[]
    for doi,states in sorted(by.items()):
        matched={s:v for s,v in states.items() if s in universe}
        for s,v in matched.items():union[s].add(v)
        sources.append(dict(doi=doi,public_experimental_species=len(states),
            exact_B_reference_species=len(matched),
            known_agrees=sum(s in old and v==old[s] for s,v in matched.items()),
            known_opposes=sum(s in old and v!=old[s] for s,v in matched.items()),
            nonblank_other=sum(s in other for s in matched),
            missing_atomic_review_leads=sum(s in missing for s in matched)))
    leads=audit.conservative(union,universe,old,other)
    expanded={**old,**leads}
    regional=[];discovery=set()
    for name,path in (("gran_sabana",a.gran_sabana),("paraguana",a.paraguana)):
        status,names=region_text(path,name,universe)
        status.update(source=name)
        if status["status"]=="text_name_discovery_only":
            status["missing_atomic_name_mentions"]=len(names&missing)
            status["unmeasured_rare_centers_referenced_if_all_mentions_validate"]={
              k:v-audit.center_count(ref,old)[k] for k,v in audit.center_count(ref,set(old)|(names&missing)).items()}
        regional.append(status);discovery|=names&missing
    panels=audit.coverage_frames(a,f,ref,set(old),set(expanded),prior)
    # Include one additional explicit optimistic name-availability bound.
    # This deliberately overstates the usable experimental species; no label.
    upper=audit.coverage_frames(a,f,ref,set(old),set(expanded)|discovery,prior)
    assert len(panels)==32 and len(upper)==32
    out=dict(status="bounded_primary_source_screen_no_labels_adopted",sources=sources,
        original_measured=len(old),prior_archive_leads=23,primary_review_leads=len(leads),
        lead_states={s:sum(v==s for v in leads.values()) for s in sorted(audit.STATES)},
        primary_hypothetical_measured=len(expanded),
        primary_hypothetical_rare_centers=audit.center_count(ref,expanded),
        primary_hypothetical_genus_support=audit.mixed(expanded),
        regional_source_discovery=regional,
        regional_missing_atomic_union_mentions=len(discovery),
        optimistic_all_mentions_measured=len(set(expanded)|discovery),
        optimistic_all_mentions_rare_centers=audit.center_count(ref,set(expanded)|discovery),
        primary_support_panels=panels,optimistic_mention_support_panels=upper,
        adopted_traits=0,origin_changes=0,new_effect_fits=0,
        limits="The 23 earlier archive review leads are not rejoined in this screen; overlaps with them remain unknown. Do not add counts. Regional name mentions are not validated experimental states, only optimistic discovery capacity conditional on source extraction. No species, island or candidate identities exported; no fresh lookups with private names.")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("Primary source overlap and all 32 old support panels verified. Anonymous counts only.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior-bridge","prior-atomic","gran-sabana","paraguana","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    try:
        assert names_in_text("Alpha beta Smith; Alpha betana",{"Alpha beta","Alpha betana","Beta c"})=={"Alpha beta","Alpha betana"}
        assert audit.conservative({"a":{"SC"},"b":{"SC","SI"}},set("ab"),{},set())=={"a":"SC"}
        if a.test_only:print("Name and state guard fixtures passed")
        else:run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Primary source audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
