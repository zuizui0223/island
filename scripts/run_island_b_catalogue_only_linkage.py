"""Independent catalogue-only reference-number linkage. No new status or GIFT retrieval."""
import argparse, traceback
from pathlib import Path
import run_island_b_origin_dispute_provenance as prov
from island_b_catalogue_bibliography import extract_index

WORKLOAD_SHA="286f8dc774948eb2c6f8b62b06c093757ee4d85c86136c515c9d4fcfc1433686"
INDEX_SHA="de8815a47379e4716c44150f4f6cffac02d9ed7ad682f4f61a1d3b82501d5272"

def run(a):
    previous=prov.sens.read_verified(a.prior_workload,WORKLOAD_SHA)
    prev=prov.sens.read_verified(a.prior_glonaf,prov.sens.PREV_GLO)
    sr=prov.sens.read_verified(a.prior_sensitivity,prov.PREV_SENS)
    candidates,conflicts,cf_native,review,detail=prov.review_details(a.root,a.folder,a.poly,a.pdf,prev)
    assert review==sr["source_review"] and len(conflicts)==len(cf_native)==100
    receipt,removals,_,_=prov.source_triage(a.root,a.pdf,detail,conflicts,review)
    panels=prov.support_budget(a.root,detail,candidates,removals)
    assert receipt==previous["source_triage"] and panels==previous["remaining_support_budget"]
    workload=prov.review_workload(a.root,a.pdf,None,a.poly,detail,candidates,conflicts,panels)
    assert workload==previous["source_review_workload"]
    idx,bib=extract_index(a.pdf)
    assert bib["index_sha256"]==INDEX_SHA
    assert bib["complete_mode_agreement"]=={"column_baselines":649,"column_lines":649,"native":649}
    assert all(bib["anchor_checks"].values()) and bib["numeric_continuations_retained"]==2
    _,proof,rec=prov.catalogue_with_provenance(a.pdf)
    assert all(rec["public_example_checks"].values())
    cat=candidates["catalogue"]
    op={k for k in conflicts if detail["all_cat"].get(k)=="introduced"}
    assert len(cat)==154 and len(op)==18 and not cat&op
    def panel(K,expected_pairs,expected_lists,expected_numbers):
        numbers=set();resolved=0;occ=0
        for i,s in sorted(K):
            p=proof[(s,detail["catmap"][i],"introduced")]
            assert len(p)==1
            n=p[0]["reference_numbers"]
            if n is None:continue
            resolved+=1;occ+=len(n);numbers.update(n)
        assert len(K)==expected_pairs and resolved==expected_lists and len(numbers)==expected_numbers
        assert numbers<=set(idx)
        assert all(str(idx[n]["citation"]).strip() for n in numbers)
        return dict(pairs=len(K),pairs_with_complete_reference_list=resolved,
            pairs_needing_manual_reference_list_review=len(K)-resolved,
            distinct_reference_numbers=len(numbers),matched_nonempty_bibliography_entries=len(numbers),
            reference_number_occurrences=occ),numbers
    x,n1=panel(op,18,18,34);y,n2=panel(cat,154,153,58)
    assert n1<=n2
    result=dict(status="catalogue_only_reference_number_linkage_not_origin_adjudication",
        previous_non_gift_workload_replayed=True,public_index=bib,
        disputed_old_native=x,previously_unresolved_catalogue_exotic=y,
        shared_distinct_reference_numbers=len(n1&n2),
        GIFT_bibliography_retrieved=False,GIFT_citation_identity_tested=False,
        source_text_exported=False,pair_linked_identity_exported=False,
        primary_reference_content_read=False,new_origin_labels=0,new_effect_fit=False,
        limits="Links numbers to verified bibliography entries only. Original source treatments and physical-island origin still require review. Does not satisfy the separate exact historical GIFT citation identity gate.")
    prov.write_json(a.output,result)
    print("Catalogue-only bibliography linkage completed; no protected source identities exported.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-sensitivity","prior-workload","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Catalogue linkage stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
