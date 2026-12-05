"""Prepare source pointers for explicit, owner-only origin review.

Never invoked by CI; do not upload the output. This command reconstructs the
protected source scope and checks authenticated prior results before writing.
No origin labels are adopted and no biological model is fitted.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import stat
from pathlib import Path
from tempfile import TemporaryDirectory

PRIOR_WORKLOAD_SHA = "20c62bb48b89dc5fe6bf85b9ae04c408ea70b81aa6124ecc2c8fe640e515b350"
INDEX_SHA = "de8815a47379e4716c44150f4f6cffac02d9ed7ad682f4f61a1d3b82501d5272"
CATALOGUE_LINKAGE_SHA = "52814c32129e9cdf7871df46a8c15d7d494b90b17dfb2daca4325321164b1d84"
NON_GIFT_WORKLOAD_SHA = "286f8dc774948eb2c6f8b62b06c093757ee4d85c86136c515c9d4fcfc1433686"

def ensure_private_destination(path, repo):
    if os.environ.get("GITHUB_ACTIONS", "").lower() == "true" or os.environ.get("CI", "").lower() in {"true", "1"}:
        raise ValueError("private review export is disabled in CI")
    if not hasattr(os, "getuid"):
        raise ValueError("POSIX owner/mode verification required")
    path = Path(path).absolute()
    parent = path.parent
    if parent.resolve() != parent or path.exists() or path.is_symlink():
        raise ValueError("use a new directory under an existing nonsymlink private parent")
    st = parent.stat()
    if not stat.S_ISDIR(st.st_mode) or st.st_uid != os.getuid() or stat.S_IMODE(st.st_mode) != 0o700:
        raise ValueError("private parent must be owned by current user and mode 0700")
    repo = Path(repo).resolve()
    # Never write into a checkout or its descendants.
    if path == repo or repo in path.parents or any((p / ".git").exists() for p in (parent, *parent.parents)):
        raise ValueError("private packet cannot be written inside a repository")
    return path

def review_key(island, species):
    return hashlib.sha256(json.dumps([str(island), str(species)], ensure_ascii=False, separators=(",", ":")).encode()).hexdigest()

def write_private_text(path, text):
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    fd = os.open(path, flags, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as f:
        f.write(text)

DECISION_FIELDS = ["review_id", "decision", "reviewer", "review_date", "source_uri",
                   "source_page_or_record", "taxon_scope_verified", "physical_island_scope_verified",
                   "status_assertion_verified", "opposing_evidence_reviewed", "evidence_note"]

def write_packet(out, pairs, references, receipt):
    import io
    keys = [r["review_id"] for r in pairs]
    if len(keys) != len(set(keys)) or not pairs:
        raise ValueError("empty or duplicate review records")
    if any(r.get("decision") != "unreviewed" for r in pairs):
        raise ValueError("review records must be unreviewed")
    refkeys = {r["pointer_id"] for r in references}
    if len(refkeys) != len(references):
        raise ValueError("duplicate bibliography pointers")
    for r in pairs:
        if not set(r["reference_pointer_ids"]) <= refkeys:
            raise ValueError("missing bibliography pointer")
    # Serialize before creating the output directory. No partial results
    # are valid without the manifest written last.
    def jsonl(rows):
        return "".join(json.dumps(r, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n" for r in rows)
    dec = io.StringIO(newline="")
    w = csv.DictWriter(dec, fieldnames=DECISION_FIELDS)
    w.writeheader()
    for r in pairs:
        w.writerow(dict(review_id=r["review_id"], decision="unreviewed"))
    contents = {"pairs.jsonl": jsonl(pairs), "references.jsonl": jsonl(references),
                "decisions.csv": dec.getvalue()}
    manifest = dict(receipt, complete=True, review_records=len(pairs), bibliography_pointers=len(references),
                    origin_labels_adopted=0, decisions_prefilled=0,
                    files={k: hashlib.sha256(v.encode()).hexdigest() for k,v in contents.items()})
    out.mkdir(mode=0o700)
    for name, value in contents.items():
        write_private_text(out / name, value)
    write_private_text(out / "manifest.json", json.dumps(manifest, ensure_ascii=False, sort_keys=True, indent=2)+"\n")

def validate_catalogue_linkage(receipt):
    if receipt.get("status") != "catalogue_only_reference_number_linkage_not_origin_adjudication":
        raise ValueError("wrong linkage receipt")
    assert receipt["previous_non_gift_workload_replayed"] is True
    assert receipt["public_index"]["index_sha256"] == INDEX_SHA
    assert receipt["new_origin_labels"] == 0
    assert receipt["GIFT_citation_identity_tested"] is False
    assert receipt["primary_reference_content_read"] is False
    for panel,pairs,lists,numbers,occ in (
        ("disputed_old_native",18,18,34,243),
        ("previously_unresolved_catalogue_exotic",154,153,58,1694)):
        q=receipt[panel]
        assert q["pairs"]==pairs and q["pairs_with_complete_reference_list"]==lists
        assert q["distinct_reference_numbers"]==q["matched_nonempty_bibliography_entries"]==numbers
        assert q["pairs_needing_manual_reference_list_review"]==pairs-lists
        assert q["reference_number_occurrences"]==occ
    assert receipt["shared_distinct_reference_numbers"]==34

def prepare(a):
    # Validate explicit destination before importing or opening protected data.
    out = ensure_private_destination(a.private_review_dir, Path(__file__).resolve().parents[1])
    import pandas as pd
    import run_island_b_origin_dispute_provenance as prov
    from run_island_b_catalogue_gift_same_source import gift_source_rows
    from island_b_catalogue_bibliography import extract_index

    # Catalogue-only is a distinct documentary pathway, not a bypass of
    # the exact historical GIFT citation identity gate.
    workload_sha = NON_GIFT_WORKLOAD_SHA if a.catalogue_only else PRIOR_WORKLOAD_SHA
    prior = prov.sens.read_verified(a.prior_workload, workload_sha)
    if a.catalogue_only:
        linkage_sha = CATALOGUE_LINKAGE_SHA
        linked = prov.sens.read_verified(a.prior_linkage, linkage_sha)
        validate_catalogue_linkage(linked)
    else:
        linkage_sha = a.prior_linkage_sha256
        linked = prov.sens.read_verified(a.prior_linkage, linkage_sha)
        expected = linked["source_review_workload"]["bibliography_identity_linkage"]
        assert expected["prior_workload_all_fields_replayed"] is True
        assert expected["public_index"]["index_sha256"] == INDEX_SHA
        assert expected["catalogue_opposed_number_matches"] == 34
        assert expected["catalogue_unresolved_number_matches"] == 58
        assert expected["gift_native_reference_ids"] == 3
        assert expected["new_origin_labels"] == 0
    prev = prov.sens.read_verified(a.prior_glonaf, prov.sens.PREV_GLO)
    sr = prov.sens.read_verified(a.prior_sensitivity, prov.PREV_SENS)
    candidates, conflicts, cf_native, review, detail = prov.review_details(a.root, a.folder, a.poly, a.pdf, prev)
    assert review == sr["source_review"] and len(conflicts) == len(cf_native) == 100
    triage, removals, _, _ = prov.source_triage(a.root, a.pdf, detail, conflicts, review)
    panels = prov.support_budget(a.root, detail, candidates, removals)
    if a.catalogue_only:
        assert triage == prior["source_triage"] and panels == prior["remaining_support_budget"]
        result = prov.review_workload(a.root,a.pdf,None,a.poly,detail,candidates,conflicts,panels)
        assert result == prior["source_review_workload"]
    else:
        result = prov.review_workload(a.root, a.pdf, a.gift_dir, a.poly, detail, candidates,
                                      conflicts, panels, a.prior_same, a.prior_gift, True)
        current_link = result.pop("bibliography_identity_linkage")
        assert result == prior["source_review_workload"]
        assert current_link == {k:v for k,v in expected.items() if k != "prior_workload_all_fields_replayed"}

    cat = candidates["catalogue"]
    op = {k for k in conflicts if detail["all_cat"].get(k) == "introduced"}
    assert len(cat) == 154 and len(op) == 18 and not cat & op
    target = cat | op
    idx, bib = extract_index(a.pdf)
    assert bib["index_sha256"] == INDEX_SHA
    _, proof, rec = prov.catalogue_with_provenance(a.pdf)
    assert all(rec["public_example_checks"].values())
    y = detail["y"]
    # An empty GIFT list in catalogue-only mode means not retrieved,
    # never "no contrary evidence". Keep all available GloNAF records.
    if a.catalogue_only:
        assert bib == linked["public_index"]
        gift_refs={};gifts={}
        for K,panel in ((op,"disputed_old_native"),(cat,"previously_unresolved_catalogue_exotic")):
            lists=[proof[(s,detail["catmap"][i],"introduced")] for i,s in sorted(K)]
            assert all(len(z)==1 for z in lists)
            nums=[z[0]["reference_numbers"] for z in lists if z[0]["reference_numbers"] is not None]
            unique=set().union(*map(set,nums))
            expected_panel=linked[panel]
            assert len(nums)==expected_panel["pairs_with_complete_reference_list"]
            assert len(unique)==expected_panel["matched_nonempty_bibliography_entries"]
            assert sum(map(len,nums))==expected_panel["reference_number_occurrences"]
            assert unique<=set(idx)
    else:
        x, refs, _ = gift_source_rows(a.gift_dir, a.poly, target)
        gift_refs = refs.set_index(refs.ref_ID.astype(str)).ref_long.to_dict()
        gifts = dict(tuple((k,g)) for k,g in x.groupby(["island_id","accepted_species"]))
    assert detail["rf"].id.astype(str).is_unique
    glonaf_refs = detail["rf"].set_index(detail["rf"].id.astype(str)).reference.to_dict()
    glonafs = dict(tuple((k,g)) for k,g in y.groupby(["island_id","accepted_species"]))
    records = []
    citations = {}
    def pointer(prefix, key, citation, **meta):
        key = str(key)
        cid = prefix + ":" + key
        item = dict(pointer_id=cid, provider=prefix, reference_key=key, citation=str(citation), **meta)
        if cid in citations and citations[cid] != item:
            raise ValueError("conflicting bibliography identity")
        citations[cid] = item
        return cid
    def fields(row, names):
        # pd.NA and NaN must remain missing rather than becoming truthy flags.
        return {k:None if pd.isna(row[k]) else str(row[k]) for k in names if k in row.index}

    for k in sorted(target):
        i, species = k
        place = detail["catmap"][i]
        p = proof[(species, place, "introduced")]
        assert len(p) == 1
        p = p[0]
        nums = p["reference_numbers"]
        ids = []
        for n in nums or ():
            q = idx[n]
            ids.append(pointer("catalogue", n, q["citation"], physical_bibliography_page=q["page"]))
        gift_rows = []
        for _, row in gifts.get(k, pd.DataFrame()).iterrows():
            ref = str(row.ref_ID)
            fields0 = fields(row, ("list_ID","entity_ID","ref_ID","genus","species_epithet","subtaxon",
                                "native","naturalized","quest_native","questionable",
                                "recovered_origin","recovered_note","strong_old_geometry","raw_exact"))
            if ref in gift_refs and str(gift_refs[ref]).strip():
                fields0["reference_pointer_id"] = pointer("GIFT",ref,gift_refs[ref])
                ids.append(fields0["reference_pointer_id"])
            gift_rows.append(fields0)
        glonaf_rows = []
        for _, row in glonafs.get(k, pd.DataFrame()).iterrows():
            ref = str(row.ref_id)
            fields0 = fields(row, ("region_id","list_id","ref_id","taxon_orig","taxon_corrected",
                                 "naturalized_explicit_id","casuals_listed","cultivated_listed",
                                 "strong","strict_list","raw_name_exact","reference_class"))
            if ref in glonaf_refs and str(glonaf_refs[ref]).strip():
                fields0["reference_pointer_id"] = pointer("GloNAF",ref,glonaf_refs[ref])
                ids.append(fields0["reference_pointer_id"])
            glonaf_rows.append(fields0)
        records.append(dict(review_id=review_key(i,species), island_id=str(i), accepted_species=str(species),
                            physical_island_name=place, original_origin_status=detail["orig"][k],
                            review_group="disputed_old_native" if k in op else "unresolved_catalogue_exotic",
                            catalogue_pointer=dict(physical_treatment_start_page=p["pdf_page"],
                                catalogue_reported_status="introduced", strict_reference_numbers=list(nums) if nums is not None else None,
                                reference_list_requires_manual_read=nums is None,
                                source_pdf_sha256=rec["source_sha256"]),
                            gift_source_rows=gift_rows, glonaf_source_rows=glonaf_rows,
                            gift_source_review_state="not_retrieved_requires_review" if a.catalogue_only else "retrieved_not_adjudicated",
                            reference_pointer_ids=sorted(set(ids)), decision="unreviewed",
                            note="Review the actual named-island clause and cited sources. Bibliography association does not itself certify origin."))
    assert len(records) == 172
    receipt = dict(scope="owner_only_local_review_pointers", original_parent=928, reference_species=2234,
                   disputed_old_native=18, unresolved_catalogue_exotic=154, all_other_disputes_not_adjudicated=82,
                   other_unresolved_union_candidates_not_in_packet=259, public_bibliography_index_sha256=INDEX_SHA,
                   prior_workload_sha256=workload_sha, prior_linkage_sha256=linkage_sha,
                   review_mode="catalogue_only" if a.catalogue_only else "exact_gift_and_catalogue",
                   gift_citation_identity_tested=not a.catalogue_only,
                   opposing_gift_evidence_review_required=True,
                   primary_reference_content_read=False, no_effect_fit=True)
    write_packet(out, records, [citations[k] for k in sorted(citations)], receipt)
    # No names, paths or linked identifiers in standard output.
    print("Owner-only review packet created: 172 unreviewed records; zero origin labels adopted.")

def fixture():
    # Synthetic records only, no access to protected data.
    with TemporaryDirectory() as tmp:
        parent = Path(tmp)
        parent.chmod(0o700)
        out = parent / "packet"
        # Explicit production directory guard must reject CI before any data read.
        env = os.environ.get("GITHUB_ACTIONS")
        old_ci = os.environ.get("CI")
        try:
            os.environ.pop("GITHUB_ACTIONS", None)
            os.environ.pop("CI", None)
            assert ensure_private_destination(out, parent/"checkout") == out
            for bad in (parent/"checkout"/"packet", parent):
                try:ensure_private_destination(bad, parent/"checkout")
                except (ValueError, FileNotFoundError):pass
                else:raise AssertionError("unsafe private destination accepted")
            os.environ["GITHUB_ACTIONS"]="true"
            try:ensure_private_destination(out, parent/"checkout")
            except ValueError:pass
            else:raise AssertionError("private export accepted in CI")
        finally:
            for key,value in (("GITHUB_ACTIONS",env),("CI",old_ci)):
                if value is None:os.environ.pop(key,None)
                else:os.environ[key]=value
        pairs = [dict(review_id="fixture", reference_pointer_ids=["catalogue:1"], decision="unreviewed")]
        refs = [dict(pointer_id="catalogue:1", citation="Synthetic source")]
        write_packet(out, pairs, refs, {})
        assert stat.S_IMODE(out.stat().st_mode) == 0o700
        assert all(stat.S_IMODE(p.stat().st_mode) == 0o600 for p in out.iterdir())
        m = json.loads((out/"manifest.json").read_text())
        assert m["origin_labels_adopted"] == 0 and m["complete"]
        assert all(hashlib.sha256((out/k).read_bytes()).hexdigest()==v for k,v in m["files"].items())
        with (out/"decisions.csv").open() as f:
            d = next(csv.DictReader(f))
        assert d["decision"] == "unreviewed" and not d["reviewer"] and not d["source_uri"]
        for bad in (pairs+pairs,[dict(pairs[0],decision="native")],[dict(pairs[0],reference_pointer_ids=["missing"])]):
            try:write_packet(parent/"reject",bad,refs,{})
            except ValueError:pass
            else:raise AssertionError("invalid private review input accepted")
        assert not (parent/"reject").exists()

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--test-only", action="store_true")
    p.add_argument("--catalogue-only", action="store_true",help="Use the independently authenticated catalogue-only receipt; GIFT remains unreviewed")
    for k in ("root","folder","poly","pdf","gift-dir","prior-glonaf","prior-sensitivity","prior-same","prior-gift","prior-workload","prior-linkage","private-review-dir"):
        p.add_argument("--"+k, type=Path)
    p.add_argument("--prior-linkage-sha256")
    a=p.parse_args()
    fixture()
    if a.test_only:
        print("Synthetic private review packet fixtures passed")
        return
    common=("root","folder","poly","pdf","prior_glonaf","prior_sensitivity","prior_workload","prior_linkage","private_review_dir")
    extra=("gift_dir","prior_same","prior_gift","prior_linkage_sha256")
    if any(getattr(a,k) is None for k in common):
        p.error("all common source paths and private destination required")
    if a.catalogue_only:
        if any(getattr(a,k) is not None for k in extra):
            p.error("catalogue-only mode uses pinned catalogue receipt and no GIFT inputs")
    elif any(getattr(a,k) is None for k in extra):
        p.error("full review requires exact historical GIFT inputs and linkage SHA256")
    try:prepare(a)
    except Exception as e:
        # Do not leak protected records through exception tracebacks.
        import traceback
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Private review stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None

if __name__ == "__main__":
    main()
