"""Portable, standard-library checks on the immutable PRSB plant-assembly review.
This checks delivered aggregate estimates, not original observations/model fits.
Never use this receipt as evidence of source rights, author review or approval.
Usage: python verify_plant_assembly_archive.py path/to/downloaded-or-inner.zip
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

OUTER_SHA = "c1327d2468cd670f4fbea2b2d2bb8ee99ac3da1a69a9ba9e0832f6f8ced745a4"
INNER_SHA = "b0954f2501bb197dbccd9c38734a07f85304d0b6f1d280ceeaeb6f669bfc02a6"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def near(a, b, label, atol=1e-10):
    require(math.isclose(float(a), float(b), rel_tol=0, abs_tol=atol), label)


def one(rows, **where):
    matched = [r for r in rows if all(r[k] == str(v) for k, v in where.items())]
    require(len(matched) == 1, "nonunique row: " + str(where))
    return matched[0]


def read_archive(path):
    raw = path.read_bytes()
    if sha(raw) == OUTER_SHA:
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            require(z.testzip() is None and len(z.namelist()) == 1, "outer ZIP")
            raw = z.read(z.namelist()[0])
    require(sha(raw) == INNER_SHA, "not the frozen focused review archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "inner ZIP CRC")
        names = z.namelist()
        require(len(names) == len(set(names)), "duplicate ZIP member")
        manifests = [n for n in names if n.endswith("/REVIEW_MANIFEST.json")]
        require(len(manifests) == 1, "manifest")
        name = manifests[0]
        prefix = name.rsplit("/", 1)[0] + "/"
        manifest = json.loads(z.read(name))
        require(len(manifest["files"]) == 59, "manifest file count")
        require(set(names) == {prefix + n for n in manifest["files"]} | {name},
                "unexpected/missing members")
        data = {}
        for n, spec in manifest["files"].items():
            member = z.read(prefix + n)
            require(len(member) == spec["bytes"] and sha(member) == spec["sha256"],
                    "manifest mismatch: " + n)
            data[n] = member
    return manifest, data


def bh(pvalues):
    ordered = sorted(enumerate(pvalues), key=lambda item: item[1])
    q = [0.0] * len(ordered)
    last = 1.0
    for rank in range(len(ordered), 0, -1):
        i, p = ordered[rank - 1]
        last = min(last, p * len(ordered) / rank)
        q[i] = last
    return q


def verify_plot_sources(files, tables, si):
    """Compare every displayed datum, not only the successful panels."""
    source = json.loads(files["BLINDED_WORKING/FIGURE_SOURCE_DATA.json"])
    s8 = [r for r in tables["Table_S8b_reproductive_conditioning.csv"] if r["scope"] == "all_recorded"]
    by = {(r["roster"], r["score"]): r for r in s8}
    displayed = source["S8b"]["rows"]
    require(len(by) == len(s8) == len(displayed) == 8, "S8b roster")
    require({(r["roster"],r["score"]) for r in displayed} == set(by), "S8b displayed keys")
    require(all(r == by[(r["roster"],r["score"])] for r in displayed), "S8b all values")
    require(sum(r["status"] == "fit" for r in displayed) == 7, "S8b support")
    for r in displayed:
        if r["status"] == "fit":
            require(float(r["ci_low"]) <= float(r["adjusted_beta"]) <= float(r["ci_high"]),
                    "S8b estimate interval")
    def md_rows(title, stop):
        return [[v.strip() for v in line.strip("|").split("|")]
                for line in si.split(title,1)[1].split(stop,1)[0].splitlines()
                if line.startswith("|")][2:]
    def numeric(x):
        return float(x.replace("−","-"))
    def optional(x):
        return None if x == "—" else numeric(x)
    cov = [{"pair":label,"islands":int(n),"joint_pp":numeric(joint),
            "covariance_pp":numeric(total),"between_pp":optional(between),"within_pp":optional(within)}
           for label,n,joint,total,between,within in md_rows(
               "### Table S9b. Joint morphology contrasts","Broad radial-deep block interval")]
    require(len(cov) == 5 and cov == source["S9b"]["rows"], "S9b source values")
    for r in cov:
        if r["between_pp"] is not None:
            near(r["between_pp"]+r["within_pp"],r["covariance_pp"],"S9b partition",.0011)
    fact = [{"region":region,"islands":None if n=="—" else int(n),
             "joint_pp":100*numeric(total),"depth_pp":100*numeric(depth),
             "conditional_symmetry_pp":100*numeric(symmetry)}
            for region,n,total,depth,symmetry in md_rows(
                "### Table S9c. Climate-disjoint radial-deep factorization",
                "In the original mode-specific conditional cohort")]
    require(len(fact)==3 and fact==source["S9c"]["rows"], "S9c source values")
    for r in fact:
        near(r["depth_pp"]+r["conditional_symmetry_pp"],r["joint_pp"],"S9c partition",.00002)
    for k in ("joint_pp","depth_pp","conditional_symmetry_pp"):
        near(fact[1][k]-fact[0][k],fact[2][k],"S9c difference",.00002)
    strict = [r for r in tables["Table_S13d_joint_prediction_all_panels.csv"] if r["scope"]=="strict"]
    by = {(tuple(json.loads(r["pair"])),r["region"]):r for r in strict}
    plotted = source["S13d"]["strict_panels"]
    require(len(by)==len(strict)==len(plotted)==24,"S13d all strict slots")
    require({(tuple(r["pair"]),r["region"]) for r in plotted}==set(by),"S13d plotted keys")
    for r in plotted:
        c = by[(tuple(r["pair"]),r["region"])]
        require(r["status"]==c["status"] and r["islands"]==(int(c["islands"]) if c["islands"] else None),
                "S13d support and roster")
        if c["status"]!="fit":
            require(r["brier"] is None and r["log_loss"] is None and r["slope_error_gain"] is None,
                    "S13d preserve unestimable slots")
            continue
        gains = json.loads(c["gains"])
        require([r["brier"],r["log_loss"]]==gains["block_equal_mean"][:2],"S13d proper scores")
        require(r["both_fixed_fold_lower_positive"]==all(v[0]>0 for v in gains["fixed_fold_range_025_975"][:2]),
                "S13d sensitivity")
        require(r["slope_error_gain"]==json.loads(c["slope_audit"])["association"]["absolute_slope_error_gain"],
                "S13d slope error")
    components=source["S13d"]["colour_symmetry_matched_fallback"]
    require(len(components)==4 and len({r["region"] for r in components})==4,"S13b roster")
    for r in components:
        c=by[(("plain_colour","actinomorphic_symmetry"),r["region"])]
        q=json.loads(c["stratified_or"])["matched_independence"]
        require(r["islands"]==int(c["islands"]),"S13b island count")
        for key,metric in (("brier_components","profile_squared_error"),("log_loss_components","log_loss")):
            require(r[key]==q["metrics"][metric]["block_equal_mean"],"S13b component values")
            near(r[key][0]+r[key][1],r[key][2],"S13b gain identity")
        require(r["genus_equal_joint_increment_brier"]==q["genus_equal_proper_score_gains"][0][1]
                and r["association_slope"]==q["slope_audit"]["association"],"S13b limits")
    fits=[r for r in plotted if r["status"]=="fit"]
    require(len(fits)==19 and sum(r["brier"]>0 and r["log_loss"]>0 for r in fits)==13,
            "S13d positive counts")
    require(sum(r["both_fixed_fold_lower_positive"] for r in fits)==10
            and sum(r["slope_error_gain"]>0 for r in fits)==9,"S13d sensitivity counts")
    require(sum(r["genus_equal_joint_increment_brier"]<0 for r in components)==3,"S13b genus-equal caveat")
    return {"S8b_slots":8,"S8b_fitted":7,"S9b_rows":5,"S9c_rows":3,
            "S13d_strict_slots":24,"S13d_fitted":19,"S13b_colour_symmetry_rows":4,
            "all_displayed_source_values_match":True}


def verify(path):
    manifest, files = read_archive(path)
    tables = {}
    for n, b in files.items():
        if n.startswith("BLINDED_WORKING/AGGREGATE_RESULTS/") and n.endswith(".csv"):
            tables[Path(n).name] = list(csv.DictReader(io.StringIO(b.decode("utf-8"))))
    require(len(tables) == 22 and sum(map(len, tables.values())) == 2291, "aggregate roster")
    require(sum(n.endswith(".pdf") and "_FIGURES/" in n for n in files) == 16,
            "figure roster")

    data = {r["metric"]: int(r["value"]) for r in tables["Table_S1_data_summary.csv"]}
    require(data["analysis_universe"] == 8264 and data["broad_H1_union"] == 4379
            and data["accepted_angiosperm_species"] == 106295 and data["effect_rows"] == 2969,
            "population counts")
    require(data["possible_species_axis_cells"] == 3 * data["accepted_angiosperm_species"],
            "cell denominator")
    require(sum(data[k] for k in ("resolved_flower_colour_cells",
                "resolved_floral_structural_complexity_cells",
                "resolved_reproductive_assurance_cells")) == data["resolved_species_axis_cells"] == 222688,
            "axis totals")

    h1 = tables["Table_S2_H1_traitwise.csv"]
    keys = {(r["evidence_scope"],r["flora_scope"],r["context"],r["outcome"]) for r in h1}
    require(len(keys) == len(h1) == 112, "H1 roster")
    counts = collections.Counter((r["evidence_scope"], r["flora_scope"])
                                 for r in h1 if float(r["p_two_sided"]) < .05)
    require(dict(counts) == {("all","broad"):17, ("all","wcvp"):10,
                             ("direct","broad"):15, ("direct","wcvp"):11}, "H1 nominal counts")
    regions = ["northern_midlatitude","northern_high_latitude","tropical","southern_extratropical"]
    sc = {}
    for evidence in ("all","direct"):
        for flora in ("broad","wcvp"):
            rr = [one(h1,evidence_scope=evidence,flora_scope=flora,context=g,
                      outcome="self_compatibility") for g in regions]
            require(all(float(r["estimate"]) > 0 for r in rr), "SC direction")
            count = sum(float(r["p_two_sided"]) < .05 for r in rr)
            require(count == (4 if evidence == "all" else 3), "SC nominal support")
            sc[evidence + "/" + flora] = {
                "positive_regions": 4, "nominal_p_lt_05_regions": count,
                "northern_midlatitude_p": float(rr[0]["p_two_sided"])}
    for g, sign in ((regions[1],1),(regions[3],-1)):
        r = one(h1,evidence_scope="all",flora_scope="broad",context=g,outcome="shallow_open_tube")
        require(sign * float(r["estimate"]) > 0 and float(r["p_two_sided"]) < .05,
                "contrasting shallow/open broad-All directions")

    h2 = {}
    for scope, fn in (("all","Table_S3a_H2_all_finite_cluster.csv"),
                      ("direct","Table_S3b_H2_direct_finite_cluster.csv")):
        rr = [r for r in tables[fn] if r["response"] != "selfing_core"]
        require(len(rr) == 8, "H2 eight-test family")
        q = bh([float(r["distance_p_finite_cluster_t"]) for r in rr])
        for r, qvalue in zip(rr,q):
            near(qvalue, r["primary_H2b_q_finite_cluster_t"], "H2 BH replay")
        h2[scope] = {r["context"]: float(r["primary_H2b_q_finite_cluster_t"])
                     for r in rr if r["response"] == "generalized_accessible"}
    require(h2["all"][regions[1]] < .05 and h2["all"][regions[2]] < .05
            and h2["direct"][regions[2]] > .05, "H2 scope distinction")

    h3 = one(tables["Table_S5_H3_pollen_limitation.csv"],analysis="primary")
    near(h3["estimate"],.09191043596699681,"H3 estimate")
    near(h3["finite_publication_t_two_sided_p"],.01594350716910782,"H3 p")
    h4 = {}
    for family, estimate, n in (("reproductive_assurance",-.2983005681547416,455),
                                 ("accessibility_generalization",-.295659590051078,143)):
        r = one(tables["Table_S6a_H4_scores.csv"],family=family,analysis="primary")
        near(r["estimate"],estimate,"H4 estimate")
        require(int(r["n_species"]) == n and float(r["finite_publication_t_two_sided_p"]) < .05,
                "H4 sample/support")
        h4[family] = {"estimate":float(r["estimate"]),"species":n,
                      "p":float(r["finite_publication_t_two_sided_p"])}

    depth = tables["Table_S8c_depth_specific_components.csv"]
    for r in depth:
        if r["metric"] != "deep_minus_shallow":
            continue
        d = one(depth,roster=r["roster"],score=r["score"],metric="radial_given_deep")
        s = one(depth,roster=r["roster"],score=r["score"],metric="radial_given_shallow_open")
        near(float(d["beta"]) - float(s["beta"]),r["beta"],"paired depth identity")
    t = one(depth,roster="none",score="none",metric="deep_minus_shallow")
    near(t["beta"],.02762020672544175,"tropical paired slope")
    require(int(t["islands"]) == 257 and int(t["species"]) == 718,"paired cohort")

    # Table S9b is a preserved SI aggregate, not a new raw-data calculation.
    si = files["BLINDED_WORKING/SUPPLEMENTARY_INFORMATION_PLANT_ASSEMBLY_AUTHOR_EDITING.md"].decode("utf-8")
    main = files["BLINDED_WORKING/MANUSCRIPT_PLANT_ASSEMBLY_AUTHOR_EDITING.md"].decode("utf-8")
    plan = json.loads(files["AUTHOR_ONLY/PARENT_REVIEW_RECORDS/FOCUSED_EDIT_PLAN.json"])
    addendum = plan["discussion_genus_covariance_addendum"]
    table = si.split("### Table S9b. Joint morphology contrasts (percentage points)", 1)[1].split("## S9.3", 1)[0]
    row = [line for line in table.splitlines() if line.startswith("| Tropical radial × deep |")]
    require(len(row) == 1 and row[0] == addendum["table_row"], "S9b source row")
    label, n, joint_pp, covariance_pp, between_pp, within_pp = [x.strip() for x in row[0].strip("|").split("|")]
    n = int(n)
    joint_pp, covariance_pp, between_pp, within_pp = [float(x.replace("−","-")) for x in (joint_pp, covariance_pp, between_pp, within_pp)]
    require(n == 666 == addendum["cohort_islands"], "S9b tropical cohort")
    for observed, expected in ((joint_pp,10.989),(covariance_pp,4.018),(between_pp,4.057),(within_pp,-.039)):
        near(observed,expected,"S9b archived estimate")
    near(between_pp + within_pp,covariance_pp,"S9b covariance sum")
    near(between_pp,addendum["between_genus_pp"],"between-genus value")
    near(within_pp,addendum["within_genus_pp"],"within-genus value")
    near(covariance_pp,addendum["covariance_difference_pp"],"covariance difference")
    discussion = main.split("## Discussion",1)[1].split("## References",1)[0]
    require(discussion.count(addendum["sentence"]) == 1
            and f"{between_pp:+.2f} percentage points versus {within_pp:+.2f}".replace("-","−") in addendum["sentence"]
            and "without excluding within-lineage evolution" in addendum["sentence"],
            "S9b discussion sentence and inference boundary")
    require(manifest["audit"]["S12_text_unchanged"] is True
            and manifest["audit"]["body_words"] == 4709
            and manifest["audit"]["abstract_words"] == 185,
            "plant-assembly edition")
    body = main[main.index("## Introduction"):main.index("## References")]
    abstract = main[main.index("## Abstract")+len("## Abstract"):main.index("**Keywords:**")]
    require(len(body.split()) == 4709 and len(abstract.split()) == 185, "word counts")
    require(sum(line.startswith(f"{i}. ") for i,line in enumerate(
        [line for line in main.split("## References",1)[1].split("## Data and Code Availability",1)[0].splitlines()
         if line.strip()],1)) == 34, "reference roster")
    genus_covariance = {"source":"Table S9b, tropical radial × deep",
                        "islands":n,"joint_difference_pp":joint_pp,
                        "covariance_difference_pp":covariance_pp,
                        "between_genus_pp":between_pp,"within_genus_pp":within_pp,
                        "interpretation":"Descriptive covariance partition; not a causal turnover or evolution estimate."}

    plot = verify_plot_sources(files, tables, si)
    identities = 0
    for fn in ("Table_S11d_repertoire_all_panels.csv","Table_S11e_sampling_baseline_all_panels.csv"):
        for r in tables[fn]:
            if all(r[k] not in ("","null","None") for k in ("observed","null_mean","residual")):
                near(float(r["observed"])-float(r["null_mean"]),r["residual"],"repertoire residual")
                identities += 1
    for r in tables["Table_S11f_directional_heterogeneity_all_panels.csv"]:
        near(float(r["directional_mean"])+float(r["heterogeneity"]),r["systematic_distance"],
             "directional partition")
        identities += 1

    recurrence = tables["Table_S13c_matched_recurrence_all_panels.csv"]
    fitted = [r for r in recurrence if r["status"] == "fit"]
    require(len(recurrence) == 60 and len(fitted) == 6 and all(float(r["holm_p"]) == 1 for r in fitted),
            "recurrence gate: no supported family-level separation")
    joint = tables["Table_S13d_joint_prediction_all_panels.csv"]
    strict = [r for r in joint if r["scope"] == "strict" and r["status"] == "fit"]
    require(len(joint) == 120 and len(strict) == 19,"joint prediction roster")
    better = sum(all(x > 0 for x in json.loads(r["gains"])["block_equal_mean"][:2]) for r in strict)
    slope_better = sum(json.loads(r["slope_audit"])["association"]["absolute_slope_error_gain"] > 0
                       for r in strict)
    require((better,slope_better) == (13,9),"joint prediction versus slope result")
    external = tables["Table_S13e_external_prediction_all_panels.csv"]
    require(len(external) == 30 and sum(r["status"]=="fit" for r in external)==5,
            "external panel support")
    require(sum(r["scope"]=="strict_native" and r["status"]=="fit" for r in external)==0,
            "external strict-native not estimable")

    gbif = list(csv.DictReader(io.StringIO(files["BLINDED_WORKING/Table_GBIF_download_citations.csv"].decode())))
    require(len(gbif)==len({r["doi"] for r in gbif})==103,"GBIF DOI roster")
    require(all(r["doi_url"]=="https://doi.org/"+r["doi"] and r["collection_status"]=="collected"
                for r in gbif),"GBIF DOI correspondence")
    require(sum(int(r["n_source_rows"]) for r in gbif)==120388699,"GBIF source-row sum")
    require(sum(int(r["n_rows_retained_after_global_dedup"]) for r in gbif)==112532433,
            "GBIF retained-row sum")
    require(manifest["audit"]["ready_to_submit"] is False,"author-only gate")

    return {"status":"PLANT_ASSEMBLY_AGGREGATE_VERIFICATION_PASS","manifest_files":59,
            "empirical_tables":22,"empirical_table_rows":2291,"figure_pdfs":16,
            "gbif_downloads":103,"population":data,
            "H1_nominal_counts":{"/".join(k):v for k,v in counts.items()},"SC":sc,
            "H2_BH_q_recomputed":h2,"H3_primary":{"estimate":float(h3["estimate"]),
            "p":float(h3["finite_publication_t_two_sided_p"])},"H4_primary":h4,
            "paired_depth_beta":float(t["beta"]),"repertoire_arithmetic_checks":identities,
            "S9b_genus_covariance_partition":genus_covariance,
            "figure_source_checks":plot,
            "S13":{"recurrence_fit":6,"recurrence_supported":0,"strict_joint_fit":19,
                   "both_scores_improved":better,"slope_error_improved":slope_better,
                   "external_fit":5,"strict_native_fit":0},
            "scope":"Archive integrity, aggregate arithmetic and selected main numerical claims only.",
            "not_verified":["Original observations or biological model refits",
                "Offshore H3, atomic H4, complete-three-component H2 and source-pool comparisons beyond the provided aggregate checks",
                "Source permissions, citation context, author verification or editorial acceptance"],
            "ready_to_submit":False}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    result=json.dumps(verify(a.archive),indent=2,sort_keys=True,allow_nan=False)+"\n"
    if a.out:
        a.out.write_text(result,encoding="utf-8")
    print(result,end="")
