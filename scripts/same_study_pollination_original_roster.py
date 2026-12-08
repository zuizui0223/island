"""Same-study three-treatment compatibility census; no biological estimate.

Public source data only. Treatment cells are accessed only for missingness;
no numerical outcomes are parsed or returned. This is a distinct estimand
from the closed independent-trait validation. All matches are candidates.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import re
import unicodedata
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from pathlib import Path

from last_pollination_function_carrier_census import obtain, reader

GLOPL_SHA = "264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de"
METRICS = {"fruit_set": ("fs", "FS"), "seeds_per_flower": ("spfl", "SPFL")}
MISSING = {"", "na", "nan", "n/a", "null", "none", "-", ".", "nd"}


def norm(s):
    return " ".join(str(s or "").casefold().replace("_", " ").split())


def present(s):
    return norm(s) not in MISSING


def coord(s, bound):
    try:
        v = Decimal(str(s).strip())
        if v.is_finite() and -bound <= v <= bound:
            return v
    except (InvalidOperation, ValueError):
        pass
    return None


def year(s):
    try:
        y = Decimal(str(s).strip())
        if y.is_finite() and y == y.to_integral_value() and 1800 <= y <= 2026:
            return int(y)
    except (InvalidOperation, ValueError):
        pass
    return None


def words(s):
    s = unicodedata.normalize("NFKD", norm(s))
    s = "".join(c for c in s if not unicodedata.combining(c))
    return set(re.findall(r"[^\W\d_]{3,}", s, re.UNICODE)) - {
        "and", "the", "al", "journal", "ecology", "biology", "botany", "plant",
        "science", "annals", "new", "research", "international", "review"
    }


def geo_key(lat, lon):
    a, b = coord(lat, 90), coord(lon, 180)
    return None if a is None or b is None else (a, b)


def base_key(species, lat, lon, pubyear):
    g, y = geo_key(lat, lon), year(pubyear)
    if not present(species) or g is None or y is None:
        return None
    return (norm(species), *g, y)


def gstudy(r):
    doi = norm(r["DOI"])
    if present(doi):
        return ("doi", doi)
    return ("author_year", norm(r["Author"]), year(r["Year"]))


def summarize(pairs, site_dist):
    g_rows = {g["i"] for _, g in pairs}
    r_rows = {r["i"] for r, _ in pairs}
    sites = {g["site"] for _, g in pairs}
    studies = {g["study"] for _, g in pairs}
    taxa = {g["key"][0] for _, g in pairs}
    offshore = [(r, g) for r, g in pairs if site_dist.get(g["site"]) == "offshore"]
    offs = {g["site"] for _, g in offshore}
    return {
        "candidate_pairs": len(pairs), "rodger_rows": len(r_rows), "glopl_rows": len(g_rows),
        "plant_strings": len(taxa), "glopl_study_keys": len(studies), "exact_sites": len(sites),
        "offshore_pairs": len(offshore), "offshore_sites": len(offs),
        "offshore_plant_strings": len({g["key"][0] for _, g in offshore}),
        "offshore_study_keys": len({g["study"] for _, g in offshore}),
        "sites_not_in_corrected_geography": len(sites - set(site_dist)),
    }


def only_unique(pairs):
    rc = Counter(r["i"] for r, _ in pairs)
    gc = Counter(g["i"] for _, g in pairs)
    return [(r, g) for r, g in pairs if rc[r["i"]] == gc[g["i"]] == 1]


def run(glopl, geography):
    raw = glopl.read_bytes()
    if hashlib.sha256(raw).hexdigest() != GLOPL_SHA:
        raise ValueError("GloPL source hash mismatch")
    rd = csv.DictReader(io.StringIO(raw.decode("latin-1"), newline=""))
    required = {"Author", "Year", "DOI", "Species_accepted_names", "Latitude", "Longitude",
                "population", "year_of_study", "Level_of_Supplementation", "Emasculated_treatment",
                "Additional_Treatment_Information"}
    for _, gm in METRICS.values():
        required |= {f"Natural_X_{gm}", f"Sup_X_{gm}", f"Bagout_X_{gm}"}
    if not required.issubset(rd.fieldnames or []):
        raise ValueError("GloPL schema mismatch")
    gindex = defaultdict(list)
    ng = 0
    for i, r in enumerate(rd):
        ng += 1
        k = base_key(r["Species_accepted_names"], r["Latitude"], r["Longitude"], r["Year"])
        if k is None:
            continue
        gindex[k].append({
            "i": i, "key": k, "site": k[1:3], "study": gstudy(r),
            "author": r["Author"], "doi": r["DOI"], "population": r["population"],
            "author_words": words(r["Author"]), "study_year": year(r["year_of_study"]),
            "population_documented": present(r["population"]),
            "level": norm(r["Level_of_Supplementation"]),
            "emasculation": norm(r["Emasculated_treatment"]),
            "additional_treatment": present(r["Additional_Treatment_Information"]),
            "available": {m: {
                "O": present(r[f"Natural_X_{gm}"]),
                "X_sup": present(r[f"Sup_X_{gm}"]),
                "X_bagout": present(r[f"Bagout_X_{gm}"]),
            } for m, (_, gm) in METRICS.items()},
        })
    data, rodger_sha = obtain("rodger")
    rr, codec = reader(data)
    required = {"source.dataset", "study", "year.publication", "year.study.estimate",
                "taxon", "latitude", "longitude", "taxon.population.code"}
    for rm, _ in METRICS.values():
        required |= {f"auto.{rm}.x", f"open.{rm}.x"}
    if not required.issubset(rr.fieldnames or []):
        raise ValueError("Rodger schema mismatch")
    pairs = []
    nr = 0
    source_counts = Counter()
    source_key_counts = Counter()
    for i, r in enumerate(rr):
        nr += 1
        source = norm(r["source.dataset"])
        source_counts[source] += 1
        k = base_key(r["taxon"], r["latitude"], r["longitude"], r["year.publication"])
        if k is None:
            continue
        source_key_counts[source] += 1
        if source != "glopl":
            continue
        row = {"i": i, "key": k, "study_words": words(r["study"]),
               "citation": r["study"], "population_code": r["taxon.population.code"],
               "study_year_estimate": year(r["year.study.estimate"]),
               "population_documented": present(r["taxon.population.code"]),
               "available": {m: {"A": present(r[f"auto.{rm}.x"]),
                                 "O": present(r[f"open.{rm}.x"])}
                             for m, (rm, _) in METRICS.items()}}
        pairs.extend((row, g) for g in gindex.get(k, []))
    # Exact coordinate pair only. Corrected positive-distance sites are not verified islands.
    site_dist = {}
    with geography.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            k = geo_key(row["latitude"], row["longitude"])
            d = coord(row["spherical_distance_km"], 50000)
            if k is None or d is None:
                continue
            lab = "offshore" if d > 0 else "zero"
            if k in site_dist and site_dist[k] != lab:
                raise ValueError("conflicting geographic source rows")
            site_dist[k] = lab
    author = [(r, g) for r, g in pairs if r["study_words"] & g["author_words"]]
    year_compatible = [(r, g) for r, g in author if
                       r["study_year_estimate"] is not None and
                       r["study_year_estimate"] == g["study_year"]]
    stages = {
        "exact_name_coordinate_publication_year": summarize(pairs, site_dist),
        "plus_author_token_candidate": summarize(author, site_dist),
        "plus_equal_recorded_estimated_year": summarize(year_compatible, site_dist),
    }
    metrics = {}
    for m in METRICS:
        def complete(p, kind):
            return [(r, g) for r, g in p
                    if all(r["available"][m].values()) and g["available"][m]["O"]
                    and g["available"][m][kind]]
        # Presence alone does not establish that O arms or experimental populations coincide.
        p = complete(pairs, "X_sup")
        q = complete(author, "X_sup")
        y = complete(year_compatible, "X_sup")
        metrics[m] = {
            "optimistic_exact_key_complete_unbagged_supplement": summarize(p, site_dist),
            "author_candidate_complete": summarize(q, site_dist),
            "year_compatible_complete": summarize(y, site_dist),
            "unique_among_all_author_candidates_complete":
                summarize(complete(only_unique(author), "X_sup"), site_dist),
            "unique_among_all_year_candidates_complete":
                summarize(complete(only_unique(year_compatible), "X_sup"), site_dist),
            "bagged_outcross_separate_not_substitute": summarize(complete(author, "X_bagout"), site_dist),
        }
    # Select precisely the previous strict candidate roster. No outcome values used.
    candidate = [(r,g) for r,g in only_unique(year_compatible)
                 if all(r["available"]["fruit_set"].values()) and
                 g["available"]["fruit_set"]["O"] and g["available"]["fruit_set"]["X_sup"]]
    if len(candidate) != 75 or len({g["key"][0] for _,g in candidate}) != 54 or len({g["study"] for _,g in candidate}) != 30:
        raise ValueError("strict candidate roster differs from frozen census")
    roster = [{"rodger_index":r["i"],"glopl_index":g["i"],
                "plant":g["key"][0],"latitude":str(g["site"][0]),"longitude":str(g["site"][1]),
                "publication_year":g["key"][3],"experimental_year":g["study_year"],
                "rodger_citation":r["citation"],"glopl_author":g["author"],"glopl_doi":g["doi"],
                "rodger_population_code":r["population_code"],"glopl_population":g["population"],
                "supplementation_level":g["level"],"emasculation":g["emasculation"],
                "additional_treatment_flag":g["additional_treatment"]}
               for r,g in candidate]
    # The first stage is an upper bound for the fixed exact-key strategy;
    # no original-study identity or design compatibility is certified.
    primary = metrics["fruit_set"]["optimistic_exact_key_complete_unbagged_supplement"]
    return {
        "strict_candidate_metadata_only": roster,
        "glopl_sha256": GLOPL_SHA, "rodger_sha256": rodger_sha, "rodger_codec": codec,
        "geography_sha256": hashlib.sha256(geography.read_bytes()).hexdigest(),
        "glopl_rows": ng, "rodger_rows": nr, "rodger_source_counts": dict(source_counts),
        "rodger_complete_metadata_keys_by_source": dict(source_key_counts),
        "metadata_stages": stages, "metrics": metrics,
        "fixed_primary_support": {"plant_strings_minimum": 50, "study_keys_minimum": 30,
                                  "geographic_islands_per_regime_minimum": 50,
                                  "geographic_blocks_per_regime_minimum": 10},
        "primary_global_exact_key_upper_bound_passes":
            primary["plant_strings"] >= 50 and primary["glopl_study_keys"] >= 30,
        "primary_offshore_site_upper_bound_can_reach_50":
            primary["offshore_sites"] >= 50,
        "verified_same_experiments": False, "independent_replication": False,
        "numeric_outcomes_parsed": False, "fit_performed": False,
    }


def self_test():
    assert geo_key("1.0", "-0.00") == geo_key("1", "0")
    assert geo_key("NaN", "0") is None
    assert year("2012.0") == 2012 and year("2012.5") is None
    assert base_key("A_a", "1", "2", "2012") == base_key("A a", "1.0", "2", "2012.0")
    assert "garcia" in words("García et al.")
    a = {"i": 1}
    b = {"i": 2}
    c = {"i": 3}
    assert only_unique([(a, b), (a, c)]) == []
    assert only_unique([(a, b)]) == [(a, b)]
    assert present("0") and not present("NA")
    print("synthetic metadata and uniqueness gates passed")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--glopl", type=Path)
    p.add_argument("--geography", type=Path)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.self_test:
        self_test()
        return
    if not all((a.glopl, a.geography, a.out)):
        p.error("glopl, geography and out required")
    d = run(a.glopl, a.geography)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k:v for k,v in d.items() if k!="strict_candidate_metadata_only"}, sort_keys=True))
    print(json.dumps({"strict_candidate_rows":len(d["strict_candidate_metadata_only"])},sort_keys=True))


if __name__ == "__main__":
    main()
