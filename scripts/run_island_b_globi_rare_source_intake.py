"""GloBI v0.9 global source-led coverage of Article B rare floral profiles.

Audit only; even a cited coordinate/year group is NOT a validated complete
local web. All taxon, reference, locality and provider identities stay inside
original source custody. No target-name queries or raw data uploads.
"""
import argparse,collections,datetime,gzip,json,math,re,traceback
from pathlib import Path
import pandas as pd
from run_island_b_flower_visitor_overlap import traits,binomial
from run_island_b_flower_rarity_visitor_niche import rarity
from run_island_b_upstream_metadata_audit import sha
from island_v2.fd_globi_provider_v09 import PIN,VERSION,RO,RAW,reference,provider,val

N_ROWS=24577183
GEO=("decimalLatitude","decimalLongitude","localityName","eventDateUnixEpoch","eventDate")
EVENT=("sourceOccurrenceId","targetOccurrenceId","eventId","samplingProtocol","samplingEffort","studyId")
DOI=re.compile(r"10\.\d{4,9}/\S+",re.I)

def name(r,p):
    s=binomial(val(r.get(p+"TaxonSpeciesName")))
    g=val(r.get(p+"TaxonGenusName"))
    if s and g and s.split()[0]!=g.casefold():return None
    return s

def coordinate(r):
    try:
        a,b=float(val(r.get("decimalLatitude"))),float(val(r.get("decimalLongitude")))
        if math.isfinite(a) and math.isfinite(b) and -90<=a<=90 and -180<=b<=180 and (a,b)!=(0.,0.):
            return (a,b)
    except (TypeError,ValueError):pass
    return None

def year(r):
    # Exact ISO calendar year or a plausible seconds-based Unix epoch.
    # Do not silently infer time from a publication date or convert ambiguous units.
    v=val(r.get("eventDate"))
    if re.fullmatch(r"\d{4}(?:-\d{2}(?:-\d{2}(?:T\S+)?)?)?",v):
        y=int(v[:4])
        if 1800<=y<=2026:return y
    try:
        t=float(val(r.get("eventDateUnixEpoch")))
        if math.isfinite(t) and -5364662400<=t<1798761600 and t!=0:
            return datetime.datetime.fromtimestamp(t,datetime.timezone.utc).year
    except (TypeError,ValueError,OverflowError,OSError):pass
    return None

def collect(path,tab):
    assert sha(path)==PIN,"source digest mismatch"
    with gzip.open(path,"rt",encoding="utf-8") as f:
        header=f.readline().rstrip("\r\n").split("\t")
    assert set(RAW)<=set(header)
    optional=[k for k in GEO+EVENT if k in header]
    fields=list(dict.fromkeys([*RAW,*optional]))
    n=collections.Counter();stage=collections.defaultdict(set);records=set()
    # Full background, not a selected set of focal plants.
    for chunk in pd.read_csv(path,sep="\t",compression="gzip",dtype=str,usecols=fields,
                             chunksize=250000,low_memory=False):
        n["raw_rows"]+=len(chunk)
        sub=chunk[chunk.interactionTypeId.isin(RO)].fillna("")
        n["explicit_flower_relation_rows"]+=len(sub)
        for r in sub.to_dict("records"):
            v,p,kind=RO[r["interactionTypeId"]]
            if r[p+"TaxonKingdomName"]!="Plantae":
                n["nonplant_or_unknown_plant_kingdom"]+=1;continue
            a=name(r,p)
            if not a:
                n["unresolved_plant_binomial"]+=1;continue
            if a in tab:stage["exact_plant_match"].add(a)
            if r[v+"TaxonKingdomName"]!="Animalia":
                n["nonanimal_or_unknown_visitor_kingdom"]+=1;continue
            b=name(r,v)
            if not b:
                n["unresolved_visitor_binomial"]+=1;continue
            n["strict_species_pair_rows"]+=1
            if a in tab:stage["strict_species_pair"].add(a)
            ref=reference(r);prov=provider(r)
            if not ref or not prov:
                n["missing_reference_or_provider"]+=1;continue
            if ref.startswith("doi:") and not DOI.fullmatch(ref[4:]):
                n["invalid_reference_doi"]+=1;continue
            c=coordinate(r);y=year(r)
            n["strict_cited_rows"]+=1
            if c is not None:n["strict_cited_coordinate_rows"]+=1
            if c is not None and y is not None:n["strict_cited_coordinate_year_rows"]+=1
            if a in tab:
                stage["strict_cited_pair"].add(a)
                if c is not None:stage["strict_cited_coordinate"].add(a)
                if c is not None and y is not None:stage["strict_cited_coordinate_year"].add(a)
                if val(r.get("localityName")):stage["strict_cited_locality_name"].add(a)
            records.add((a,b,ref,prov,kind,c,y))
    assert n["raw_rows"]==N_ROWS,"historical raw row count drift"
    return records,stage,dict(n),optional

def coverage(records,names,tab):
    out={"reference_plants":len(names),"reference_profiles":len({tab[s]["profile"] for s in names})}
    refs=collections.defaultdict(set);visit=collections.defaultdict(set)
    all_refs=set();provs=set();geo=set();dated=set();doi=set();pol=set();flower=set()
    pairs=set()
    for a,b,r,p,k,c,y in records:
        if a not in names:continue
        refs[a].add(r);visit[a].add(b);all_refs.add(r);provs.add(p);pairs.add((a,b))
        if r.startswith("doi:"):doi.add(a)
        if k=="pollination":pol.add(a)
        if k=="flower_visit":flower.add(a)
        if c is not None:geo.add(a)
        if c is not None and y is not None:dated.add(a)
    out.update(cited_plants=len(refs),cited_profiles=len({tab[s]["profile"] for s in refs}),
        plants_with_at_least_three_reference_keys=sum(len(z)>=3 for z in refs.values()),
        distinct_reference_keys=len(all_refs),distinct_provider_labels=len(provs),
        plants_with_doi_reference=len(doi),plants_with_pollination_label=len(pol),
        plants_with_flower_visit_label=len(flower),plants_with_coordinate=len(geo),
        plants_with_coordinate_year=len(dated),unique_documented_plant_visitor_pairs=len(pairs))
    return out

def windows(records,level):
    z=collections.defaultdict(set)
    for a,b,r,p,k,c,y in records:
        if level=="reference":
            key=(r,)
        elif level=="reference_coordinate":
            if c is None:continue
            key=(r,c)
        else:
            if c is None or y is None:continue
            key=(r,c,y)
        z[key].add((a,b))
    return z

def window_summary(z,tab,roster,which):
    names={s for s,v in tab.items() if roster=="original" or v["retained"]}
    rare={s for s in names if tab[s][which]}
    n=collections.Counter();all_plants=set();rare_plants=set();rare_refs=set();matched_plants=set();matched_rare=set();matched_refs=set();matched_rare_refs=set();matched_rows=0;rare_matched_rows=0
    for key,edge in z.items():
        n["all_record_groups"]+=1
        a=collections.defaultdict(set)
        for plant,visitor in edge:a[plant].add(visitor)
        if min(len(a),len({v for b in a.values() for v in b}))<5:continue
        if len({s.split()[0] for s in a})<2:continue
        n["five_by_five_candidate_groups"]+=1
        known=names&set(a)
        rr=rare&known
        if known:n["candidate_groups_with_trait_plant"]+=1;all_plants.update(known)
        if rr:n["candidate_groups_with_rare_plant"]+=1;rare_plants.update(rr);rare_refs.add(key[0])
        # Degree-stratum support only. Even reference/coordinate/year grouping
        # may combine unequal survey efforts; no response variable is evaluated.
        strata=collections.defaultdict(set)
        for s in known:strata[len(a[s])].add(s)
        m=set().union(*(u for u in strata.values() if u&rare and u-rare))
        if m:
            n["candidate_groups_with_rare_degree_match"]+=1
            matched_plants.update(m);matched_rare.update(m&rare)
            matched_rows+=len(m);rare_matched_rows+=len(m&rare)
            matched_refs.add(key[0]);matched_rare_refs.add(key[0])
    result={k:int(n[k]) for k in ("all_record_groups","five_by_five_candidate_groups",
         "candidate_groups_with_trait_plant","candidate_groups_with_rare_plant","candidate_groups_with_rare_degree_match")}
    result.update(trait_plants_in_candidates=len(all_plants),rare_plants_in_candidates=len(rare_plants),
         rare_profiles_in_candidates=len({tab[s]["profile"] for s in rare_plants}),rare_reference_keys_in_candidates=len(rare_refs),
         degree_matched_plant_species=len(matched_plants),degree_matched_plant_genera=len({s.split()[0] for s in matched_plants}),
         degree_matched_rare_species=len(matched_rare),degree_matched_rare_profiles=len({tab[s]["profile"] for s in matched_rare}),
         degree_matched_reference_keys=len(matched_refs),degree_matched_rare_reference_keys=len(matched_rare_refs),
         degree_matched_plant_group_rows=matched_rows,degree_matched_rare_plant_group_rows=rare_matched_rows)
    # This is a generous count gate, NOT admissibility of a complete web.
    result["numerical_binary_support_gate"]=all(result[k]>=v for k,v in (
        ("candidate_groups_with_rare_degree_match",30),("degree_matched_reference_keys",10),
        ("degree_matched_plant_species",50),("degree_matched_plant_genera",20),
        ("degree_matched_plant_group_rows",100),("degree_matched_rare_species",10),
        ("degree_matched_rare_profiles",5),("degree_matched_rare_reference_keys",10)))
    return result

def run(root,v1,source):
    tab,ts=traits(root,v1);r=rarity(tab)
    records,stage,n,optional=collect(source,tab)
    assert records
    by_ref=collections.defaultdict(set)
    for a,b,ref,p,k,c,y in records:by_ref[ref].add(p)
    dup={ref for ref,p in by_ref.items() if len(p)>1}
    strict={z for z in records if z[2] not in dup}
    largest=sorted(collections.Counter(z[3] for z in strict).items(),key=lambda x:(-x[1],x[0]))
    reduced={z for z in strict if not largest or z[3]!=largest[0][0]}
    frames={"all_cited":records,"exclude_crossprovider_reference_collisions":strict,
            "also_omit_largest_archive_label":reduced}
    result={"status":"global_globi_rare_profile_coverage_only_not_local_network_validation",
        "source_version_doi":VERSION,"source_sha256":PIN,"raw_accounting":n,"optional_source_fields_present":optional,
        "trait_reference":ts,"unique_cited_record_tuples":len(records),"distinct_reference_keys":len(by_ref),
        "crossprovider_reference_collisions":len(dup),"largest_archive_fraction_of_uncollided_record_tuples":largest[0][1]/len(strict) if largest else None,
        "coverage":[],"candidate_groups":[],"source_review_required":True,"complete_local_web_validated":False,
        "biological_effects_estimated":0,"protected_identifiers_exported":False,"new_trait_or_origin_labels":0,
        "limits":"Reference keys may identify overlapping studies; source archives may aggregate many studies. Exact coordinates and dates are documentation fields, not evidence of comparable local surveys. Five-by-five and degree-matched groups are source-review leads only. Missing GloBI records do not imply ecological absence. Pollination relation labels are not measured effectiveness. No claims about independent replication across network compilations."}
    for roster in ("original","concordant"):
        names={s for s,z in tab.items() if roster=="original" or z["retained"]}
        for scope in ("all","rare_species","rare_genera"):
            keep=names if scope=="all" else {s for s in names if tab[s][scope]}
            for frame,data in frames.items():
                result["coverage"].append({"roster":roster,"rarity_scope":scope,"provider_frame":frame,
                  **coverage(data,keep,tab),"raw_stage_plant_counts":{k:len(v&keep) for k,v in sorted(stage.items())} if frame=="all_cited" else {}})
    for frame,data in frames.items():
        for level in ("reference","reference_coordinate","reference_coordinate_year"):
            z=windows(data,level)
            for roster in ("original","concordant"):
                for which in ("rare_species","rare_genera"):
                    result["candidate_groups"].append({"provider_frame":frame,"grouping":level,"roster":roster,"rarity_scope":which,
                                                       **window_summary(z,tab,roster,which)})
    assert len(result["coverage"])==18 and len(result["candidate_groups"])==36
    return result

def fixture():
    assert name({"sourceTaxonSpeciesName":"Abca alba","sourceTaxonGenusName":"Abca"},"source")=="abca alba"
    assert name({"sourceTaxonSpeciesName":"Abca sp.1"},"source") is None
    assert coordinate({"decimalLatitude":"0","decimalLongitude":"0"}) is None
    assert coordinate({"decimalLatitude":"1","decimalLongitude":"2"})==(1.,2.)
    assert year({"eventDate":"2022-04-01"})==2022 and year({"eventDateUnixEpoch":"1650000000"})==2022
    assert year({"eventDateUnixEpoch":"1650000000000"}) is None
    tab={"a a":{"profile":("a",),"retained":True,"rare_species":True,"rare_genera":True},
         "b b":{"profile":("b",),"retained":True,"rare_species":False,"rare_genera":False}}
    e={(p,f"v {i}","ref","provider","flower_visit",(1.,2.),2022) for p,i in zip(["a a","b b","c c","d d","e e"],range(5))}
    q=window_summary(windows(e,"reference_coordinate_year"),tab,"original","rare_species")
    assert q["candidate_groups_with_rare_degree_match"]==1 and q["degree_matched_rare_species"]==1
    assert not q["numerical_binary_support_gate"]
    assert not windows({("a a","v v","ref","p","flower_visit",(1.,2.),None)},"reference_coordinate_year")
    print("Exact-name, date, locality and candidate-only matching fixtures passed")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","source","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.source);s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((f for f in reversed(fs) if Path(f.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("GloBI rarity source audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
