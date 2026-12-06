"""Replay frozen DoPI v2 candidates and audit their original-source readiness.

No ecological outcome, source-ID export, selected-taxon query or new label.
The full public EuPPollNet release is a second source for exact study/location
readback, not independent replication or confirmation of sampling completeness.
"""
import argparse,collections,hashlib,json,math,os,re,stat,traceback
from pathlib import Path
from run_island_b_dopi_rare_evidence_intake import (
    stream,clean,colkey,normname,eclass,identity,evidence_count,survey_all,fixture as intake_fixture)
from run_island_b_globi_rare_source_intake import coordinate,year,window_summary
from run_island_b_flower_visitor_overlap import traits,load_public,prepare,components,DOI

# Official DoPI Datasheet Notes, Table 1 row G: DO = direct observation;
# PA = pollen analysis. The v2 README still uses DO. Exact source codes only:
# https://www.sussex.ac.uk/lifesci/ebe/dopi/example_data/dopi_example_dataset.zip
# Only explicitly observational method labels qualify in this metadata screen.
# Pollen-only or mixed methods are not silently treated as observations.
OBS=frozenset(("do","observation","observations","observed","direct observation","direct observations",
    "visual observation","visual observations","field observation","field observations",
    "flower visitation","flower visit","flower visits","visitation","observed visitation",
    "visitation observation","visitation observations","flower visitor observation",
    "flower visitor observations","timed observation","timed observations",
    "direct visitation observation","direct visitation observations","flower visiting",
    "flower visitor survey","flower visitor surveys","flower visitation survey","flower visitation surveys"))
POLLEN=frozenset(("pa","pollen","pollen analysis","pollen identification","pollen sampling",
    "pollen load","pollen loads","pollen load analysis","pollen grain analysis",
    "pollen microscopy","pollen dna analysis","pollen metabarcoding","pollen dna metabarcoding"))
def method_label(s):
    return clean(s).casefold()
def method_class(s):
    s=method_label(s)
    if not s:return "missing"
    if s in OBS:return "explicit_observation"
    if s in POLLEN:return "pollen_only_label"
    if "pollen" in s:return "mixed_or_other_pollen_method"
    return "other_unresolved_method"
def key_ok(k):
    return k[1] is not None and k[2] is not None
def admitted(r):
    a=normname(r["plantspecies"]);b=normname(r["pollinatorspecies"])
    if not a or not b or not evidence_count(r["interactions"]):return None
    ref=identity(r)
    if not ref:return None
    k=eclass(r["pollination"])
    c=coordinate({"decimalLatitude":r["latitude"],"decimalLongitude":r["longitude"]})
    y=year({"eventDate":clean(r["year"])})
    ps=clean(r["plantsurvey"]).casefold();vs=clean(r["pollinatorsurvey"]).casefold()
    return a,b,ref,"v2",k,c,y,ps=="all" and vs=="all"
def matches(edges,tab,roster="original",which="rare_genera"):
    a=collections.defaultdict(set)
    for p,v in edges:a[p].add(v)
    if len(a)<5 or len(set().union(*a.values()))<5 or len({p.split()[0] for p in a})<2:return set()
    z=collections.defaultdict(set)
    for p in set(a)&set(tab):
        if roster=="original" or tab[p]["retained"]:z[len(a[p])].add(p)
    rare={p for p in tab if tab[p][which]}
    return set().union(*(v for v in z.values() if v&rare and v-rare))
def summary(edges,tab,roster="original",which="rare_genera"):
    return window_summary(edges,tab,roster,which)
def select(edges,tab,roster="original",which="rare_genera"):
    return {k for k,v in edges.items() if matches(v,tab,roster,which)}
def all_counts(edges):
    return {"groups":len(edges),"links":sum(len(v) for v in edges.values())}
def partition_by_metadata(g,tab):
    # g[group][(plant,visitor)] = metadata tuples. All labels originate
    # from the authenticated full publisher data. One link can have multiple
    # documented methodologies and scopes. Never count replicated rows twice.
    fr={k:{} for k in ("positive","all_all","explicit_observation","observation_all_all",
                      "whole_group_all_all","whole_group_observation_all_all")}
    for key,edges in g.items():
        fr["positive"][key]=set(edges)
        for label,fn in (
            ("all_all",lambda x:x[1] and x[2]),
            ("explicit_observation",lambda x:x[0]=="explicit_observation"),
            ("observation_all_all",lambda x:x[0]=="explicit_observation" and x[1] and x[2])):
            e={p for p,meta in edges.items() if any(fn(x) for x in meta)}
            if e:fr[label][key]=e
        meta=set().union(*edges.values())
        if all(x[1] and x[2] for x in meta):
            fr["whole_group_all_all"][key]=set(edges)
        if all(x[0]=="explicit_observation" and x[1] and x[2] for x in meta):
            fr["whole_group_observation_all_all"][key]=set(edges)
    return fr
def subset_stats(frames,tab,fixed):
    out=[]
    for label,e in frames.items():
        for roster in ("original","concordant"):
            for which in ("rare_species","rare_genera"):
                s=select(e,tab,roster,which);same=s&fixed
                restricted={k:e[k] for k in fixed if k in e}
                out.append({"frame":label,"roster":roster,"rarity_scope":which,
                    "full_frame":summary(e,tab,roster,which),
                    "fixed_37_frame":summary(restricted,tab,roster,which),
                    "matched_groups_overlap_with_original_37":len(same),
                    "matched_groups_not_in_original_37":len(s-fixed)})
    return out
def review_metadata(g,fr,fixed,tab):
    # No identities, per-group rows, or rare-selected titles exported.
    m=collections.Counter();sc=collections.Counter();ec=collections.Counter();month=collections.Counter()
    label_counts=collections.Counter();scope_combo=collections.Counter()
    for key in fixed:
        meta=set().union(*g[key].values())
        m.update({x[0] for x in meta})
        def public_scope(s):return s if s in ("all","group","single species","") else "[unrecognized]"
        scope_combo.update({public_scope(x[5])+" / "+public_scope(x[6]) for x in meta})
        sc["any_all_all_metadata"]+=any(x[1] and x[2] for x in meta)
        sc["all_records_all_all"]+=all(x[1] and x[2] for x in meta)
        sc["mixed_scope_metadata"]+=len({(x[5],x[6]) for x in meta})>1
        sc["mixed_method_class_metadata"]+=len({x[0] for x in meta})>1
        sc["any_explicit_observation"]+=any(x[0]=="explicit_observation" for x in meta)
        sc["all_explicit_observation"]+=all(x[0]=="explicit_observation" for x in meta)
        sc["all_explicit_observation_and_all_all"]+=all(x[0]=="explicit_observation" and x[1] and x[2] for x in meta)
        sc["any_missing_method"]+=any(x[0]=="missing" for x in meta)
        sc["doi_reference"]+=key[0].startswith("doi:")
        sc["citation_or_url_reference"]+=not key[0].startswith("doi:")
        ec.update({x[3] for x in meta})
        label_counts.update({x[4] if x[4] in OBS|POLLEN or not x[4] else "[other literal label withheld]" for x in meta})
        vals={x[7] for x in meta if x[7]}
        month["any_event_month"]+=bool(vals)
        month["multiple_event_months"]+=len(vals)>1
        month["missing_month_metadata"]+=any(not x[7] for x in meta)
    return {"group_metadata_counts":dict(sc),"method_class_group_counts_nonexclusive":dict(m),
            "method_label_group_counts_nonexclusive":dict(label_counts),
            "survey_scope_pair_group_counts_nonexclusive":dict(scope_combo),
            "evidence_class_group_counts_nonexclusive":dict(ec),"event_month_counts":dict(month)}

DIAGNOSTIC_DISTANCE_BINS=("exact_0_km","gt_0_le_0_01_km","gt_0_01_le_0_1_km",
                          "gt_0_1_le_1_km","gt_1_le_10_km","gt_10_km")
DIAGNOSTIC_COUNT_FIELDS=(
    "exact_reference_doi_groups","raw_source_study_row_groups","raw_same_event_year_groups",
    "raw_exact_coordinate_any_year_groups","raw_exact_coordinate_event_year_groups",
    "raw_groups_with_valid_coordinates","raw_groups_with_invalid_or_sentinel_coordinates",
    "raw_same_year_groups_with_valid_coordinates","raw_same_year_groups_with_invalid_or_sentinel_coordinates",
    "raw_groups_with_unparsed_event_year","eligible_source_study_unit_groups",
    "eligible_same_event_year_groups","eligible_exact_coordinate_any_year_groups",
    "eligible_exact_coordinate_event_year_groups","raw_exact_key_lost_after_eligibility_groups",
    "eligible_same_year_groups_with_valid_coordinates",
    "eligible_same_year_groups_with_invalid_or_sentinel_coordinates",
    "eligible_same_year_groups_without_valid_coordinates","eligible_no_same_year_unit_groups",
    "same_doi_year_groups_with_any_shared_link",
    "same_doi_year_groups_with_dopi_links_subset_of_one_eligible_unit")
def diagnostic_coordinate(latitude,longitude):
    try:a,b=float(latitude),float(longitude)
    except (TypeError,ValueError):return None
    if not (math.isfinite(a) and math.isfinite(b) and -90<=a<=90 and -180<=b<=180):return None
    return None if (a,b)==(0.,0.) else (a,b)
def haversine_km(a,b):
    if a==b:return 0.
    p,q=math.radians(a[0]),math.radians(b[0])
    d=math.sin((q-p)/2)**2+math.cos(p)*math.cos(q)*math.sin(math.radians(b[1]-a[1])/2)**2
    d=min(1.,max(0.,d))
    return 6371.0088*2*math.atan2(math.sqrt(d),math.sqrt(1-d))
def diagnostic_distance_bin(distance):
    assert math.isfinite(distance) and distance>=0
    if distance==0:return DIAGNOSTIC_DISTANCE_BINS[0]
    for upper,label in zip((.01,.1,1.,10.),DIAGNOSTIC_DISTANCE_BINS[1:5]):
        if distance<=upper:return label
    return DIAGNOSTIC_DISTANCE_BINS[-1]
def crosswalk_diagnostic(raw,ds,by,fixed,edges):
    """Anonymous failure-stage counts for the fixed cohort; never admit nearby units."""
    import pandas as pd
    studies=set().union(*(ds.get(k[0],set()) for k in fixed))
    q=raw.loc[raw.Study_id.isin(studies),["Study_id","Date","Latitude","Longitude"]].copy()
    # Match prepare() exactly, including rejection of bare-year Date strings.
    q["event_year"]=pd.to_numeric(q.Date.str.extract(r"^(\d{4})-",expand=False),errors="coerce")
    for field in ("Latitude","Longitude"):q[field]=pd.to_numeric(q[field],errors="coerce")
    raw_by=collections.defaultdict(set)
    for study,_,a,b,y in q.itertuples(index=False,name=None):
        raw_by[study].add((None if pd.isna(y) else int(y),diagnostic_coordinate(a,b)))
    eligible_by=collections.defaultdict(list)
    for (study,c,y),units in by.items():
        if study in studies:
            eligible_by[study].extend((y,c,e) for e,_ in units)
    n=collections.Counter();bins=collections.Counter();refs=set()
    for ref,c,y in fixed:
        st=ds.get(ref,set())
        if not st:continue
        n["exact_reference_doi_groups"]+=1;refs.add(ref)
        r=set().union(*(raw_by[s] for s in st))
        ry={(yy,cc) for yy,cc in r if yy==y}
        raw_exact=(y,c) in r
        n["raw_source_study_row_groups"]+=bool(r)
        n["raw_same_event_year_groups"]+=bool(ry)
        n["raw_exact_coordinate_any_year_groups"]+=any(cc==c for _,cc in r)
        n["raw_exact_coordinate_event_year_groups"]+=raw_exact
        n["raw_groups_with_valid_coordinates"]+=any(cc is not None for _,cc in r)
        n["raw_groups_with_invalid_or_sentinel_coordinates"]+=any(cc is None for _,cc in r)
        n["raw_same_year_groups_with_valid_coordinates"]+=any(cc is not None for _,cc in ry)
        n["raw_same_year_groups_with_invalid_or_sentinel_coordinates"]+=any(cc is None for _,cc in ry)
        n["raw_groups_with_unparsed_event_year"]+=any(yy is None for yy,_ in r)
        e=[unit for s in st for unit in eligible_by[s]]
        ey=[(cc,links) for yy,cc,links in e if yy==y]
        eligible_exact=any(cc==c for cc,_ in ey)
        assert not eligible_exact or raw_exact
        n["eligible_source_study_unit_groups"]+=bool(e)
        n["eligible_same_event_year_groups"]+=bool(ey)
        n["eligible_exact_coordinate_any_year_groups"]+=any(cc==c for _,cc,_ in e)
        n["eligible_exact_coordinate_event_year_groups"]+=eligible_exact
        n["raw_exact_key_lost_after_eligibility_groups"]+=raw_exact and not eligible_exact
        coords={diagnostic_coordinate(*cc) for cc,_ in ey}
        valid=coords-{None}
        n["eligible_same_year_groups_with_valid_coordinates"]+=bool(valid)
        n["eligible_same_year_groups_with_invalid_or_sentinel_coordinates"]+=None in coords
        n["eligible_same_year_groups_without_valid_coordinates"]+=bool(ey) and not valid
        n["eligible_no_same_year_unit_groups"]+=not ey
        if valid:bins[diagnostic_distance_bin(min(haversine_km(c,cc) for cc in valid))]+=1
        A=edges[(ref,c,y)]
        n["same_doi_year_groups_with_any_shared_link"]+=any(A&links for _,links in ey)
        n["same_doi_year_groups_with_dopi_links_subset_of_one_eligible_unit"]+=any(A<=links for _,links in ey)
    assert sum(bins.values())==n["eligible_same_year_groups_with_valid_coordinates"]
    assert (n["eligible_same_year_groups_with_valid_coordinates"]+
            n["eligible_same_year_groups_without_valid_coordinates"]+
            n["eligible_no_same_year_unit_groups"])==n["exact_reference_doi_groups"]
    return {"candidate_groups":len(fixed),"doi_matched_reference_keys":len(refs),
        "counts":{k:int(n[k]) for k in DIAGNOSTIC_COUNT_FIELDS},
        "minimum_same_doi_year_eligible_unit_distance_group_counts":{k:int(bins[k]) for k in DIAGNOSTIC_DISTANCE_BINS},
        "event_year_rule":"Same leading YYYY- extraction from Date as prepare(); no bare-year or publication-year substitution.",
        "coordinate_rule":"Finite numeric latitude/longitude in range, excluding the (0,0) sentinel for this diagnostic only. Existing prepare() eligibility is unchanged. Valid/invalid group counts can overlap.",
        "distance_rule":"Minimum haversine distance over eligible literal network units in the same DOI and parsed event year; mean Earth radius 6371.0088 km. Bin upper bounds are inclusive.",
        "link_rule":"Shared-link and containment counts use one prepare()-eligible unit in the same DOI and event year, irrespective of location or distance; links are never pooled across units.",
        "limits":"Fixed-cohort diagnostic only. No per-group identities or distances exported. Same-DOI/year link counts do not pool links across units, admit approximate matches, establish unit identity or independence, validate sampling completeness, or estimate an effect."}

def crosswalk(work,fixed,edges,tab):
    import pandas as pd
    pins=load_public(work)
    raw=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
    meta=pd.read_csv(work/"Metadata.csv",dtype=str).fillna("")
    mp=components(meta)
    # Build exact DOI->study from complete publisher metadata, before
    # selecting the private candidate group. No DOI is sent externally.
    ds=collections.defaultdict(set)
    for s,h in meta.groupby("Study_id",sort=True):
        for v in h.DOI:
            for m in DOI.finditer(v):ds["doi:"+m.group().casefold().rstrip(".,;")].add(s)
    net,flow=prepare(raw,meta)
    by=collections.defaultdict(list)
    # Retain literal source Network_id, not merged site-year windows.
    for key,h in net.groupby(["Study_id","Network_id","year","Latitude","Longitude"],sort=True):
        study,nid,y,a,b=key
        e=set(h[["plant","visitor"]].itertuples(index=False,name=None))
        by[(study,(float(a),float(b)),int(y))].append((e,bool(h.broad.all())))
    n=collections.Counter();refs=collections.defaultdict(set);comp=set()
    for k in fixed:
        ref,c,y=k
        st=ds.get(ref,set())
        if st:n["exact_reference_doi_groups"]+=1;refs["exact_reference_doi"].add(ref)
        if len(st)>1:n["doi_maps_to_multiple_studies_groups"]+=1
        x=[(s,e,b) for s in st for e,b in by.get((s,c,y),[])]
        if not x:continue
        n["exact_doi_coordinate_year_groups"]+=1;refs["exact_doi_coordinate_year"].add(ref)
        if len(x)>1:n["multiple_literal_networks_at_exact_key_groups"]+=1
        A=edges[k]
        if any(A&e for s,e,b in x):n["groups_with_any_shared_link"]+=1
        if any(A<=e for s,e,b in x):n["groups_with_dopi_positive_links_subset_of_one_source_web"]+=1
        if any(A==e for s,e,b in x):n["groups_with_identical_link_sets_to_one_source_web"]+=1
        if any(b and A<=e for s,e,b in x):n["groups_with_dopi_links_subset_of_one_broad_scope_web"]+=1
        if any(matches(e,tab) for s,e,b in x):
            n["groups_with_rare_degree_match_in_one_literal_network"]+=1
            refs["rare_degree_match_in_literal_network"].add(ref)
            comp.update(mp[s] for s,e,b in x if matches(e,tab))
    diagnostic=crosswalk_diagnostic(raw,ds,by,fixed,edges)
    assert diagnostic["counts"]["exact_reference_doi_groups"]==n["exact_reference_doi_groups"]
    assert diagnostic["counts"]["eligible_exact_coordinate_event_year_groups"]==n["exact_doi_coordinate_year_groups"]
    return {"source_pins":pins,"source_intake":flow,"source_literal_network_units":sum(len(v) for v in by.values()),
        "candidate_groups":len(fixed),"counts":{k:int(n[k]) for k in (
            "exact_reference_doi_groups","doi_maps_to_multiple_studies_groups",
            "exact_doi_coordinate_year_groups","multiple_literal_networks_at_exact_key_groups",
            "groups_with_any_shared_link","groups_with_dopi_positive_links_subset_of_one_source_web",
            "groups_with_identical_link_sets_to_one_source_web",
            "groups_with_dopi_links_subset_of_one_broad_scope_web",
            "groups_with_rare_degree_match_in_one_literal_network")},
        "reference_counts":{k:len(refs[k]) for k in (
            "exact_reference_doi","exact_doi_coordinate_year","rare_degree_match_in_literal_network")},
        "provenance_components_for_literal_network_degree_match":len(comp),
        "exact_key_diagnostic":diagnostic,
        "limits":"Same DOI and coordinates/year may still refer to different sampling units, or recompiled observations. Exact link readback is not primary-paper scope verification. This is not independent evidence or a fit."}
def write_private_queue(dest,fixed,g,fr,tab,refmeta):
    # Optional OWNER-LOCAL mode only; never used by Actions. No data in git,
    # artifacts or stdout. Directory must be new, under owner-private parent.
    dest=dest.absolute();parent=dest.parent
    assert not dest.exists() and not dest.is_symlink() and parent.is_dir()
    assert parent==parent.resolve() and parent.stat().st_uid==os.getuid()
    assert stat.S_IMODE(parent.stat().st_mode)&0o077==0
    assert not any((p/".git").exists() for p in (parent,*parent.parents))
    old=os.umask(0o077)
    try:
        dest.mkdir(mode=0o700)
        rows=[]
        for i,key in enumerate(sorted(fixed),1):
            ref,c,y=key;meta=set().union(*g[key].values())
            m=matches(fr["positive"][key],tab)
            rows.append({"private_review_number":i,"reference_key":ref,"publication_metadata":sorted(refmeta.get(ref,set())),
                 "coordinates":c,"event_year":y,"literal_method_labels":sorted({x[4] for x in meta}),
                 "survey_scopes":sorted({(x[5],x[6]) for x in meta}),
                 "matched_rare_species":sorted(p for p in m if tab[p]["rare_genera"]),
                 "matched_nonrare_species":sorted(p for p in m if not tab[p]["rare_genera"]),
                 "candidate_in_all_all_matched_frame":bool(key in fr["all_all"] and matches(fr["all_all"][key],tab)),
                 "original_protocol_review":{"source_access":"","source_locator":"","observation_method":"",
                    "sampling_unit_and_period":"","plant_scope":"","visitor_scope":"",
                    "local_background_completeness":"","overlap_or_duplicate_study":"","decision":"","reason":""}})
        with (dest/"private_dopi_review_queue.json").open("x") as f:json.dump(rows,f,indent=2);f.write("\n")
        with (dest/"manifest.json").open("x") as f:json.dump({"scope":"owner-private review, no label adoption","groups":len(rows),
             "source_sha256":"b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"},f);f.write("\n")
    finally:os.umask(old)

def run(root,v1,source,work,private_dir=None):
    tab,ts=traits(root,v1);it,pins=stream(source,"v2")
    assert pins["sha256"]=="b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
    g=collections.defaultdict(lambda:collections.defaultdict(set));tuples=set()
    methods=collections.Counter();n=collections.Counter();refmeta=collections.defaultdict(set)
    for df in it:
        df.columns=[colkey(k) for k in df.columns]
        n["raw_rows"]+=len(df)
        for r in df.to_dict("records"):
            label=method_label(r["methodology"]);methods[label]+=1
            z=admitted(r)
            if not z:continue
            n["strict_cited_rows"]+=1;tuples.add(z)
            p,v,ref,_,k,c,y,allall=z
            if k not in ("1","2","3") or c is None or y is None:continue
            ps=clean(r["plantsurvey"]).casefold();vs=clean(r["pollinatorsurvey"]).casefold()
            key=(ref,c,y)
            g[key][(p,v)].add((method_class(label),ps=="all",vs=="all",k,label,ps,vs,clean(r.get("month",""))))
            if private_dir is not None:
                refmeta[ref].add((clean(r.get("publication","")),clean(r.get("doi","")),clean(r.get("articleurl",""))))
    assert n["raw_rows"]==676900 and n["strict_cited_rows"]==532935 and len(tuples)==200374
    frames=partition_by_metadata(g,tab)
    pos=summary(frames["positive"],tab);aa=summary(frames["all_all"],tab)
    assert [pos[k] for k in ("all_record_groups","five_by_five_candidate_groups","candidate_groups_with_rare_degree_match",
        "degree_matched_reference_keys","degree_matched_plant_species","degree_matched_rare_species","degree_matched_plant_group_rows")]==[10177,2801,37,20,114,11,193]
    assert [aa[k] for k in ("all_record_groups","five_by_five_candidate_groups","candidate_groups_with_rare_degree_match",
        "degree_matched_reference_keys","degree_matched_plant_species","degree_matched_rare_species","degree_matched_plant_group_rows")]==[2237,943,25,12,92,10,141]
    fixed=select(frames["positive"],tab);all_all=select(frames["all_all"],tab)
    assert len(fixed)==37 and len(all_all)==25
    # Digest commits to identities without releasing them. No hash of individual
    # keys is exported. Full digest is only an internal cohort replay receipt.
    frozen=hashlib.sha256(json.dumps(sorted(fixed),separators=(",",":")).encode()).hexdigest()
    result={"status":"dopi_v2_source_metadata_and_euppollnet_readback_not_primary_protocol_adjudication",
      "source_pins":pins,"trait_reference":ts,"raw_accounting":dict(n),"unique_cited_tuples":len(tuples),
      "whole_publisher_method_label_counts":dict(methods),"method_label_class_map":{k:method_class(k) for k in methods},
      "fixed_candidate_group_count":37,"fixed_candidate_reference_key_count":20,"fixed_cohort_digest":frozen,
      "all_all_intersection":{"positive_groups":len(fixed),"all_all_groups":len(all_all),"common_groups":len(fixed&all_all),
           "positive_only_groups":len(fixed-all_all),"all_all_only_groups":len(all_all-fixed)},
      "fixed_candidate_metadata":review_metadata(g,frames,fixed,tab),
      "panels":subset_stats(frames,tab,fixed),"euppollnet_readback":crosswalk(work,fixed,frames["positive"],tab),
      "original_primary_papers_reviewed":0,"complete_local_web_validated":False,"biological_effects_estimated":0,
      "protected_identifiers_exported":False,"new_trait_or_origin_labels":0,
      "limits":"Metadata screen only. Explicit observed-method labels and all/all are insufficient to prove local sampling completeness. Missing/unrecognized or mixed methods are not promoted. Site-year keys may collapse survey units. Numerical support is not study independence. Same-source EuPPollNet matches do not establish independent observations. Owner-local review queue is optional; never uploaded."}
    if private_dir is not None:write_private_queue(private_dir,fixed,g,frames,tab,refmeta)
    return result
def crosswalk_diagnostic_fixture():
    import pandas as pd
    assert diagnostic_coordinate("51.0000","1.000")== (51.,1.)
    for c in (("NaN","1"),("inf","1"),("91","1"),("1","181"),("0","0")):
        assert diagnostic_coordinate(*c) is None
    assert haversine_km((51.,1.),(51.,1.))==0
    assert math.isclose(haversine_km((0.,1.),(0.,2.)),111.1950802335329,abs_tol=1e-9)
    assert math.isclose(haversine_km((0.,179.9),(0.,-179.9)),22.2390160467,abs_tol=1e-8)
    for d,label in zip((0.,.01,.1,1.,10.,10.001),DIAGNOSTIC_DISTANCE_BINS):
        assert diagnostic_distance_bin(d)==label
    for d,label in zip((.010001,.100001,1.000001,10.000001),DIAGNOSTIC_DISTANCE_BINS[2:]):
        assert diagnostic_distance_bin(d)==label
    keys=[("doi:a",(51.,1.),2020),("doi:b",(52.,2.),2021),
          ("doi:c",(53.,3.),2022),("doi:d",(54.,4.),2023),
          ("doi:empty",(55.,5.),2024),("doi:unmapped",(56.,6.),2025)]
    ds={r:{r+"-study"} for r,_,_ in keys[:-1]}
    raw=pd.DataFrame([
        ("doi:a-study","2020-06-01","51.0000","1.000"),
        ("doi:a-study","2020-06-01","51","1.0001"),
        ("doi:b-study","2021","52","2"),
        ("doi:b-study","2020-06-01","52","2"),
        ("doi:c-study","2022-06-01","NaN","3"),
        ("doi:c-study","2022-06-01","53","3"),
        ("doi:c-study","2022-06-01","0","0"),
        ("doi:d-study","2023-06-01","54","4"),
        ("doi:d-study","2023-06-01","54","4.1")],
        columns=["Study_id","Date","Latitude","Longitude"])
    link=("fixture plant","fixture visitor");other=("fixture plant","second visitor")
    edges={k:{link} for k in keys};edges[keys[3]]={link,other}
    by={
        ("doi:a-study",(51.,1.0001),2020):[({link},True)],
        ("doi:b-study",(52.,2.),2020):[({link},True)],
        ("doi:c-study",(0.,0.),2022):[(set(),True)],
        ("doi:d-study",(54.,4.),2023):[({link},True)],
        ("doi:d-study",(54.,4.1),2023):[({other},True)]}
    out=crosswalk_diagnostic(raw,ds,by,set(keys),edges);n=out["counts"]
    expected={"exact_reference_doi_groups":5,"raw_source_study_row_groups":4,
        "raw_same_event_year_groups":3,"raw_exact_coordinate_any_year_groups":4,
        "raw_exact_coordinate_event_year_groups":3,"raw_groups_with_unparsed_event_year":1,
        "raw_same_year_groups_with_invalid_or_sentinel_coordinates":1,
        "eligible_same_event_year_groups":3,"eligible_exact_coordinate_event_year_groups":1,
        "raw_exact_key_lost_after_eligibility_groups":2,
        "eligible_same_year_groups_with_valid_coordinates":2,
        "eligible_same_year_groups_without_valid_coordinates":1,"eligible_no_same_year_unit_groups":2,
        "same_doi_year_groups_with_any_shared_link":2,
        "same_doi_year_groups_with_dopi_links_subset_of_one_eligible_unit":1}
    assert all(n[k]==v for k,v in expected.items())
    bins=out["minimum_same_doi_year_eligible_unit_distance_group_counts"]
    assert bins==dict(zip(DIAGNOSTIC_DISTANCE_BINS,(1,1,0,0,0,0)))
    empty=crosswalk_diagnostic(raw,{},by,set(keys),edges)
    assert set(empty["counts"])==set(DIAGNOSTIC_COUNT_FIELDS) and not any(empty["counts"].values())
    assert not any(empty["minimum_same_doi_year_eligible_unit_distance_group_counts"].values())
    assert "doi:a" not in json.dumps(out) and "fixture plant" not in json.dumps(out)
    print("Anonymous raw/eligible key, year, coordinate and distance diagnostics passed")
def fixture():
    intake_fixture()
    crosswalk_diagnostic_fixture()
    assert method_class("DO")=="explicit_observation"
    assert method_class("PA")=="pollen_only_label"
    assert method_class("DO/PA")=="other_unresolved_method"
    assert method_class("Pollen DNA analysis")=="pollen_only_label"
    assert method_class("Direct observation")=="explicit_observation"
    assert method_class("Pollen analysis")=="pollen_only_label"
    assert method_class("Observation and pollen analysis")=="mixed_or_other_pollen_method"
    assert method_class("NA")=="missing"
    # Mixed metadata at a link may qualify in row-filtered but not
    # whole-group all/all or observational frame.
    key=("r",(1.,2.),2020);pair=("a a","b b")
    g={key:{pair:{("explicit_observation",True,True,"3","observation","all","all","6"),
                   ("pollen_only_label",False,True,"2","pollen","group","all","7")}}}
    f=partition_by_metadata(g,{})
    assert key in f["positive"] and key in f["observation_all_all"] and key not in f["whole_group_all_all"]
    print("Metadata frame, mixed-method and whole-group safeguards passed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","source","work","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--owner-private-review-dir",type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            if a.owner_private_review_dir and os.environ.get("GITHUB_ACTIONS")=="true":raise ValueError("private queue forbidden in Actions")
            q=run(a.root,a.v1,a.source,a.work,a.owner_private_review_dir)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((f for f in reversed(fs) if Path(f.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("DoPI candidate review stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None

