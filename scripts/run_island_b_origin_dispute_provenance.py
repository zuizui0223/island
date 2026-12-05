"""100 origin disputes: source provenance triage, never new origin adoption.

The two replay functions below are copied from the verified source-assisted
and catalogue modules; only provenance return values are added.
"""
from __future__ import annotations
import argparse,hashlib,json,re,unicodedata,traceback
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
import geopandas as gpd
import fitz
# The verified import shim pins the historical matcher and current reference.
import run_island_b_source_assisted_sensitivity as sens
import island_b_status_frame_core as old
import run_island_b_glonaf_priority_status as gl
from run_island_b_native_status_budget import load,genera
from run_island_b_priority_gift_source import priorities
from run_island_b_source_available_support import choose
from run_island_b_west_indies_catalogue import (boundary_test,sha,lines_on_page,boundary,HEAD,RANK,
    extend_reference_only,distribution_fields,references,FIELD,norm,status_clauses,PUBLIC_TEST)
from island_v2.gift_floristic_status_match import (match_gift_islands_to_gshhg,prepare_list_metadata,
    classify_gift_status)
PREV_SENS="d4800796e10d08f5dd64d8e0f8d893c8370526db8cf764dba9f458b2ed1fe509"
def norm_geo(s):
    return re.sub(r"[^a-z0-9]","",unicodedata.normalize("NFKD",str(s).casefold()).encode("ascii","ignore").decode())
def clean_cite(s):
    return " ".join(unicodedata.normalize("NFKD",str(s).casefold()).encode("ascii","ignore").decode().split())
def summary_counts(values):
    return {str(k):int(v) for k,v in Counter(values).items()}
def sha256(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def pairs(df):return set(zip(df.island_id,df.accepted_species))

def review_details(root,folder,poly,pdf,prev):
    receipt=gl.verify_files(folder)
    assert receipt==prev["source_files"]
    data={k:gl.table(folder,k) for k in ("flora2","taxon_wcvp","list","reference","region")}
    audit={}
    fl,ts=gl.public_join(data,audit,folder)
    assert len(fl)==340759
    assert audit["key_audit"]==prev["key_audit"]
    tx,ls,rf,reg=(ts[k] for k in ("taxon_wcvp","list","reference","region"))
    q,u,f,_=priorities(root)
    d,_=load(root)
    eligible=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(eligible)==42
    geo=gpd.read_file(poly).to_crs(4326)
    assert len(geo)==8265 and geo.island_id.is_unique and set(f.island_id)<=set(geo.island_id)
    cat,entries,catmap=gl.catalogue(q,u,f,geo,pdf)
    all_f=f[f.island_id.isin(eligible.key)].copy()
    all_cat={};cat_conflict=set()
    for row in all_f.itertuples():
        place=catmap.get(row.island_id)
        if place is None:continue
        key=(row.island_id,row.accepted_species)
        vals={v for pl,v in entries.get(row.accepted_species,set()) if pl==place}
        if len(vals)==1:all_cat[key]=next(iter(vals))
        elif len(vals)>1:cat_conflict.add(key)
    refs=gl.bibliography(rf)
    assert dict(Counter(refs.values()))==prev["reference_class_counts"]
    maps,gm=gl.map_regions(folder,reg,geo,eligible)
    assert gm==prev["geometry"]
    mp=maps[["entity_ID","island_id","strong"]].rename(columns={"entity_ID":"region_id"})
    mp["region_id"]=mp.region_id.map(gl.idstr)
    x=fl[fl.region_id.isin(mp.region_id)].merge(mp,on="region_id",validate="many_to_one")
    fields=["id","region_id","ref_id","taxon_group_id","naturalized_explicit_id","casuals_listed","cultivated_listed"]
    x=x.merge(ls[fields].rename(columns={"id":"list_id","region_id":"list_region","ref_id":"list_ref"}),on="list_id",validate="many_to_one")
    assert x.region_id.eq(x.list_region).all() and x.ref_id.eq(x.list_ref).all()
    fields=["id","taxa_accepted","wcvp_taxon_status","wcvp_taxon_rank","accepted_plant_name_id","taxon_corrected","taxon_orig","taxa_and_authors_accepted"]
    x=x.merge(tx[fields].rename(columns={"id":"taxon_wcvp_id"}),on="taxon_wcvp_id",validate="many_to_one")
    good=x.wcvp_taxon_status.str.casefold().eq("accepted")&x.wcvp_taxon_rank.str.casefold().eq("species")&x.accepted_plant_name_id.ne("")&x.accepted_plant_name_id.ne("NA")&x.taxa_accepted.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+")
    x=x[good].copy()
    x["accepted_species"]=x.taxa_accepted
    x["exact_source_name"]=x.taxon_corrected.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_corrected.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["raw_name_exact"]=x.taxon_orig.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_orig.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["strict_list"]=x.naturalized_explicit_id.eq("1")&x.casuals_listed.eq("0")&x.cultivated_listed.eq("0")&x.taxon_group_id.isin(["1","2","3"])
    x["reference_class"]=x.ref_id.map(refs)
    # Only source-linked, exact original-roster pairs in the analysis.
    y=x.merge(all_f[["island_id","accepted_species","origin_status"]],on=["island_id","accepted_species"],how="inner",validate="many_to_one")
    scopes={"broad":y,"strong_strict":y[y.strong&y.strict_list],
            "strong_strict_exact":y[y.strong&y.strict_list&y.exact_source_name]}
    sets={k:set(zip(z.island_id,z.accepted_species)) for k,z in scopes.items()}
    orig={(r.island_id,r.accepted_species):r.origin_status for r in all_f.itertuples()}
    unknown={k for k,v in orig.items() if v=="unresolved"}
    cat_u={k:v for k,v in all_cat.items() if k in unknown}
    cat_i={k for k,v in cat_u.items() if v=="introduced"}
    assert len(cat_u)==171 and len(cat_i)==154
    cat_i_all={k for k,v in all_cat.items() if v=="introduced"}
    cat_n_all={k for k,v in all_cat.items() if v=="native"}
    # Replay the previous per-scope union and support exactly before applying
    # the more conservative all-scope conflict exclusion.
    replay={}
    for k,oldname in (("broad","broad_geometry"),("strong_strict","strong_strict_list"),("strong_strict_exact","strong_strict_exact_source_name")):
        gu=sets[k]&unknown
        conflict={z for z in gu if cat_u.get(z)=="native"}
        union=(cat_i|gu)-conflict
        cnt=Counter(z[0] for z in union)
        for n in (10,15):
            t=eligible[(eligible.g>=n)&(eligible.donor>=n)]
            hyp=t[((t.r+t.key.map(cnt).fillna(0))*2>=t.t)]
            prior=next(a for a in prev["all_eligible_union_panels"] if a["scope"]==oldname+"__all_references__introduced_only" and a["n"]==n and a["resolved_percent"]==50)
            assert len(gu)==prior["glonaf_unique_candidate_rows"] and len(conflict)==prior["conflicting_candidate_rows"]
            assert old.support(hyp)==prior["hypothetical_all_candidate_support"]
            replay[f"{k}_n{n}"]=old.support(hyp)
    broad_conflict=cat_n_all&sets["broad"]
    excluded=broad_conflict|cat_conflict
    candidates={"original":set(),"catalogue":cat_i-excluded,
         "broad_union":(cat_i|(sets["broad"]&unknown))-excluded,
         "strong_strict_union":(cat_i|(sets["strong_strict"]&unknown))-excluded,
         "strong_strict_exact_union":(cat_i|(sets["strong_strict_exact"]&unknown))-excluded,
         "agreement_only":(cat_i&sets["strong_strict_exact"])-excluded}
    assert all(v<=unknown for v in candidates.values())
    known_conflicts={k for k,v in orig.items() if (v=="native" and k in (cat_i_all|sets["broad"])) or (v=="introduced" and k in cat_n_all)}
    known_strict={k for k,v in orig.items() if (v=="native" and k in (cat_i_all|sets["strong_strict_exact"])) or (v=="introduced" and k in cat_n_all)}
    assert not known_conflicts&unknown
    cf_native={k for k in known_conflicts if orig[k]=="native"}
    # Check previously reported priority-specific discordance.
    gl_known={k for k in sets["broad"] if orig[k]!="unresolved" and k[0] in set(q.key)}
    assert sum(orig[k]=="native" for k in gl_known)==prev["known_priority_labels_disagree"]
    assert sum(orig[k]=="introduced" for k in gl_known)==prev["known_priority_labels_agree"]
    # Source-level provenance: distinguish corrected-name exactness from raw
    # verbatim-name exactness and independent provider vs underlying reference.
    source_summary=dict(previous_support_replay=replay,all_broad_source_conflicts_on_unknown=int(len(broad_conflict&unknown)),
         within_catalogue_conflicts_on_unknown=int(len(cat_conflict&unknown)),
         all_known_disputed_rows=len(known_conflicts),all_known_disputed_native_rows=len(cf_native),
         all_known_disputed_introduced_rows=len(known_conflicts-cf_native),
         strict_known_disputed_rows=len(known_strict),strict_known_disputed_native_rows=sum(orig[k]=="native" for k in known_strict),
         strong_strict_raw_name_exact_source_rows=int((y.strong&y.strict_list&y.raw_name_exact).sum()),
         candidate_counts={k:len(v) for k,v in candidates.items()},
         source_review_scope="positive provider record, exact accepted name, verified geometry/list/reference; not independent proof of physical-island origin")
    return candidates,known_conflicts,cf_native,source_summary,dict(y=y,all_f=all_f,all_cat=all_cat,catmap=catmap,maps=maps,rf=rf,ls=ls,reg=reg,orig=orig,sets=sets,eligible=eligible)

def exact_reference_numbers(value):
    """Accept only an entire, unambiguous numeric reference list."""
    value=norm(value).strip()
    if not re.fullmatch(r"[1-9][0-9]*(?:\s*[,;]\s*[1-9][0-9]*)*\s*\.?",value):
        return None
    return tuple(sorted(set(int(v) for v in re.findall(r"[0-9]+",value))))

def reference_number_fixture():
    assert exact_reference_numbers("1, 23; 456.")==(1,23,456)
    assert exact_reference_numbers("23, 23")== (23,)
    for v in ("", "0", "7–9", "7a", "see 7", "7 (8)", "7 8", "7,"):
        assert exact_reference_numbers(v) is None

def catalogue_with_provenance(pdf):
    boundary_test()
    doc=fitz.open(pdf)
    assert len(doc)==1221 and sha(pdf)=="14f844558530245bcfe67a3b1bde2bbc3f75820b1b60ccc0ee4d7e62d5ce042e"
    front=" ".join(doc[i].get_text() for i in range(min(10,len(doc))))
    if "Catalogue of Seed Plants of the West Indies" not in front or "Acevedo" not in front:
        raise ValueError("wrong_document")
    counts=Counter();res=defaultdict(set);examples={};pages_by_record={};proof=defaultdict(list)
    # Printed catalogue pp.1–947 are physical pages 29–975 inclusive.
    columns=[]
    for pn in range(28,975):
        for ci,col in enumerate(lines_on_page(doc[pn])):
            columns.append((pn,ci,col))
    for ci,(pn,_,col) in enumerate(columns):
        stops=[i for i,row in enumerate(col) if boundary(row)]
        for j,i in enumerate(stops):
            _,_,txt,bold=col[i]
            m=HEAD.match(bold)
            if not m or "=" in txt or RANK.search(txt) or re.search(r"\b(?:sensu|non|auct\.)\b",txt,re.I):continue
            name=m[1]
            end=stops[j+1] if j+1<len(stops) else len(col)
            block=[x[2] for x in col[i:end]]
            counts["accepted_heading_candidates"]+=1
            extended=False
            if end==len(col) and ci+1<len(columns):
                block,extended=extend_reference_only(block,columns[ci+1][2])
            dist=distribution_fields(block);refs=references(block)
            if len(dist)!=1 or len(refs)!=1 or refs[0]<=dist[0]:continue
            k=dist[0];stop=next((a for a in range(k+1,len(block)) if FIELD.match(block[a])),len(block))
            if stop>refs[0]:continue
            distribution=norm(" ".join(block[k:stop]).removeprefix("Distribution:"))
            if not distribution or len(distribution)>2500:continue
            counts["distribution_and_reference_treatments"]+=1
            counts["immediate_boundary_reference_continuations" if extended else "same_column_distribution_and_reference"]+=1
            st=set(status_clauses(distribution))
            for a in st:
                res[name].add(a)
                reference_start=block[refs[0]]
                ref_value=re.sub(r'^References?:\s*','',reference_start).strip()
                ref_end=next((j for j in range(refs[0]+1,len(block)) if FIELD.match(block[j])),len(block))
                ref_full=norm(" ".join([ref_value]+block[refs[0]+1:ref_end]))
                proof[(name,*a)].append(dict(pdf_page=pn+1,reference_field_nonempty=bool(ref_value),reference_starts_numeric=bool(re.search(r'\d',ref_value)),continuation=extended,reference_numbers=exact_reference_numbers(ref_full)))
            if st:counts["explicit_named_island_treatments"]+=1
            if name in PUBLIC_TEST:
                examples[name]=list(sorted(st))
                pages_by_record[name]=pn+1
    ok={k:tuple(v) in res.get(k,set()) for k,v in PUBLIC_TEST.items()}
    return res,proof,dict(page_count=len(doc),layout_counts=dict(counts),public_example_checks=ok,
                    public_example_pdf_pages=pages_by_record,source_sha256=sha(pdf),source_bytes=pdf.stat().st_size,
                    exact_printed_catalogue_pages=[1,947],physical_page_range=[29,975],
                    boundary_fixture_tests_passed=True)


def source_triage(root,pdf,detail,conflicts,source_summary):
    y=detail["y"];all_f=detail["all_f"];all_cat=detail["all_cat"];catmap=detail["catmap"]
    orig=detail["orig"];maps=detail["maps"]
    assert len(conflicts)==100 and all(orig[k]=="native" for k in conflicts)
    ids=pd.DataFrame(sorted(conflicts),columns=["island_id","accepted_species"])
    z=y.merge(ids,on=["island_id","accepted_species"],validate="many_to_one")
    ls=detail["ls"];reg=detail["reg"]
    z=z.merge(ls[["id","region_orig","status_remark","invasives_only"]].rename(columns={"id":"list_id"}),on="list_id",validate="many_to_one")
    z=z.merge(reg[["id","name","alternate_name"]].rename(columns={"id":"region_id","name":"provider_region_name"}),on="region_id",validate="many_to_one")
    z["region_name_exact"]=z.region_orig.map(norm_geo).ne("")&(z.region_orig.map(norm_geo).eq(z.provider_region_name.map(norm_geo))|
         z.region_orig.map(norm_geo).eq(z.alternate_name.map(norm_geo)))
    assert z.reference_class.notna().all()
    z["known_citation"]=z.reference_class.ne("unknown")
    native_disputed=all_f.merge(ids,on=["island_id","accepted_species"],validate="one_to_one")
    assert len(native_disputed)==100
    cat_i={k for k in conflicts if all_cat.get(k)=="introduced"}
    cat_n={k for k in conflicts if all_cat.get(k)=="native"}
    # Re-extract the exact pinned edition. Keep treatment page and reference
    # field internally for traceability, without exporting joined identities.
    entries,proof,rec=catalogue_with_provenance(pdf)
    assert all(rec["public_example_checks"].values())
    cat_trace=set()
    for i,s in cat_i:
        rows=proof[(s,catmap[i],"introduced")]
        assert rows
        if any(r["reference_field_nonempty"] for r in rows):cat_trace.add((i,s))
    glo=pairs(z);strong=pairs(z[z.strong]);strict=pairs(z[z.strict_list])
    strict_exact=pairs(z[z.strong&z.strict_list&z.exact_source_name])
    strongest=pairs(z[z.strong&z.strict_list&z.raw_name_exact&z.known_citation])
    strongest_geoname=pairs(z[z.strong&z.strict_list&z.raw_name_exact&z.known_citation&z.region_name_exact])
    assert cat_i|glo==conflicts and len(cat_i|strict_exact)==48
    assert strongest<=strict_exact
    raw_exact=pairs(z[z.raw_name_exact]);corrected_exact=pairs(z[z.exact_source_name])
    assert raw_exact<=corrected_exact
    full=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species","endemic_status","status_source","n_status_rows","status_conflict","status_resolved"])
    full=full.merge(ids,on=["island_id","accepted_species"],validate="one_to_one");assert len(full)==100
    # Never emit per-island, species, or ref-linked values.
    receipt=dict(disputed_pairs=len(conflicts),catalogue_opposition=len(cat_i),catalogue_traceable_reference_field=len(cat_trace),
        catalogue_native_concordant_with_old_but_glonaf_opposed=len(cat_n),
        glonaf_opposition=len(glo),both_provider_opposition=len(cat_i&glo),
        glonaf_source_rows=len(z),glonaf_distinct_cited_references=int(z.ref_id.nunique()),
        glonaf_distinct_lists=int(z.list_id.nunique()),
        glonaf_strong_geometry_pairs=len(strong),glonaf_strict_list_pairs=len(strict),
        glonaf_raw_name_exact_pairs=len(raw_exact),glonaf_corrected_only_name_exact_pairs=len(corrected_exact-raw_exact),
        glonaf_harmonized_only_pairs=len(glo-corrected_exact),
        glonaf_strong_strict_corrected_exact_pairs=len(strict_exact),
        glonaf_strong_strict_verbatim_known_citation_pairs=len(strongest),
        glonaf_strong_strict_verbatim_known_citation_region_name_pairs=len(strongest_geoname),
        strongest_plus_catalogue_pairs=len(strongest|cat_trace),
        strict_prior_scope_pairs=len(strict_exact|cat_i),
        original_status_source_counts=summary_counts(full.status_source),
        original_endemic_status_counts=summary_counts(full.endemic_status),
        original_source_row_count_distribution=summary_counts(full.n_status_rows.astype(str)),
        original_flagged_conflicts=int(full.status_conflict.eq(True).sum()),
        unresolved_old_label_adjudications=100,
        source_limits="Both database providers can reproduce source records but not establish literal physical-island origin. Raw-name/region-name equality are supporting metadata, not an ecological adjudication.")
    return receipt,dict(all=conflicts,strict=cat_i|strict_exact,verbatim=cat_trace|strongest),z,cat_trace

def support_budget(root,detail,candidates,removals):
    d,f=load(root)
    d=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(d)==42
    nat=f[f.origin_status.eq("native")&f.island_id.isin(d.key)]
    counts=Counter(i for i,_ in candidates["broad_union"])
    panels=[]
    for label,removed in {"none":set(),**removals}.items():
        k=Counter(i for i,_ in removed)
        keep=nat[~pd.MultiIndex.from_frame(nat[["island_id","accepted_species"]]).isin(removed)]
        ng=keep.groupby("island_id").accepted_species.agg(lambda a:len(genera(a))).to_dict()
        z=d.copy()
        z["new_g"]=z.key.map(ng).fillna(0).astype(int)
        z["new_r"]=z.r-z.key.map(k).fillna(0).astype(int)
        assert z.new_g.le(z.g).all() and z.new_r.ge(0).all()
        for n in (10,15):
            t=z[(z.g>=n)&(z.donor>=n)&(z.new_g>=n)].copy()
            for pct in (50,75):
                q=t.copy()
                q["required"]=np.maximum((pct*q.t+99)//100-q.new_r,0)
                q["available"]=q.key.map(counts).fillna(0).astype(int)
                q["external"]=np.maximum(q.required-q.available,0)
                assert (q.new_r+q.available<=q.t).all()
                current=q[q.required.eq(0)];hyp=q[q.external.eq(0)]
                p=dict(scope=label,n=n,resolved_percent=pct,excluded_disputed_native_rows=len(removed),
                   remaining_native_genus_eligible_support=old.support(q),current_documented_support=old.support(current),
                   hypothetical_candidate_support=old.support(hyp),actual_gate=old.enough(current),hypothetical_gate=old.enough(hyp),
                   minimum_external_labels=None,optimization_feasible=old.enough(q))
                if p["optimization_feasible"]:
                    p["optimization"]=choose(q)
                    p["minimum_external_labels"]=p["optimization"]["minimum_external_labels"]
                panels.append(p)
    for n,exp in ((10,28),(15,27)):
        z=next(p for p in panels if p["scope"]=="all" and p["n"]==n and p["resolved_percent"]==50)
        assert z["hypothetical_candidate_support"]["islands"]==exp
    return panels

def gift_audit(root,gift_dir,poly,detail,conflicts,z,cat_trace):
    m=pd.read_csv(gift_dir/"metadata.csv",dtype=str).fillna("")
    rows=pd.read_csv(gift_dir/"checklists.csv",dtype=str).fillna("")
    refs=pd.read_csv(gift_dir/"references.csv",dtype=str).fillna("")
    geo=gpd.read_file(poly);gs=gpd.read_file(gift_dir/"shapes.gpkg")
    pm=prepare_list_metadata(m)
    assert len(pm)>0 and pm.list_ID.is_unique and set(pm.list_ID)<=set(rows.list_ID)
    mt,_=match_gift_islands_to_gshhg(gs,geo,min_bidirectional_overlap=.70,min_iou=.50,ambiguity_margin=.20)
    acc=mt[mt.spatial_match_status.eq("accepted")].copy()
    acc["strong_old_geometry"]=acc.bidirectional_overlap.ge(.90)&acc.iou.ge(.80)
    acc=acc[["entity_ID","island_id","strong_old_geometry"]].copy()
    acc["entity_ID"]=acc.entity_ID.astype(str).str.strip()
    assert acc.entity_ID.is_unique
    cols=["list_ID","entity_ID","ref_ID","native_indicated","natural_indicated","end_ref","end_list"]
    avail=[x for x in cols if x in m.columns or x in pm.columns]
    cm=pm[avail].copy()
    assert {"list_ID","entity_ID","ref_ID","native_indicated","natural_indicated"}<=set(cm)
    raw=rows.copy()
    raw["list_ID"]=raw.list_ID.astype(str).str.strip()
    species=next(x for x in ("work_species","species") if x in raw.columns)
    raw["accepted_species"]=raw[species].astype(str).str.strip()
    raw=raw.drop(columns=[x for x in avail if x!="list_ID" and x in raw])
    raw=raw.merge(cm,on="list_ID",how="inner",validate="many_to_one")
    raw["entity_ID"]=raw.entity_ID.astype(str).str.strip()
    raw=raw.merge(acc,on="entity_ID",how="inner",validate="many_to_one")
    q=pd.DataFrame(sorted(conflicts),columns=["island_id","accepted_species"])
    x=raw.merge(q,on=["island_id","accepted_species"],how="inner",validate="many_to_one")
    refids=set(refs.ref_ID.astype(str))
    assert set(x.ref_ID.astype(str))-{"","nan"}<=refids
    x["recovered_origin"]=[classify_gift_status(r)[0] for _,r in x.iterrows()]
    x["recovered_note"]=[classify_gift_status(r)[2] for _,r in x.iterrows()]
    # GIFT original name has explicit genus/epithet, not a guessed synonym.
    assert {"genus","species_epithet","subtaxon"}<=set(x)
    x["raw_exact"]=(x.genus.str.strip()+" "+x.species_epithet.str.strip()).eq(x.accepted_species)&x.subtaxon.str.strip().eq("")
    x["citation_known"]=x.ref_ID.ne("")&x.ref_ID.isin(refids)
    # Existing native evidence recovered is source corroboration, not
    # adjudication of an ecological contradiction.
    triage=Counter();native=set();intro=set();strong_native=set();raw_native=set();both=set()
    for key,g in x.groupby(["island_id","accepted_species"],sort=True):
        status=set(g.recovered_origin)&{"native","introduced"}
        if status=={"native","introduced"}:triage["recovered_both"]=triage["recovered_both"]+1;both.add(key)
        elif status=={"native"}:triage["recovered_native_only"]+=1;native.add(key)
        elif status=={"introduced"}:triage["recovered_introduced_only"]+=1;intro.add(key)
        else:triage["recovered_unresolved_only"]+=1
        a=g[g.recovered_origin.eq("native")&g.citation_known]
        if a.raw_exact.any():raw_native.add(key)
        if (a.raw_exact&a.strong_old_geometry).any():strong_native.add(key)
    found=pairs(x);geom_islands=set(acc.island_id)
    triage["not_recovered_within_accepted_geometry"]=sum(i in geom_islands for i,s in conflicts-found)
    triage["not_recovered_no_accepted_geometry"]=sum(i not in geom_islands for i,s in conflicts-found)
    assert sum(triage.values())==100
    # Public bbox screen only; no output of individual island IDs or source
    # citations linked to the private roster.
    g0=pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
           usecols=["island_id","island_latitude","island_longitude"]).drop_duplicates().set_index("island_id")
    bbox={k for k in conflicts if -90<=float(g0.at[k[0],"island_longitude"])<=-59 and 9<=float(g0.at[k[0],"island_latitude"])<=25}
    # Cross-provider source bibliography identity is a conservative exact
    # text screen, not proof of independence when no match is found.
    gr={str(r.ref_ID):clean_cite(r.ref_long) for r in refs.itertuples()} if "ref_long" in refs else {}
    rr=detail["rf"].set_index("id").reference.map(clean_cite).to_dict()
    same=set();cat_ref=set()
    for k,a in x.groupby(["island_id","accepted_species"]):
        cit={gr.get(v,"") for v in a.ref_ID if gr.get(v,"")}
        b=z[(z.island_id==k[0])&z.accepted_species.eq(k[1])]
        if cit&{rr.get(v,"") for v in b.ref_id if rr.get(v,"")}:same.add(k)
        if any("catalogue of seed plants of the west indies" in v or "catalogue of the seed plants of the west indies" in v for v in cit):cat_ref.add(k)
    return dict(scope="same public Caribbean GIFT 3.2 extent, not full tropical global recovery",
       manifest=json.loads((gift_dir/"manifest.json").read_text()),source_file_sha256={n:sha256(gift_dir/n) for n in ("metadata.csv","checklists.csv","references.csv","shapes.gpkg")},
       all_disputed_pairs=100,disputes_in_public_bbox_screen=len(bbox),disputes_with_exact_accepted_geometry=sum(i in geom_islands for i,s in conflicts),
       matched_disputed_pairs=len(found),matched_disputed_source_rows=len(x),source_reference_count=int(x.ref_ID.nunique()),
       recovered_classifications=dict(triage),recovered_source_notes=summary_counts(x.recovered_note.replace("","no_specific_note")),
       recovered_raw_exact_native_pairs=len(raw_native),recovered_strong_geometry_raw_exact_native_pairs=len(strong_native),
       old_native_reproduced_with_opposition_pairs=len(native),
       same_exact_normalized_bibliography_pairs=len(same),gift_catalogue_citation_pairs=len(cat_ref),
       origin_labels_adjudicated=0,limits="Current public snapshot, not byte-identical old raw ledger. Nonrecovery is not refutation; opposing explicit records require primary source and geography review.")

def write_json(out,result):
    txt=json.dumps(result,sort_keys=True,indent=2,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","list_ID","ref_ID","spatial_block","longitude","latitude"))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")

def review_workload(root,pdf,gift_dir,poly,detail,candidates,conflicts,old_panels,prior_same=None,prior_gift=None,reference_identity=False):
    # The fresh GIFT snapshot is a separate diagnostic unless bytes match.
    # All non-GIFT frames are available even if the new source cannot be authenticated.

    """Aggregate acquisition diagnostics only; never export linked identities."""
    from run_island_b_catalogue_gift_same_source import gift_source_rows,source_title
    reference_number_fixture()
    orig=detail["orig"]
    unknown={k for k,v in orig.items() if v=="unresolved"}
    cat=candidates["catalogue"]
    broad=candidates["broad_union"]
    glo=detail["sets"]["broad"]&unknown&broad
    y=detail["y"]
    strongest=pairs(y[y.strong&y.strict_list&y.raw_name_exact&y.reference_class.ne("unknown")])&glo
    op={k for k in conflicts if detail["all_cat"].get(k)=="introduced"}
    assert len(cat)==154 and len(broad)==413 and len(conflicts)==100 and len(op)==18
    assert cat|glo==broad
    expected_hashes={
        "checklists.csv":"80fb447cf3f02d0740f6118ecc0867339b818c699f3ca9bd7b8068a7a93ad5e2",
        "metadata.csv":"810413eea581092e2e17a7bda8b4e40ce78d5a6316547ad3254c895f113f223e",
        "references.csv":"a4bcfee7a28b458486da72a37944ba196cae484e7d77d0220fe6e44999e004f5"}
    same=None
    source_ref_counts=None
    snapshot=dict(status="not_requested",exact_table_bytes=None)
    if gift_dir is not None:
        if prior_same is None or prior_gift is None:
            raise ValueError("authenticated prior receipts required for current GIFT diagnostic")
        # Replay the complete original same-publication procedure, including the
        # 268 known-native control pairs, against the exact historical receipt.
        from run_island_b_catalogue_gift_same_source import main as same_main
        from types import SimpleNamespace
        from tempfile import TemporaryDirectory
        expected=sens.read_verified(prior_same,"6a1bebc19add38927045a3b6760dd2744db4d6e17bffaa604200edc5bcdae376")
        assert expected_hashes=={k:expected["current_gift_source_sha256"][k] for k in expected_hashes}
        with TemporaryDirectory(prefix="same_source_receipt_") as td:
            receipt_path=Path(td)/"current.json"
            same_main(SimpleNamespace(root=root,poly=poly,pdf=pdf,gift_dir=gift_dir,prior=prior_gift,output=receipt_path))
            current=json.loads(receipt_path.read_text())
        # Source container hashes and package serialization are allowed to vary
        # only for the explicitly fresh-snapshot diagnostic, never silently.
        hashes={k:sha256(gift_dir/k) for k in expected_hashes}
        hash_matches={k:hashes[k]==v for k,v in expected_hashes.items()}
        keys=("original_parent","reference_species","catalogue_public_examples","catalogue_sha256",
              "original_catalogue_disagreements_replayed","original_unresolved_catalogue_candidates_replayed",
              "original_catalogue_agreements_replayed","source_match","panels",
              "same_publication_opposing_native_source_rows","same_publication_opposing_source_flag_patterns",
              "same_publication_opposing_native_distinct_lists","same_publication_opposing_native_distinct_references",
              "new_literal_origin_labels","original_status_changed","new_effect_fit","primary_unchanged")
        missing=[k for k in keys if k not in expected or k not in current]
        assert not missing
        matching={k:current[k]==expected[k] for k in keys}
        em={k:v for k,v in expected["source_manifest"].items() if k!="package_version"}
        cm={k:v for k,v in current["source_manifest"].items() if k!="package_version"}
        snapshot=dict(status="exact_table_bytes" if all(hash_matches.values()) else "fresh_snapshot_only",
            exact_table_bytes=all(hash_matches.values()),expected_table_sha256=expected_hashes,
            observed_table_sha256=hashes,table_byte_matches=hash_matches,
            semantic_receipt_checks=matching,source_manifest_matches_excluding_package_version=em==cm,
            historical_package_version=expected["source_manifest"].get("package_version"),
            current_package_version=current["source_manifest"].get("package_version"),
            limitations="Matching aggregate receipts do not prove pair-level identity or identical raw source tables.")
        print("GIFT table byte matches: "+json.dumps(hash_matches,sort_keys=True),flush=True)
        print("GIFT historical aggregate receipt checks: "+json.dumps(matching,sort_keys=True),flush=True)
        # Fail closed for any changed source classification. The separate
        # no-GIFT result remains preserved by the first workflow stage.
        if not all(matching.values()) or em!=cm:
            raise ValueError("fresh GIFT snapshot did not reproduce frozen aggregate audit")
        x,refs,acc=gift_source_rows(gift_dir,poly,cat|op)
        citation_map={str(row.ref_ID):source_title(row.ref_long) for row in refs.itertuples()}
        x["cat_cite"]=x.ref_ID.map(citation_map).fillna(False).astype(bool)
        native=pairs(x[x.recovered_origin.eq("native")])
        intro=pairs(x[x.recovered_origin.eq("introduced")])
        same=(pairs(x[x.cat_cite&x.recovered_origin.eq("unresolved")])&cat)-native-intro
        assert len(same)==138 and len(native&op)==18 and not (op&pairs(x[x.cat_cite&x.recovered_origin.eq("native")]))
        assert len(cat&pairs(x))==139 and not (cat&(native|intro))
        assert len(op&pairs(x[x.cat_cite]))==13
        xo=x[pd.MultiIndex.from_frame(x[["island_id","accepted_species"]]).isin(op)&x.recovered_origin.eq("native")]
        assert not xo.cat_cite.any()
        source_ref_counts=dict(opposed_pairs=len(op),explicit_native_source_rows=len(xo),
            explicit_native_known_reference_count=int(xo.loc[xo.citation_known,"ref_ID"].nunique()),
            exact_raw_name_known_reference_pairs=len(pairs(xo[xo.raw_exact&xo.citation_known])),
            strong_geometry_exact_raw_name_known_reference_pairs=len(pairs(xo[xo.raw_exact&xo.citation_known&xo.strong_old_geometry])),
            unresolved_catalogue_exotic_pairs=len(cat),
            unresolved_with_any_gift_rows=len(cat&pairs(x)),
            unresolved_with_exact_raw_name_known_reference=len(cat&pairs(x[x.raw_exact&x.citation_known])),
            unresolved_with_strong_geometry_exact_raw_name_known_reference=len(cat&pairs(x[x.raw_exact&x.citation_known&x.strong_old_geometry])))
    _,proof,rec=catalogue_with_provenance(pdf)
    assert all(rec["public_example_checks"].values())
    def ref_sets(K):
        ans=[]
        for i,sp in sorted(K):
            rr=proof[(sp,detail["catmap"][i],"introduced")]
            assert len(rr)==1
            ns=rr[0]["reference_numbers"]
            if ns is not None:ans.append(frozenset(ns))
        distinct=set().union(*ans)
        return dict(pairs=len(K),complete_numeric_reference_lists=len(ans),
            grammar_not_resolved=len(K)-len(ans),distinct_reference_sets=len(set(ans)),
            distinct_reference_numbers=len(distinct),reference_number_occurrences=sum(len(v) for v in ans)),distinct
    op_refs,op_numbers=ref_sets(op)
    cat_refs,cat_numbers=ref_sets(cat)
    same_refs=ref_sets(same)[0] if same is not None else None
    d,f=load(root)
    d=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(d)==42
    nat=f[f.origin_status.eq("native")&f.island_id.isin(d.key)]
    keep=nat[~pd.MultiIndex.from_frame(nat[["island_id","accepted_species"]]).isin(conflicts)]
    ng=keep.groupby("island_id").accepted_species.agg(lambda a:len(genera(a))).to_dict()
    removed=Counter(i for i,_ in conflicts)
    d["new_g"]=d.key.map(ng).fillna(0).astype(int)
    d["new_r"]=d.r-d.key.map(removed).fillna(0).astype(int)
    assert d.new_g.le(d.g).all() and d.new_r.ge(0).all()
    frames={"no_candidates":set(),"all_catalogue":cat,"strongest_glonaf":strongest,"broad_glonaf":glo,"full_union":broad}
    if same is not None:
        frames["same_catalogue_unresolved"]=same
    result=[]
    for frame,K in frames.items():
        assert K<=unknown and not K&conflicts
        counts=Counter(i for i,_ in K)
        for n in (10,15):
            t=d[(d.g>=n)&(d.donor>=n)&(d.new_g>=n)].copy()
            for pct in (50,75):
                q=t.copy()
                q["required"]=np.maximum((pct*q.t+99)//100-q.new_r,0)
                q["available"]=q.key.map(counts).fillna(0).astype(int)
                q["external"]=np.maximum(q.required-q.available,0)
                assert (q.new_r+q.available<=q.t).all()
                current=q[q.required.eq(0)]
                hyp=q[q.external.eq(0)]
                opt=choose(q) if old.enough(q) else None
                row=dict(frame=frame,n=n,resolved_percent=pct,candidate_pairs=len(K),
                    remaining_eligible_support=old.support(q),current_documented_support=old.support(current),
                    hypothetical_candidate_support=old.support(hyp),actual_gate=old.enough(current),
                    hypothetical_gate=old.enough(hyp),optimization_feasible=opt is not None,optimization=opt)
                if frame=="full_union":
                    prev=next(p for p in old_panels if p["scope"]=="all" and p["n"]==n and p["resolved_percent"]==pct)
                    assert row["hypothetical_candidate_support"]==prev["hypothetical_candidate_support"]
                    assert opt==prev.get("optimization")
                    if n==15 and pct==50:
                        assert opt["minimum_external_labels"]==9 and opt["candidate_quota_capacity"]==151 and opt["total_required_new_labels"]==160
                result.append(row)
    linkage=None
    if reference_identity:
        if gift_dir is None or not snapshot["exact_table_bytes"]:
            raise ValueError("reference linkage requires exact historical GIFT table bytes")
        from island_b_catalogue_bibliography import extract_index,fold
        idx,bib=extract_index(pdf)
        # Exact in-memory bibliography index authenticated by the independent
        # public-only run 47248142122, not merely consecutive numbers.
        assert bib["index_sha256"]=="de8815a47379e4716c44150f4f6cffac02d9ed7ad682f4f61a1d3b82501d5272"
        assert bib["complete_mode_agreement"]=={"column_baselines":649,"column_lines":649,"native":649}
        assert all(bib["anchor_checks"].values()) and bib["numeric_continuations_retained"]==2
        assert len(op_numbers)==34 and len(cat_numbers)==58 and op_numbers<=cat_numbers
        assert op_numbers|cat_numbers<=set(idx)
        # Full bibliography strings stay inside this process.
        ids=set(xo.loc[xo.citation_known,"ref_ID"].astype(str))
        assert len(ids)==3
        assert refs.ref_ID.astype(str).is_unique
        cites=refs.set_index(refs.ref_ID.astype(str)).ref_long.to_dict()
        assert ids<=set(cites) and all(str(cites[k]).strip() for k in ids)
        def canonical(t):
            return re.sub(r"[^a-z0-9]+","",fold(t))
        matches={}
        for k in ids:
            z=canonical(cites[k])
            assert z
            matches[k]={n for n,row in idx.items() if canonical(row["citation"])==z}
        # Compare only unique exact-string matches, never fuzzy guesses.
        unique={k for k,v in matches.items() if len(v)==1}
        same_pair=0
        pair_unresolved=0
        for k,g in xo.groupby(["island_id","accepted_species"]):
            assert k in op
            rr=proof[(k[1],detail["catmap"][k[0]],"introduced")]
            ns=rr[0]["reference_numbers"]
            if ns is None:
                pair_unresolved+=1
                continue
            resolved=set().union(*(matches[i] for i in g.ref_ID.astype(str) if i in unique))
            same_pair+=int(bool(resolved&set(ns)))
        linkage=dict(status="reference_identity_linkage_only_not_source_adjudication",
            public_index=bib,catalogue_opposed_reference_numbers=len(op_numbers),
            catalogue_unresolved_reference_numbers=len(cat_numbers),
            catalogue_opposed_number_matches=len(op_numbers&set(idx)),
            catalogue_unresolved_number_matches=len(cat_numbers&set(idx)),
            gift_native_reference_ids=len(ids),gift_nonempty_bibliography_entries=len(ids),
            gift_unique_exact_citation_matches=len(unique),
            gift_ambiguous_exact_matches=sum(len(v)>1 for v in matches.values()),
            gift_no_exact_match=sum(not v for v in matches.values()),
            opposed_pairs_with_exact_unique_matching_reference=same_pair,
            opposed_pairs_reference_grammar_unresolved=pair_unresolved,
            source_text_exported=False,pair_linked_identity_exported=False,
            primary_reference_content_read=False,new_origin_labels=0,
            limits="Number and exact citation linkage establish bibliography identity leads only; unmatched citations may refer to the same work with different formatting. No island-origin status adjudicated.")
    result=dict(status="review_workload_only_not_adjudication",
        candidate_partition=dict(broad_union=len(broad),catalogue=len(cat),broad_glonaf=len(glo),
            catalogue_only=len(cat-glo),glonaf_only=len(glo-cat),both=len(cat&glo),
            strongest_glonaf=len(strongest),same_catalogue_unresolved=len(same) if same is not None else None,
            same_catalogue_unresolved_and_glonaf=len(same&glo) if same is not None else None,
            same_catalogue_unresolved_without_glonaf=len(same-glo) if same is not None else None),
        gift_snapshot=snapshot,
        gift_reference_workload=source_ref_counts,
        catalogue_reference_workload=dict(opposed=op_refs,unresolved=cat_refs,same_catalogue_unresolved=same_refs,
            shared_distinct_reference_numbers=len(op_numbers&cat_numbers),
            caveat="Only full strict numeric reference lists; reference field is a review lead, not primary source examination."),
        acquisition_frames=result,previous_full_union_budget_replayed=True,
        private_packet_exported=False,new_literal_origin_labels=0,original_status_changed=0,new_effect_fit=False,
        limits="All source frames conditional on successful individual review. No label promotion, no claim of source independence, no effect estimation.")
    if linkage is not None:result["bibliography_identity_linkage"]=linkage
    return result

def main(a):
    prev=sens.read_verified(a.prior_glonaf,sens.PREV_GLO)
    sr=sens.read_verified(a.prior_sensitivity,PREV_SENS)
    candidates,conflicts,cf_native,review,detail=review_details(a.root,a.folder,a.poly,a.pdf,prev)
    assert review==sr["source_review"] and len(conflicts)==len(cf_native)==100
    print("All source conflict and candidate counts replayed",flush=True)
    receipt,removals,z,cat_trace=source_triage(a.root,a.pdf,detail,conflicts,review)
    panels=support_budget(a.root,detail,candidates,removals)
    result=dict(status="origin_dispute_source_triage_not_adjudicated",prior_source_replay=True,original_parent=928,reference_species=2234,
        source_triage=receipt,remaining_support_budget=panels,new_literal_origin_labels=0,original_status_changed=0,
        new_traits=0,new_effect_fit=False,primary_unchanged=True)
    if a.gift_dir is not None:
        result["gift_provenance"]=gift_audit(a.root,a.gift_dir,a.poly,detail,conflicts,z,cat_trace)
        result["source_review_workload"]=review_workload(a.root,a.pdf,a.gift_dir,a.poly,detail,candidates,conflicts,panels,a.prior_same,a.prior_gift,a.reference_identity)
        if a.reference_identity:
            if a.prior_workload is None:raise ValueError("authenticated completed workload receipt required")
            prev=sens.read_verified(a.prior_workload,"20c62bb48b89dc5fe6bf85b9ae04c408ea70b81aa6124ecc2c8fe640e515b350")
            current={k:v for k,v in result["source_review_workload"].items() if k!="bibliography_identity_linkage"}
            assert current==prev["source_review_workload"]
            result["source_review_workload"]["bibliography_identity_linkage"]["prior_workload_all_fields_replayed"]=True
    elif a.workload_no_gift:
        result["source_review_workload"]=review_workload(a.root,a.pdf,None,a.poly,detail,candidates,conflicts,panels)
    write_json(a.output,result)
    print("Anonymous provenance and remaining support acquisition audit completed",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-sensitivity","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--gift-dir",type=Path)
    p.add_argument("--prior-same",type=Path)
    p.add_argument("--prior-gift",type=Path)
    p.add_argument("--workload-no-gift",action="store_true")
    p.add_argument("--reference-identity",action="store_true")
    p.add_argument("--prior-workload",type=Path)
    a=p.parse_args()
    try:main(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Dispute audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
