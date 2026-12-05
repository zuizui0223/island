"""Catalogue versus GIFT same-publication source-scope audit. Anonymous only."""
import argparse,json,re,hashlib,traceback
from pathlib import Path
from collections import Counter
import pandas as pd
import geopandas as gpd
from shapely.geometry import Point
import run_island_b_origin_dispute_provenance as prov
from run_island_b_native_status_budget import load
from run_island_b_west_indies_catalogue import ANCHORS
from island_v2.gift_floristic_status_match import match_gift_islands_to_gshhg,prepare_list_metadata,classify_gift_status
GIFT_SHA="94dcd9e323d2051251fae669da38797507a8cb52661a2091395b16e7e0e893b9"
def pairs(x):return set(zip(x.island_id,x.accepted_species))
def source_title(s):
    # Exact title tokens only; no guessed synonym, no fuzzy match.
    t=re.sub(r"[^a-z0-9]+"," ",prov.clean_cite(s)).strip()
    return bool(re.search(r"\bcatalogue of (?:the )?seed plants of the west indies\b",t))
def flag(s):return str(s).strip().casefold() in {"1","1.0","true","yes","y"}
def gift_source_rows(gift_dir,poly,conflicts):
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

    return x,refs,acc

def main(a):
    prior=prov.sens.read_verified(a.prior,GIFT_SHA)
    d,f=load(a.root);eligible=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(eligible)==42
    geo=gpd.read_file(a.poly).to_crs(4326);assert len(geo)==8265 and geo.island_id.is_unique and set(f.island_id)<=set(geo.island_id)
    mp={}
    for name,(lon,lat,area) in ANCHORS.items():
        hit=geo[geo.geometry.contains(Point(lon,lat))]
        if len(hit)==1 and .75<=float(hit.area_km2.iloc[0])/area<=1.25:
            mp[hit.island_id.iloc[0]]=name
    assert len(mp)==18
    entries,proof,rec=prov.catalogue_with_provenance(a.pdf)
    assert all(rec["public_example_checks"].values())
    f=f[f.island_id.isin(eligible.key)]
    old={(row.island_id,row.accepted_species):row.origin_status for row in f.itertuples()}
    cat={};trace=set();unique_trace=set()
    for k in old:
        i,s=k
        if i not in mp:continue
        val={v for pl,v in entries.get(s,set()) if pl==mp[i]}
        if len(val)!=1:continue
        v=next(iter(val));cat[k]=v
        p=proof[(s,mp[i],v)]
        if any(x["reference_field_nonempty"] and x["reference_starts_numeric"] for x in p):trace.add(k)
        if len(p)==1 and k in trace:unique_trace.add(k)
    unknown={k for k,v in cat.items() if old[k]=="unresolved"}
    ui={k for k in unknown if cat[k]=="introduced"}
    op={k for k,v in cat.items() if v=="introduced" and old[k]=="native"}
    ag={k for k,v in cat.items() if old[k]==v}
    disagreements={k for k,v in cat.items() if old[k]!="unresolved" and old[k]!=v}
    assert len(unknown)==171 and len(ui)==154 and len(op)==18 and len(ag)==268 and len(disagreements)==18
    x,refs,acc=gift_source_rows(a.gift_dir,a.poly,set(cat))
    citation_map={str(row.ref_ID):source_title(row.ref_long) for row in refs.itertuples()}
    x["catalogue_citation"]=x.ref_ID.map(citation_map).fillna(False).astype(bool)
    x["native_flag"]=x.native.map(flag)
    x["naturalized_flag"]=x.naturalized.map(flag)
    x["native_available"]=x.native_indicated.map(flag)
    x["naturalized_available"]=x.natural_indicated.map(flag)
    x["native_uncertain"]=x.quest_native.map(flag)
    x["cat_state"]=[cat[k] for k in zip(x.island_id,x.accepted_species)]
    assert not (x.recovered_origin.eq("native")&~x.native_flag).any()
    assert not (x.recovered_origin.eq("native")&~x.native_available).any()
    x["same_citation_native"]=x.catalogue_citation&x.recovered_origin.eq("native")
    x["same_citation_intro"]=x.catalogue_citation&x.recovered_origin.eq("introduced")
    x["same_citation_unresolved"]=x.catalogue_citation&x.recovered_origin.eq("unresolved")
    found=pairs(x);same=pairs(x[x.catalogue_citation])
    native=pairs(x[x.recovered_origin.eq("native")])
    intro=pairs(x[x.recovered_origin.eq("introduced")])
    unres=pairs(x[x.recovered_origin.eq("unresolved")])
    sn=pairs(x[x.same_citation_native])
    si=pairs(x[x.same_citation_intro])
    su=pairs(x[x.same_citation_unresolved])
    sxn=pairs(x[x.same_citation_native&x.raw_exact])
    sn_strong=pairs(x[x.same_citation_native&x.raw_exact&x.strong_old_geometry])
    si_strong=pairs(x[x.same_citation_intro&x.raw_exact&x.strong_old_geometry])
    # Explicit native and introduced source rows for the same pair cannot
    # be reduced by a majority of database rows.
    def panel(K):
        return dict(pairs=len(K),catalogue_traceable_numeric_reference=len(K&trace),
            unique_catalogue_treatment_traceable=len(K&unique_trace),
            any_gift_source_rows=len(K&found),any_gift_catalogue_citation=len(K&same),
            gift_native_only=len((K&native)-intro),gift_introduced_only=len((K&intro)-native),
            gift_both=len(K&native&intro),gift_unresolved_only=len((K&unres)-native-intro),
            no_gift_source_pair=len(K-found),same_catalogue_cited_native=len(K&sn),
            same_catalogue_cited_introduced=len(K&si),
            same_catalogue_cited_unresolved=len(K&su),
            same_catalogue_unresolved_without_explicit_gift_origin=len((K&su)-native-intro),
            same_catalogue_native_exact_raw_name=len(K&sxn),
            same_catalogue_native_exact_raw_name_strong_geometry=len(K&sn_strong),
            same_catalogue_introduced_exact_raw_name_strong_geometry=len(K&si_strong),
            same_catalogue_native_strong_unique_traceable_treatment=len(K&sn_strong&unique_trace))
    # Full source-level native/naturalized flag cross-tab for the opposed
    # pairs specifically. This locates which recorded flags generate the
    # contradiction without sharing a source record, species, or island.
    xo=x[pd.MultiIndex.from_frame(x[["island_id","accepted_species"]]).isin(op)].copy()
    a0=xo[xo.same_citation_native]
    flags=Counter()
    for row in a0.itertuples():
        s="native_flag_"+str(row.native_flag).lower()+"__native_indicated_"+str(row.native_available).lower()+"__naturalized_flag_"+str(row.naturalized_flag).lower()+"__naturalized_indicated_"+str(row.naturalized_available).lower()
        flags[s]+=1
    manifest=json.loads((a.gift_dir/"manifest.json").read_text())
    gp=prior["gift_provenance"]
    source_hashes={n:prov.sha256(a.gift_dir/n) for n in ("metadata.csv","checklists.csv","references.csv","shapes.gpkg")}
    # Geometry serialization may vary. Table hashes and semantic counts
    # make current-vs-prior snapshot differences inspectable.
    current_match={k:source_hashes[k]==gp["source_file_sha256"][k] for k in source_hashes}
    cat_native_ag={k for k in ag if cat[k]=="native"}
    cat_intro_ag={k for k in ag if cat[k]=="introduced"}
    result=dict(status="same_publication_source_interpretation_audit_only",original_parent=928,reference_species=2234,
        catalogue_public_examples=rec["public_example_checks"],catalogue_sha256=rec["source_sha256"],
        original_catalogue_disagreements_replayed=18,original_unresolved_catalogue_candidates_replayed=171,
        original_catalogue_agreements_replayed=268,source_manifest=manifest,
        current_gift_source_sha256=source_hashes,prior_gift_source_hash_matches=current_match,
        source_match=dict(accepted_island_shapes=len(acc),known_reference_ids=len(citation_map),
             source_reference_title_matches=sum(citation_map.values())),
        panels={"catalogue_exotic_old_native":panel(op),"catalogue_exotic_old_unresolved":panel(ui),
             "catalogue_native_old_native":panel(cat_native_ag),"catalogue_exotic_old_introduced":panel(cat_intro_ag)},
        same_publication_opposing_native_source_rows=len(a0),same_publication_opposing_source_flag_patterns=dict(flags),
        same_publication_opposing_native_distinct_lists=int(a0.list_ID.nunique()),
        same_publication_opposing_native_distinct_references=int(a0.ref_ID.nunique()),
        new_literal_origin_labels=0,original_status_changed=0,new_effect_fit=False,
        primary_unchanged=True,
        limits="Same publication, exact treatment and raw taxon identity do not independently adjudicate physical-island origin. Catalogue numeric reference field is traceability only, not primary reference review. Nonrecovery and unlisted status are not evidence of absence.")
    prov.write_json(a.output,result)
    print("Same-publication source audit completed; no origin label adopted")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","poly","pdf","gift-dir","prior","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:main(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Same-source audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
