"""GloNAF 2.02 reference-aware positive status review candidates, no promotion."""
import argparse,hashlib,json,re,unicodedata,zipfile,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Point
from run_island_b_native_status_budget import load
from run_island_b_priority_gift_source import priorities,support
from run_island_b_west_indies_catalogue import ANCHORS,read_pdf
from run_island_b_source_available_support import summarize as all_support
from island_v2.gift_floristic_status_match import match_gift_islands_to_gshhg

FILES={"glonaf.md":"3b56c8eae3f1cc3a43a4388ffd59de2f","glonaf_flora2.csv":"8e1a5d4e2c08a815cc415a0a9b57e31d",
"glonaf_taxon_wcvp.csv":"02b6bb3d34305ed38a47c794c542159b","glonaf_list.csv":"efbe00842ea4f6425721106e5a1d6dfb",
"glonaf_reference.csv":"6b98f05790ea5f30383eac60e1b43c81","glonaf_region.csv":"6bf6da4a226cacddcd3c037299348d69",
"glonaf_2024_regions.zip":"69fe44ca2a60df5d48866be31c3c1c38",
"glonaf_flora2_datadictionary.csv":"2e6aedb340ec66e14e4d6c85c5ca9bb8","glonaf_taxon_wcvp_datadictionary.csv":"e73fc115c079c4b7b3dbc04bd373c958",
"glonaf_list_datadictionary.csv":"b47461989aaf0be50831b30327fbab39","glonaf_reference_datadictionary.csv":"9def6a9b44594864f5f14ee3fcbd860d",
"glonaf_region_datadictionary.csv":"6c8cfd5c1774f27019c6953893bb50bf"}
def norm(x):return " ".join(str(x).split())
def canon(x):return unicodedata.normalize("NFKD",norm(x).casefold()).encode("ascii","ignore").decode()
def idstr(x):
    s=norm(x)
    if re.fullmatch(r"\d+\.0+",s):s=s.split(".")[0]
    return s
def field(cols,name):
    m=[x for x in cols if x.casefold()==name.casefold()]
    if len(m)!=1:raise ValueError("required unique source field not found")
    return m[0]
def table(folder,name):
    t=pd.read_csv(folder/f"glonaf_{name}.csv",dtype=str,keep_default_na=False,encoding="utf-8-sig")
    return t
def valid_id(series):
    return series.str.fullmatch(r"\d+") & series.ne("0")

def pk(t,report,name="id"):
    t=t.copy();t[name]=t[name].map(idstr)
    bad=~valid_id(t[name]);dup=t[name].duplicated(keep=False)&~bad
    keep=t[~(bad|dup)].copy()
    report.update(rows=len(t),invalid_key_rows=int(bad.sum()),ambiguous_key_rows=int(dup.sum()),
                  usable_unique_rows=len(keep))
    assert keep[name].is_unique
    return keep

def public_join(data,report,folder):
    # Public integrity audit first, even if the protected catalogue replay
    # later fails. All dropped key classes are visible, never repaired by guess.
    audit={};report["key_audit"]=audit
    ts={}
    for nm in ("taxon_wcvp","list","reference","region"):
        audit[nm]={};ts[nm]=pk(data[nm],audit[nm])
    fl=data["flora2"].copy()
    fk={"taxon_wcvp_id":"taxon_wcvp","list_id":"list","ref_id":"reference","region_id":"region"}
    assert set(fk)<=set(fl)
    assert len(fl)==349271 and len(data["region"])==1343
    for k in fk:fl[k]=fl[k].map(idstr)
    report["public_status_vocab"]=dict(fl.status.value_counts(dropna=False).items())
    report["public_wcvp_status_vocab"]=dict(data["taxon_wcvp"].wcvp_taxon_status.value_counts(dropna=False).items())
    report["public_wcvp_rank_vocab"]=dict(data["taxon_wcvp"].wcvp_taxon_rank.value_counts(dropna=False).items())
    report["public_region_island_vocab"]=dict(data["region"].island.value_counts(dropna=False).items())
    report["public_list_flag_vocab"]={k:dict(data["list"][k].value_counts(dropna=False).items()) for k in
         ("taxon_group_id","naturalized_explicit_id","casuals_listed","cultivated_listed")}
    d=pd.read_csv(folder/"glonaf_flora2_datadictionary.csv",dtype=str,keep_default_na=False,encoding="utf-8-sig")
    dc=field(d.columns,"Column name");dd=field(d.columns,"Description")
    desc=d.loc[d[dc].str.strip().str.casefold().eq("status"),dd]
    assert len(desc)==1
    # Dictionary is public, but record only a digest and vocabulary support,
    # not long source text. Readme specifies positive status only.
    txt=desc.iloc[0]
    report["status_dictionary_sha256"]=hashlib.sha256(txt.encode()).hexdigest()
    status=fl.status.map(lambda x:canon(x))
    # Explicit lexical labels, with exact documented spelling variants.
    # Other codes cannot be interpreted without dictionary evidence.
    allowed={"naturalized","naturalised","invasive"}
    # A source dictionary may instead define numeric codes explicitly.
    for m in re.finditer(r"""['"]?(\d+)['"]?\s*(?:=|:|-)\s*['"]?(naturalized|naturalised|invasive)\b""",txt,re.I):
        allowed.add(m.group(1))
    report["positive_status_values_recognized"]=sorted(set(status)&allowed)
    keep=status.isin(allowed);report["status_rows_excluded"]=int((~keep).sum())
    for key,nm in fk.items():
        good=fl[key].isin(ts[nm].id)
        audit[key]={"rows_unlinked_or_ambiguous":int((~good).sum())}
        keep &= good
    fl=fl[keep].copy()
    ls=ts["list"].copy()
    for k in ("ref_id","region_id"):ls[k]=ls[k].map(idstr)
    ts["list"]=ls
    x=fl.merge(ls[["id","region_id","ref_id"]].rename(columns={"id":"list_id","region_id":"list_region","ref_id":"list_ref"}),on="list_id",validate="many_to_one")
    good=x.region_id.eq(x.list_region)&x.ref_id.eq(x.list_ref)
    audit["list_link_consistency"]={"linked_rows":len(x),"inconsistent_region_or_reference_rows":int((~good).sum()),
                                    "consistent_rows":int(good.sum())}
    fl=x.loc[good,fl.columns].copy()
    report["public_integrity_retained_rows"]=len(fl)
    return fl,ts

def selftest_public():
    q=pd.DataFrame({"id":["1","2","2","bad"],"v":[1,2,3,4]})
    a={};z=pk(q,a)
    assert z.id.tolist()==["1"] and a["ambiguous_key_rows"]==2 and a["invalid_key_rows"]==1

def verify_files(folder):
    out={}
    for n,md5 in FILES.items():
        b=(folder/n).read_bytes();assert hashlib.md5(b).hexdigest()==md5
        out[n]=dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),publisher_md5_verified=True)
    return out

def catalogue(q,u,f,geo,pdf):
    entries,receipt=read_pdf(pdf)
    assert all(receipt["public_example_checks"].values())
    mp={}
    for place,(lon,lat,area) in ANCHORS.items():
        hit=geo[geo.geometry.contains(Point(lon,lat))]
        if len(hit)==1 and .75<=float(hit.area_km2.iloc[0])/area<=1.25:mp[hit.island_id.iloc[0]]=place
    pos={}
    for row in u.itertuples():
        pl=mp.get(row.island_id)
        if pl is None:continue
        v={s for place,s in entries.get(row.accepted_species,set()) if place==pl}
        if len(v)==1:pos[(row.island_id,row.accepted_species)]=next(iter(v))
    assert len(pos)==99 and sum(v=="introduced" for v in pos.values())==91
    counts=Counter(k[0] for k in pos)
    assert sum(min(int(x.cost),counts[x.key]) for x in q.itertuples())==35
    return pos,entries,mp

def bibliography(t):
    # The readme's illustrative reference need not be in the actual snapshot.
    # Inspect all known constituent references, and preserve uncertainty.
    rows={x["id"]:x for x in t.to_dict("records")}
    def classify(k,seen):
        if k in seen or k not in rows:return "unknown"
        row=rows[k]
        text=canon(" ".join([row.get("ref_short",""),row.get("reference","")]))
        if ("catalogue of seed plants of the west indies" in text or
            "catalogue of the seed plants of the west indies" in text or
            ("acevedo" in text and "strong" in text and "2012" in text)):
            return "catalogue"
        children=[idstr(row.get("ref"+str(n),"")) for n in range(1,6)]
        children=[x for x in children if x not in ("","0","NA","nan")]
        if children or idstr(row.get("refset",""))=="1":
            if not children:return "unknown"
            values={classify(c,seen|{k}) for c in children}
            if "catalogue" in values:return "catalogue"
            return "other_reference" if values=={"other_reference"} else "unknown"
        return "other_reference" if len(row.get("reference","").strip())>=12 and re.search(r"[a-z]{3,}",text) else "unknown"
    return {k:classify(k,set()) for k in rows}

def map_regions(folder,reg,geo,q):
    p=folder/"glonaf_2024_regions.zip"
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        files=[x for x in z.namelist() if x.lower().endswith(".shp")]
        assert len(files)==1
    raw=gpd.read_file(f"zip://{p}!{files[0]}").to_crs(4326)
    rc=field(reg.columns,"OBJIDsic");gc=field(raw.columns,"OBJIDsic")
    rr=reg[["id",rc]].copy();rr[rc]=rr[rc].map(idstr)
    rr=rr[rr[rc].ne("")&rr[rc].ne("NA")]
    # Exclude ambiguous shared geometry keys rather than assign to one unit.
    dup=rr[rc].duplicated(keep=False);ambiguous=int(dup.sum())
    rr=rr[~dup].copy()
    # Provider's explicit island flag is required for the island-source diagnostic.
    island_ids=set(reg.loc[reg.island.map(canon).isin(["1","true","yes","island"]),"id"])
    rr=rr[rr.id.isin(island_ids)]
    raw["link"]=raw[gc].map(idstr)
    matched_shape_rows=int(raw.link.isin(rr[rc]).sum())
    shape_receipt={"raw_shape_rows":len(raw),"raw_shape_columns":list(raw.columns),
                   "ambiguous_region_geometry_key_rows":ambiguous,
                   "explicit_island_region_rows_with_unique_geometry_key":len(rr),
                   "shape_rows_linked_to_unique_island_region":matched_shape_rows}
    raw=raw[["link","geometry"]].merge(rr,left_on="link",right_on=rc,how="inner",validate="many_to_one")
    raw=raw.rename(columns={"id":"entity_ID"})[["entity_ID","geometry"]]
    raw=raw.dissolve(by="entity_ID",as_index=False)
    assert raw.entity_ID.is_unique
    # Only geometrically plausible candidates for the frozen priority
    # islands need scoring; historical matcher still compares all islands.
    target=geo[geo.island_id.isin(q.key)].to_crs(6933)
    a=raw.to_crs(6933);sidx=target.sindex;ix=[]
    for j,geom in enumerate(a.geometry):
        if geom is None or geom.is_empty or geom.area<=0:continue
        hits=sidx.query(geom,predicate="intersects")
        if any(.70<=geom.area/target.geometry.iloc[int(k)].area<=1/.70 for k in hits):ix.append(j)
    matches,_=match_gift_islands_to_gshhg(raw.iloc[ix],geo,min_bidirectional_overlap=.70,min_iou=.50,ambiguity_margin=.20)
    if matches.empty:raise ValueError("no geometry matches")
    a=matches[matches.spatial_match_status.eq("accepted")&matches.island_id.isin(q.key)].copy()
    a["strong"]=a.bidirectional_overlap.ge(.90)&a.iou.ge(.80)
    return a,dict(**shape_receipt,shape_count=len(raw),plausible_regions=len(ix),all_match_status_counts={str(k):int(v) for k,v in matches.spatial_match_status.value_counts().items()},
        priority_accepted_regions=len(a),priority_islands=a.island_id.nunique(),strong_priority_regions=int(a.strong.sum()),strong_priority_islands=a.loc[a.strong,"island_id"].nunique())

def candidate_summary(q,base,cat,glo):
    # Only introduced evidence from GloNAF. Conflicts between source scopes
    # excluded from both sides of the union.
    conflict={k for k,v in cat.items() if v=="native" and k in glo}
    c={k:v for k,v in cat.items() if k not in conflict};g={k:"introduced" for k in glo if k not in conflict}
    union=c|g;counts=Counter(k[0] for k in union)
    quota=sum(min(int(x.cost),counts[x.key]) for x in q.itertuples())
    meets=q[q.key.map(counts).fillna(0).ge(q.cost)]
    z=pd.concat([base,meets]);sup=support(z)
    return dict(glonaf_positive_candidates=len(glo),agreement_catalogue_introduced=sum(k in glo for k,v in cat.items() if v=="introduced"),
         conflicts_catalogue_native=len(conflict),union_candidates=len(union),
         glonaf_only_candidates=sum(k not in cat for k in g),quota_capacity=int(quota),
         fully_covered_additional_islands=int(len(meets)),hypothetical_support=sup,
         hypothetical_gate=bool(sup["islands"]>=30 and sup["blocks"]>=10 and sup["sources"]>=10))

def main(root,folder,poly,pdf,out):
    receipts=verify_files(folder)
    schema={};data={}
    for nm in ("flora2","taxon_wcvp","list","reference","region"):
        t=table(folder,nm);data[nm]=t
        schema[nm]=dict(rows=len(t),columns=list(t.columns))
    result=dict(status="GloNAF_2_02_priority_review_only",source_record="10.5281/zenodo.17105725",
        source_files=receipts,public_schema=schema,new_origin_labels_promoted=0,new_traits_promoted=0,no_new_effect_fit=True)
    stage="public_integrity"
    try:
        selftest_public()
        fl,ts=public_join(data,result,folder)
        tx,ls,rf,reg=(ts[k] for k in ("taxon_wcvp","list","reference","region"))
        stage="priority_replay"
        q,u,f,priority=priorities(root)
        result["priority"]=priority
        stage="original_geometry"
        geo=gpd.read_file(poly).to_crs(4326);assert len(geo)==8265 and geo.island_id.is_unique and set(f.island_id)<=set(geo.island_id)
        stage="catalogue_replay"
        cat,entries,catmap=catalogue(q,u,f,geo,pdf)
        result.update(catalogue_candidate_replay=len(cat),catalogue_quota_replay=35)
        stage="current_native_support_replay"
        d,_=load(root);base=d[(d.region=="tropical")&(d.g>=15)&(d.donor>=15)&((50*d.t+99)//100<=d.r)]
        assert len(base)==17
        stage="reference_provenance"
        refs=bibliography(rf)
        result['reference_class_counts']=dict(Counter(refs.values()))
        result["explicit_catalogue_reference_detected"]="catalogue" in refs.values()
        result["other_reference_not_independent"]=True
        stage='region_geometry_link'
        eligible=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
        assert len(eligible)==42
        all_u=f[f.island_id.isin(eligible.key)&f.origin_status.eq("unresolved")].copy()
        all_cat={}
        for row in all_u.itertuples():
            place=catmap.get(row.island_id)
            if place is None:continue
            vals={v for pl,v in entries.get(row.accepted_species,set()) if pl==place}
            if len(vals)==1:all_cat[(row.island_id,row.accepted_species)]=next(iter(vals))
        assert len(all_cat)==171
        maps,gm=map_regions(folder,reg,geo,eligible)
        result.update(priority=priority,geometry=gm,catalogue_candidate_replay=len(cat),catalogue_quota_replay=35,
                      reference_class_counts=dict(Counter(refs.values())))
        stage="local_verified_joins"
        mp=maps[["entity_ID","island_id","strong"]].rename(columns={"entity_ID":"region_id"})
        mp["region_id"]=mp.region_id.map(idstr)
        assert mp.region_id.is_unique
        x=fl[fl.region_id.isin(mp.region_id)].merge(mp,on="region_id",validate="many_to_one")
        fields=["id","region_id","ref_id","taxon_group_id","naturalized_explicit_id","casuals_listed","cultivated_listed"]
        ls0=ls[fields].rename(columns={"id":"list_id","region_id":"list_region","ref_id":"list_ref"})
        x=x.merge(ls0,on="list_id",validate="many_to_one")
        assert x.region_id.eq(x.list_region).all() and x.ref_id.eq(x.list_ref).all()
        fields=["id","taxa_accepted","wcvp_taxon_status","wcvp_taxon_rank","accepted_plant_name_id","taxon_corrected","taxa_and_authors_accepted","other_list"]
        x=x.merge(tx[fields].rename(columns={"id":"taxon_wcvp_id"}),on="taxon_wcvp_id",validate="many_to_one")
        result["public_wcvp_status_vocab"]={str(k):int(v) for k,v in tx.wcvp_taxon_status.value_counts().items()}
        result["public_wcvp_rank_vocab"]={str(k):int(v) for k,v in tx.wcvp_taxon_rank.value_counts().items()} if tx.wcvp_taxon_rank.nunique()<30 else {}
        stage="species_rank_and_name_filter"
        result["geometry_matched_source_rows_before_taxon_filter"]=len(x)
        good=x.wcvp_taxon_status.str.casefold().eq("accepted")&x.wcvp_taxon_rank.str.casefold().eq("species")&x.accepted_plant_name_id.ne("")&x.accepted_plant_name_id.ne("NA")&x.taxa_accepted.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+")
        result["excluded_source_rows_taxon_filter"]=int((~good).sum())
        x=x[good].copy()
        x["accepted_species"]=x.taxa_accepted
        x["exact_source_name"]=x.taxon_corrected.map(norm).eq(x.taxa_accepted.map(norm))|x.taxon_corrected.map(norm).eq(x.taxa_and_authors_accepted.map(norm))
        x["strict_list"]=x.naturalized_explicit_id.eq("1")&x.casuals_listed.eq("0")&x.cultivated_listed.eq("0")&x.taxon_group_id.isin(["1","2","3"])
        x["reference_class"]=x.ref_id.map(refs)
        keys=["island_id","accepted_species"]
        stage="priority_candidates"
        all_y=x.merge(all_u[keys],on=keys,how="inner",validate="many_to_one")
        y=all_y[all_y.island_id.isin(q.key)].copy()
        result["matched_priority_source_rows"]=int(len(y))
        result["matched_priority_reference_classes"]={str(k):int(v) for k,v in y.reference_class.value_counts().items()}
        result["matched_priority_exact_source_name_rows"]=int(y.exact_source_name.sum())
        stage="candidate_quota_union"
        panels={}
        for label,subset in [("broad_geometry",y),("strong_geometry",y[y.strong]),("strict_list",y[y.strict_list]),("strong_strict_list",y[y.strong&y.strict_list]),("strong_strict_exact_source_name",y[y.strong&y.strict_list&y.exact_source_name])]:
            for prov in ("all_references","other_citation_only"):
                yy=subset if prov=="all_references" else subset[subset.reference_class.eq("other_reference")]
                gl=set(zip(yy.island_id,yy.accepted_species))
                panels[label+"__"+prov]=candidate_summary(q,base,cat,gl)
        result["panels"]=panels
        stage="all_eligible_candidate_union"
        all_panels=[]
        for label,sub in [("broad_geometry",all_y),("strong_geometry",all_y[all_y.strong]),("strict_list",all_y[all_y.strict_list]),("strong_strict_list",all_y[all_y.strong&all_y.strict_list]),("strong_strict_exact_source_name",all_y[all_y.strong&all_y.strict_list&all_y.exact_source_name])]:
            for prov in ("all_references","other_citation_only"):
                ss=sub if prov=="all_references" else sub[sub.reference_class.eq("other_reference")]
                gl=set(zip(ss.island_id,ss.accepted_species))
                conflict={k for k,v in all_cat.items() if v=="native" and k in gl}
                uc={k:v for k,v in all_cat.items() if k not in conflict}
                uc.update({k:"introduced" for k in gl if k not in conflict})
                for introduced_only in (False,True):
                    cnt=Counter(k[0] for k,v in uc.items() if not introduced_only or v=="introduced")
                    name=label+"__"+prov+("__introduced_only" if introduced_only else "__all_status")
                    aa=all_support(d,name,cnt)
                    for row in aa:row.update(glonaf_unique_candidate_rows=len(gl),union_unique_candidate_rows=len(uc),conflicting_candidate_rows=len(conflict),catalogue_replay=171)
                    all_panels.extend(aa)
        result["all_eligible_union_panels"]=all_panels
        stage="known_label_reconciliation"
        known=f[f.origin_status.ne("unresolved")&f.island_id.isin(q.key)].merge(x[keys+["reference_class"]].drop_duplicates(),on=keys,how="inner")
        known=known.drop_duplicates(keys)
        result["known_priority_labels_agree"]=int(known.origin_status.eq("introduced").sum())
        result["known_priority_labels_disagree"]=int(known.origin_status.eq("native").sum())
        # Cross-check the prior catalogue disagreements on the same original
        # priority roster. Report positive evidence only, never infer nativeness.
        disagreements=set()
        for row in f[f.origin_status.ne("unresolved")&f.island_id.isin(q.key)].itertuples():
            place=catmap.get(row.island_id)
            if place is None:continue
            states={v for pl,v in entries.get(row.accepted_species,set()) if pl==place}
            if len(states)==1 and row.origin_status not in states:
                disagreements.add((row.island_id,row.accepted_species,row.origin_status,next(iter(states))))
        gx=set(zip(x.island_id,x.accepted_species))
        result["catalogue_disagreements_on_priority_islands"]=len(disagreements)
        result["catalogue_disagreement_pairs_with_glonaf_introduced_evidence"]=sum((i,s) in gx for i,s,_,_ in disagreements)
        result["completed_all_stages"]=True
    except Exception as exc:
        import traceback
        result["status"]="schema_or_join_blocked_no_candidate_promotion"
        result["failed_stage"]=stage
        result["error_type"]=type(exc).__name__
        result["error_line"]=traceback.extract_tb(exc.__traceback__)[-1].lineno
        # Do not export exception messages, which could contain private data.
    result["limitations"]="GloNAF positive naturalized/invasive list evidence only. Scope and established status not literal island certification, shared source citations not independence. No private joins or original label changes."
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    # Public schema strings may mention source field identifiers, but
    # no joined island/taxon identities are present in any output.
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")
    print("GloNAF public source schema and anonymous status review audit recorded")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:main(a.root,a.folder,a.poly,a.pdf,a.output)
    except Exception as exc:raise SystemExit("GloNAF intake stopped: "+type(exc).__name__) from None
