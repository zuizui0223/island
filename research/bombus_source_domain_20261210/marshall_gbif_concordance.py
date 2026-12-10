"""Exact Marshall × archived GBIF observation concordance, aggregate-only.

This is a source-support diagnostic, not an absence model or plant fit.
"""
import argparse
import collections as C
import json
import re
import sys
import zipfile
from pathlib import Path
import pandas as pd
import geopandas as gpd
import requests
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
import marshall_bee_flora_overlap as m
from audit_symmetric_effort import PINS,GATE

def archive_table(path,key,member):
    assert m.digest(path)==PINS[key],key
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member),dtype=str)

def checklist(c,ref,scope):
    c=c.copy()
    c["sid"]=m.ids(c.OBJECTID_1)
    c["taxon"]=m.label(c.Corrected)
    for k in ("NonNative","Uncertain"):
        c[k]=c[k].astype("string").str.strip()
        assert c[k].isin(["0","1"]).all()
    valid=c.taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)
    s=c[valid].groupby(["sid","taxon"],sort=True).agg(nn=("NonNative","first"),unc=("Uncertain","first"),n_native=("NonNative","nunique"),n_unc=("Uncertain","nunique")).reset_index()
    conflict=s.n_native.gt(1)|s.n_unc.gt(1)
    f=s.taxon.str.startswith("bombus ")
    exact=s.taxon.isin(ref)
    allowed=f&(exact if scope!="raw_genus_strict" else True)
    pos=allowed&~conflict&s.nn.eq("0")
    if scope!="accepted_inclusive":
        pos &= s.unc.eq("0")
    # Unknown, conflict, or explicitly nonnative are never recoded as native.
    introduced=allowed&~conflict&s.nn.eq("1")&s.unc.eq("0")
    flagged=s[allowed].assign(native_positive=pos[allowed],introduced_positive=introduced[allowed],unresolved=~(pos|introduced)[allowed])
    g=flagged.groupby("sid")[["native_positive","introduced_positive","unresolved"]].sum()
    all_native=s[~conflict&s.nn.eq("0")&(s.unc.eq("0") if scope!="accepted_inclusive" else True)].groupby("sid").size()
    return g.join(all_native.rename("exact_native_total"),how="outer").fillna(0).astype(int), {
        "scope":scope,"focal_unique_pairs":int(allowed.sum()),"focal_conflicting_pairs":int((allowed&conflict).sum()),
        "native_positive_pairs":int(pos.sum()),"native_positive_labels":int(s.loc[pos,"taxon"].nunique()),
        "introduced_positive_pairs":int(introduced.sum())}

def stats(mask,d):
    return {"islands":int(mask.sum()),"blocks":int(d.loc[mask,"spatial_block"].nunique()),"source_labels":int(d.loc[mask,"source_region_id"].nunique())}

def support(d,keep,lose):
    assert not (keep&lose).any()
    groups=pd.crosstab(d.loc[keep|lose,"source_region_id"],keep[keep|lose].map({True:"retained",False:"nondetected"})).reindex(columns=["retained","nondetected"],fill_value=0)
    both=groups.retained.gt(0)&groups.nondetected.gt(0)
    mixed=d.source_region_id.isin(groups.index[both])
    ret=stats(keep,d);neg=stats(lose,d)
    return {"retained":ret,"nondetected":neg,"mixed_source_groups":int(both.sum()),
            "mixed_retained":stats(keep&mixed,d),"mixed_nondetected":stats(lose&mixed,d),
            "mixed_group_size_pairs":sorted([int(a),int(b)] for a,b in groups.loc[both,["retained","nondetected"]].itertuples(index=False,name=None)),
            "minimum_count_block_gate":bool(ret["islands"]>=10 and neg["islands"]>=10 and ret["blocks"]>=10 and neg["blocks"]>=10 and ret["islands"]+neg["islands"]>=50 and d.loc[keep|lose,"spatial_block"].nunique()>=10),
            "source_mixed_gate_10_each":bool(((groups.retained>=10)&(groups.nondetected>=10)).any())}

def panel(d):
    available=d.source_state.eq("available")
    pos=d.native_positive.gt(0)
    neg=available&d.observation_state.eq("adequate_non_detection")
    retained=available&d.observation_state.eq("detected")
    effort=d[list(GATE)].apply(pd.to_numeric,errors="coerce").ge(pd.Series(GATE)).all(axis=1)
    extra=available&pos&~(retained|neg)
    discord=pos&neg
    # Counterfactual support upper bound: add documented positives only when
    # archived effort also qualifies. Remove discordant negative candidates,
    # never rewrite historical observation states or create new negatives.
    old=retained&effort
    union=old|(extra&effort)|(discord&effort)
    revised_neg=neg&~discord
    assert effort[neg].all()
    table=[]
    for (src,obs),z in d.groupby(["source_state","observation_state"],dropna=False):
        table.append({"source_state":str(src),"observation_state":str(obs),"islands":len(z),
                      "native_positive_islands":int(z.native_positive.gt(0).sum()),
                      "introduced_positive_islands":int(z.introduced_positive.gt(0).sum()),
                      "unresolved_label_islands":int(z.unresolved.gt(0).sum()),
                      "symmetric_effort_islands":int(effort.loc[z.index].sum())})
    return {"islands":len(d),"blocks":int(d.spatial_block.nunique()),"documented_native_positive":stats(pos,d),
            "exact_native_total_reconciles":int(d.exact_native_total.eq(d.FinalRichNat).sum()),
            "positive_total_reconciles":int((pos&d.exact_native_total.eq(d.FinalRichNat)).sum()),
            "cross_tab":table,"new_positive_source_available_previously_unresolved_or_insufficient":stats(extra,d),
            "new_positive_with_same_effort":stats(extra&effort,d),"native_positive_in_old_qualified_nondetection":stats(discord,d),
            "old_symmetric_comparison":support(d,old,neg),
            "positive_union_upper_bound":support(d,union,revised_neg),
            "checklist_zeros_not_nondetections":True}

def selftest():
    c=pd.DataFrame({"OBJECTID_1":["1","1","1","2","3","3"],"Corrected":["Bombus ardens","Bombus ardens","Bombus diversus","Bombus ardens","Bombus ardens","Bombus ardens"],"NonNative":["0","0","0","1","0","1"],"Uncertain":["0","0","1","0","0","0"]})
    g,a=checklist(c,{"bombus ardens","bombus diversus"},"accepted_strict")
    assert (g.loc[1,"native_positive"],g.loc[2,"introduced_positive"],g.loc[3,"unresolved"])==(1,1,1)
    assert a["native_positive_pairs"]==1
    g,a=checklist(c,{"bombus ardens","bombus diversus"},"accepted_inclusive")
    assert g.loc[1,"native_positive"]==2
    print("CONCORDANCE_SELF_TEST_PASS",flush=True)

def main():
    selftest()
    p=argparse.ArgumentParser()
    for k in ["search","qualified","reference","geography","work","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    r=archive_table(a.search,"search","bombus_island_search_observation.csv")
    z=archive_table(a.qualified,"qualified","output/nee_projected_channel_state.csv")
    z=z[z.channel_id.eq("bombus")].copy()
    assert len(z)==8265 and z.island_id.is_unique and len(r)==7154 and r.island_id.is_unique
    assert set(r.island_id)==set(z.loc[z.source_state.eq("available"),"island_id"])
    joined=r.merge(z,on="island_id",suffixes=("_r","_z"),validate="one_to_one")
    assert joined.observation_state_r.eq(joined.observation_state_z).all()
    ref=pd.read_csv(a.reference,dtype=str)
    assert len(ref)==ref.normalized_species.nunique()==289
    ref=set(ref.normalized_species)
    assert m.digest(a.geography)==m.LOCK["geography"]
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str},usecols=["island_id","spatial_block","analysis_regime"])
    assert len(geo)==8264 and geo.island_id.is_unique and set(geo.island_id)<=set(z.island_id)
    geo=geo.merge(z[["island_id","source_state","source_region_id","observation_state","channel_state",*GATE]],on="island_id",validate="one_to_one")
    assert len(geo)==8264
    a.work.mkdir(parents=True,exist_ok=True)
    resp=requests.get(m.URL,timeout=(30,60));resp.raise_for_status();j=resp.json()
    assert j["doi"]==m.DOI and j["metadata"]["license"]["id"]=="cc-by-4.0"
    file=next(x for x in j["files"] if x["key"]=="Data.zip")
    f=a.work/"Data.zip"
    assert file["size"]==262554015 and file["checksum"]=="md5:372c22e2c24e203600a29d7f874a907d"
    m.get(file["links"]["self"],f,300_000_000)
    assert m.digest(f)==m.DATA_SHA
    # Extract only the checksum-locked public geographic and checklist members.
    m.extract(f,a.work/"data")
    root=a.work/"data"/"Data"
    g=gpd.read_file(root/"islands.shp")
    c,_=m.read_public_csv(root/"islandspecieslist.csv")
    table,_=m.read_public_csv(root/"model_table.csv")
    assert (len(g),len(c),len(table))==(309,11424,305)
    table,ta=m.audit_tables(g,c,table)
    assert ta["model_eligible"]==289
    gd=a.work/"gshhg";gd.mkdir(exist_ok=True)
    target,ga=m.polygons(geo,gd)
    assert ga["exact_polygon_ids"]==8264
    q=m.pairs(g,target)
    assert len(q)==468
    print("MARSHALL_GEOMETRY_REPLAY",len(q),flush=True)
    frames={};audits=[]
    for scope in ("accepted_strict","accepted_inclusive","raw_genus_strict"):
        counts,au=checklist(c,ref,scope);frames[scope]=counts;audits.append(au)
    panels=[]
    for t in m.THRESHOLDS:
        assert len(m.unique(q,t))==m.EXPECTED[t]
        x=m.strict_unique(q,t,g).merge(table[table.model_eligible][["sid","FinalRichNat","Cov","n_records"]],on="sid",validate="one_to_one").merge(geo,on="island_id",validate="one_to_one")
        assert len(x)=={.8:258,.9:225,.95:153}[t]
        for scope,counts in frames.items():
            d=x.merge(counts,left_on="sid",right_index=True,how="left",validate="one_to_one")
            for k in ["native_positive","introduced_positive","unresolved","exact_native_total"]:d[k]=d[k].fillna(0).astype(int)
            for qualifier in ("all_eligible","coverage80_records10"):
                dd=d if qualifier=="all_eligible" else d[d.Cov.ge(.8)&d.n_records.ge(10)]
                for region in ("global","northern_midlatitude","northern_high_latitude","tropical","southern_extratropical"):
                    u=dd if region=="global" else dd[dd.analysis_regime.eq(region)]
                    v={"mutual_overlap":t,"scope":scope,"qualifier":qualifier,"region":region}|panel(u)
                    panels.append(v)
                    if t==.9 and scope=="accepted_strict" and qualifier=="all_eligible":print("PRIMARY_CONCORDANCE",json.dumps(v,allow_nan=False),flush=True)
    assert len(panels)==90
    result={"source_doi":m.DOI,"source_data_sha256":m.DATA_SHA,"historic_hashes":PINS,"geography_sha256":m.LOCK["geography"],
            "old_state_replay_islands":7154,"old_geographic_universe":8265,"current_geographic_universe":8264,
            "checklist_audits":audits,"panels":panels,"panel_count":len(panels),"native_source_status_certified":False,
            "plant_outcomes_opened":False,"new_fit":False,"native_absence_assigned":False,
            "warning":"Source record concordance only, potentially shared occurrence sources and different dates. Native flag means source annotation; no observation independence, service, historical extinction, source-native certification, or equivalent detection probability. No protected row export."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("CONCORDANCE_COMPLETE",json.dumps({"panels":len(panels),"audits":audits,"count_gate_passes":sum(x["positive_union_upper_bound"]["minimum_count_block_gate"] for x in panels),"mixed_group_gate_passes":sum(x["positive_union_upper_bound"]["source_mixed_gate_10_each"] for x in panels)}),flush=True)
if __name__=="__main__":
    main()
