"""DoPI 2.0 source and same-study island/mainland visitor-guild overlap audit.
European interaction records, not global complete inventories. No biological fit.
"""
import argparse,hashlib,json,math,re
from pathlib import Path
from collections import Counter,defaultdict
import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from hawkmoth_global_gbif_collect import polygons,get,dump
from hawkmoth_historical_doi_regional_pool import continents,anchor_points,xyz,chord
from chapter1_flower_axis_decoupling import LOCK,digest

URL="https://zenodo.org/records/22876365/files/DoPI_dataset_2.0.csv?download=1"
MD5="d1c76fc0fd4df6a6828550c5866e4af1"
DOI="10.5281/zenodo.22876365"
COLS=["publication","doi","methodology","pollinator_survey","plant_survey","pollinator_species","pollinator_family","pollinator_order","plant_species","interactions","year","latitude","longitude","country","habitat","pollination","record"]
BEES={"apidae","andrenidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
BUTTERFLIES={"papilionidae","pieridae","nymphalidae","lycaenidae","riodinidae","hesperiidae","hedylidae"}
BIRD_ORDERS={"aves","passeriformes","apodiformes","psittaciformes","columbiformes","piciformes","cuculiformes"}
PAIRS=[("bee","butterfly"),("bee","fly"),("bee","bird"),("bee","moth")]
RADII=(500,1000)
# Pre-fixed feasibility gates; not an inference about presence/absence.
MIN_ISLANDS,MIN_STUDIES,MIN_BLOCKS=50,10,10
def norm(s):return s.fillna("").str.strip().str.casefold()
def guild(f,o):
    f=f.casefold().strip();o=o.casefold().strip()
    if f in BEES and o=="hymenoptera":return "bee"
    if f in BUTTERFLIES and o=="lepidoptera":return "butterfly"
    if o=="diptera":return "fly"
    if o=="lepidoptera" and f and f not in BUTTERFLIES and f not in {"unknown","unidentified","lepidoptera","na"}:return "moth"
    if o in BIRD_ORDERS:return "bird"
    return "other_or_unresolved"
def binomial(s):
    # Exact standardized binomial only; do not resolve higher ranks/ambiguous names.
    return bool(re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-z-]+",str(s))) and str(s).split()[1] not in {"sp","spp","cf","aff","indet"}
def file_md5(path):
    h=hashlib.md5()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def clean(q):
    q=q.copy()
    for c in COLS:q[c]=q[c].fillna("").str.strip()
    for c in ("latitude","longitude","year","pollination","interactions"):q[c+"_num"]=pd.to_numeric(q[c],errors="coerce")
    # Preserve literal source missing markers in profile; reject them from matched strata.
    q["study"]=q.publication.str.strip()
    # Publication text is the source grouping; require nonempty. DOI variation
    # within same publication is audited separately rather than silently split.
    q["guild"]=[guild(f,o) for f,o in zip(q.pollinator_family,q.pollinator_order)]
    return q
def classify_sites(d,islands,coast):
    c=d[["latitude_num","longitude_num"]].drop_duplicates().reset_index(drop=True)
    c["site"]=np.arange(len(c));pts=gpd.GeoDataFrame(c,geometry=gpd.points_from_xy(c.longitude_num,c.latitude_num),crs=4326)
    i=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="within")
    ambiguous=set(i.loc[i.site.duplicated(keep=False),"site"])
    i=i[~i.site.isin(ambiguous)]
    # Exclude any locked-island intersection from mainland, including boundary.
    hit=gpd.sjoin(pts,islands[["island_id","geometry"]],how="inner",predicate="intersects")
    p=pts[~pts.site.isin(hit.site)]
    m=gpd.sjoin(p,coast[["continent","geometry"]],how="inner",predicate="within")
    ambm=set(m.loc[m.site.duplicated(keep=False),"site"])
    m=m[~m.site.isin(ambm)]
    assert not set(i.site)&set(m.site)
    out=pd.concat([i[["site","island_id"]].assign(side="island"),m[["site","continent"]].assign(side="mainland")],ignore_index=True)
    assert out.site.is_unique
    out=c.merge(out,on="site",how="inner",validate="one_to_one")
    return out,{"distinct_nominal_sites":len(c),"island_sites":len(i),"mainland_sites":len(m),"ambiguous_island_sites":len(ambiguous),"ambiguous_mainland_sites":len(ambm),"unassigned_sites":len(c)-len(out)}
def key_counts(d):
    return {"rows":len(d),"studies":int(d.study.nunique()),"sites":int(d.site.nunique()),"plant_names":int(d.plant_species.nunique()),"visitor_names":int(d.pollinator_species.nunique()),"guild_rows":d.guild.value_counts().to_dict()}
def audit(d,geo,anchors,radius,evidence,year_match):
    # Survey "All" is a reported taxon scope, not a detection guarantee.
    x=d[d.pollinator_survey.str.casefold().eq("all")&d.pollination_num.isin(evidence)].copy()
    # Source uses literal NA; equal missing fields are not a valid design match.
    missing={"","na","n/a","nan","none","unknown","not available","not reported"}
    for col in ("study","methodology","habitat","plant_survey"):
        x=x[~norm(x[col]).isin(missing)]
    # Require recognized methodology code, not merely a matching text label.
    x=x[x.methodology.isin({"DO","PA","PP"})]
    # Zero/negative documented interaction counts are not positive records.
    x=x[x.interactions_num.isna()|x.interactions_num.gt(0)]
    if year_match:x=x[x.year_num.notna()&x.year_num.between(1800,2026)&x.year_num.mod(1).eq(0)]
    x=x[x.plant_species.map(binomial)&x.pollinator_species.map(binomial)]
    # Exact same source, collection method, habitat, plant survey scope and
    # standardized plant. Year-matched primary; pooled years sensitivity.
    keys=["study","methodology","habitat","plant_survey","plant_species"]+(["year_num"] if year_match else [])
    i=x[x.side.eq("island")].copy()
    m=x[x.side.eq("mainland")].copy()
    by={k:g for k,g in m.groupby(keys,sort=False,dropna=False)}
    rec=[];counts=Counter()
    ac=anchors.set_index("island_id")
    for k,gg in i.groupby(keys,sort=False,dropna=False):
        if k not in by:continue
        mm=by[k]
        for island,g in gg.groupby("island_id"):
            counts["matched_study_method_habitat_plant_before_geography"]+=1
            if island not in ac.index:continue
            a=ac.loc[island]
            donor=mm[mm.continent.eq(a.continent)]
            if donor.empty:continue
            pts=xyz(donor.longitude_num,donor.latitude_num);center=xyz([a.anchor_lon],[a.anchor_lat])[0]
            donor=donor[np.linalg.norm(pts-center,axis=1)<=chord(radius)]
            if donor.empty:continue
            counts["matched_with_local_mainland_records"]+=1
            # Keep all observed taxa in each group including unresolved as
            # separate audit category; no detection zeros inferred for others.
            dp=donor.groupby("guild").pollinator_species.agg(set).to_dict()
            ip=g.groupby("guild").pollinator_species.agg(set).to_dict()
            for a1,a2 in PAIRS:
                s1=dp.get(a1,set());s2=dp.get(a2,set())
                if not s1 or not s2:continue
                t1=ip.get(a1,set());t2=ip.get(a2,set())
                rec.append({"study":str(k[0]),"island_id":island,"pair":a1+"__"+a2,"source1":len(s1),"source2":len(s2),"island1":len(t1),"island2":len(t2),"overlap1":len(s1&t1),"overlap2":len(s2&t2),"donor_sites":int(donor.site.nunique()),"island_sites":int(g.site.nunique())})
    frame=pd.DataFrame(rec,columns=["study","island_id","pair","source1","source2","island1","island2","overlap1","overlap2","donor_sites","island_sites"])
    frame=frame.merge(geo[["island_id","analysis_regime","spatial_block"]],on="island_id",how="left",validate="many_to_one")
    out={}
    for a,b in PAIRS:
        p=a+"__"+b;out[p]={}
        for scope in ("global","tropical"):
            z=frame[frame.pair.eq(p)]
            if scope=="tropical":z=z[z.analysis_regime.eq("tropical")]
            for minimum in (1,2):
                w=z[z.source1.ge(minimum)&z.source2.ge(minimum)]
                ni=int(w.island_id.nunique());ns=int(w.study.nunique());nb=int(w.spatial_block.nunique())
                both=w.island1.gt(0)&w.island2.gt(0)
                out[p][scope+"_source_min"+str(minimum)]={"matched_units":len(w),"islands":ni,"studies":ns,"blocks":nb,"both_guilds_recorded_on_island_units":int(both.sum()),"shared_species_incidences":[int(w.overlap1.sum()),int(w.overlap2.sum())],"source_species_incidences":[int(w.source1.sum()),int(w.source2.sum())],"passes_support_gate":bool(ni>=MIN_ISLANDS and ns>=MIN_STUDIES and nb>=MIN_BLOCKS)}
    return {"island":key_counts(i),"mainland":key_counts(m),"crosswalk":dict(counts),"pairs":out}
def selftest():
    assert guild("Apidae","Hymenoptera")=="bee" and guild("Syrphidae","Diptera")=="fly"
    assert guild("Pieridae","Lepidoptera")=="butterfly" and guild("Sphingidae","Lepidoptera")=="moth"
    assert binomial("Bombus terrestris") and not binomial("Bombus sp") and not binomial("Bombus")
    print("DOPI_SUPPORT_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("geography","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:selftest();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    coast=continents(a.work)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5,"DoPI MD5 mismatch"
    # Header is explicit source contract; fail on unexpected columns, not fuzzy aliases.
    h=pd.read_csv(raw,nrows=0,encoding="utf-8-sig")
    assert set(COLS).issubset(h.columns),(h.columns.tolist())
    d=pd.read_csv(raw,usecols=COLS,dtype=str,encoding="utf-8-sig",keep_default_na=False,low_memory=False)
    d=clean(d)
    profile={"rows":len(d),"columns":len(h.columns),"distinct_nonempty_record_ids":int(d.loc[d.record.ne(""),"record"].nunique()),"nonempty_record_rows":int(d.record.ne("").sum()),"countries":d.country.value_counts().to_dict(),"pollinator_survey":d.pollinator_survey.value_counts().to_dict(),"plant_survey":d.plant_survey.value_counts().to_dict(),"methodology":d.methodology.value_counts().to_dict(),"pollination":d.pollination.value_counts().to_dict(),"guild_rows":d.guild.value_counts().to_dict(),"order_top":d.pollinator_order.value_counts().head(30).to_dict(),"study_count":int(d.loc[d.study.ne(""),"study"].nunique())}
    # Fail closed on a reused record ID: exact duplicate rows collapse;
    # conflicting uses of the same ID are all removed from the audit.
    before=len(d)
    d=d.drop_duplicates(subset=COLS).copy()
    dup=d.record.ne("")&d.record.duplicated(keep=False)
    profile["exact_duplicate_rows_removed"]=before-len(d)
    profile["conflicting_record_id_rows_excluded"]=int(dup.sum())
    profile["conflicting_record_ids"]=int(d.loc[dup,"record"].nunique())
    d=d[~dup].copy()
    profile["explicit_nonpositive_interaction_rows"]=int(d.interactions_num.le(0).sum())
    profile["missing_method_or_habitat_or_plant_scope_rows"]=int(np.logical_or.reduce([norm(d[c]).isin({"","na","n/a","nan","none","unknown","not available","not reported"}).to_numpy() for c in ("methodology","habitat","plant_survey")]).sum())
    ok=d.latitude_num.between(-90,90)&d.longitude_num.between(-180,180)&~(d.latitude_num.eq(0)&d.longitude_num.eq(0))&~norm(d.study).isin({"","na","n/a","nan","none","unknown","not available","not reported"})
    d=d[ok].copy()
    sites,siteflow=classify_sites(d,islands,coast)
    d=d.merge(sites,on=["latitude_num","longitude_num"],how="inner",validate="many_to_one")
    ids=set(d.loc[d.side.eq("island"),"island_id"].dropna())
    anchors=anchor_points(islands,coast,ids)
    # This audit exports only aggregated support, no study/site/taxon rows.
    report={"status":"source_support_audit_no_fit","doi":DOI,"md5":MD5,"sha256":digest(raw),"bytes":raw.stat().st_size,"scope":"European DoPI 2.0; nominal coordinates, no coordinate uncertainty; no biological absences","profile":profile,"coordinate_eligible_rows":int(ok.sum()),"site_flow":siteflow,"assigned_rows":len(d),"unique_islands":len(ids),"gate":{"islands":MIN_ISLANDS,"studies":MIN_STUDIES,"blocks":MIN_BLOCKS},"panels":{}}
    print("DOPI_PROFILE",json.dumps({**profile,"coordinate_eligible_rows":int(ok.sum()),"site_flow":siteflow,"unique_islands":len(ids)},allow_nan=False),flush=True)
    for radius in RADII:
        for ev,evidence in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
            for yr in (True,False):
                key=f"r{radius}_{ev}_"+("same_year" if yr else "pooled_year")
                q=audit(d,geo,anchors,radius,evidence,yr)
                report["panels"][key]=q
                print("DOPI_PANEL",json.dumps({"panel":key,**q},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",report)
if __name__=="__main__":main()
