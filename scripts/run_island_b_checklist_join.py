"""Scope-aware external checklist pilot. No protected rows in export."""
from __future__ import annotations
import argparse,hashlib,json,re,unicodedata,math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
FILES={
 "hawaii":("hawaii.xlsx","034f82a0ec1e49a8e96ba78d231b50775836b75b307461c713af755ac11813ea"),
 "galapagos":("galapagos.csv","749854b96454f5adfcdbb38c0a47d325e0dc74c80c676ab9f8e956fbcd7a103f"),
 "caribbean":("caribbean.xlsx","d6eb02ef2d2c15ce2208d20c3a3902db291aa3eb11c3843640d345499f08b9e2")}
# NOAA America's Islands Table 3: public label, longitude, latitude, sq mi.
ANCHORS={"H":("Hawaii",-155-30/60,19+30/60,4021),
         "M":("Maui",-156-20/60,20+48/60,728),
         "O":("Oahu",-158,21+30/60,604),
         "K":("Kauai",-159-32/60,22+5/60,555),
         "Mo":("Molokai",-157,21+8/60,259),
         "L":("Lanai",-156-55/60,20+50/60,141),
         "Ni":("Niihau",-160-14/60,21+55/60,72),
         "Ka":("Kahoolawe",-156-37/60,20+38/60,45)}
FLAGS=("Questionable","Extirpated island level","Extinct/extirpated species level","Extinct/extirpated taxon level")
FALSE={"","false","0","0.0","no","n"}
TRUE={"true","1","1.0","yes","y"}
def val(x):return "" if x is None or pd.isna(x) else " ".join(str(x).split())
def low(x):return val(x).casefold()
def normname(x):return "".join(c for c in unicodedata.normalize("NFKD",low(x)) if c.isascii() and c.isalpha())
def binomial(s):return bool(re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",s))
def verify(path,name):
    h=hashlib.sha256(path.read_bytes()).hexdigest()
    if h!=FILES[name][1]:raise ValueError("provider bulk digest changed")
    return h
def book(path):
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    for sh in w:
        if sh.max_row is None or sh.max_column is None:sh.calculate_dimension(force=True)
    return w
def df_sheet(w,name):
    it=w[name].values
    h=[val(x) for x in next(it)]
    if len(h)!=len(set(h)):raise ValueError("duplicate sheet headers")
    return pd.DataFrame(list(it),columns=h).fillna("")
def count(s):return {str(k):int(v) for k,v in s.map(val).value_counts(dropna=False).items()}
def hawaii_data(path):
    verify(path,"hawaii");w=book(path);d=df_sheet(w,"Checklist long")
    cols=["Species","Taxon","Rank","Status","Nativity","Island Code","Single-island endemic","Only endemic at infraspecific rank",*FLAGS]
    if not set(cols)<=set(d):raise ValueError("Hawaii schema changed")
    names=[[val(x) for x in row] for row in w["Island Names"].values]
    # Match published code and normalized public name in same source row.
    codeok={}
    for code,(name,*_) in ANCHORS.items():
        codeok[code]=sum(code in row and normname(name) in [normname(x) for x in row if x!=code] for row in names)==1
    w.close()
    for c in cols:d[c]=d[c].map(val)
    species=d[d.Species.map(binomial)&d["Rank"].map(low).eq("species")&d.Taxon.eq(d.Species)].copy()
    # Entire source record set for each species (incl lower rank) must not
    # disagree with the species-level status. Conservatively exclude any
    # lower-ranked records to avoid lumping infraspecific origin variation.
    pure=set()
    for sp,g in d[d.Species.map(binomial)].groupby("Species"):
        if g.Rank.map(low).eq("species").all() and g.Taxon.eq(sp).all() and g.Status.nunique()==1 and g.Nativity.nunique()==1:
            pure.add(sp)
    species=species[species.Species.isin(pure)]
    scope=[]
    for sp,g in species.groupby("Species"):
        island_codes=set(g["Island Code"])
        for code,h in g.groupby("Island Code"):
            if code not in ANCHORS or not codeok[code]:continue
            if not h[list(FLAGS)].map(lambda x:low(x) in FALSE).all().all():continue
            status=low(h.Status.iloc[0]);nat=low(h.Nativity.iloc[0])
            if status in ("end","ind") and nat=="native":
                single=(status=="end" and len(island_codes)==1
                        and h["Single-island endemic"].map(lambda x:low(x) in TRUE).all()
                        and h["Only endemic at infraspecific rank"].map(lambda x:low(x) in FALSE).all())
                scope.append((code,sp,"native_strict" if single else "archipelago_native_present"))
            elif status=="nat" and nat=="non-native":
                scope.append((code,sp,"introduced"))
    candidate=pd.DataFrame(scope,columns=["code","accepted_species","candidate"])
    assert not candidate.duplicated(["code","accepted_species"]).any()
    receipt=dict(rows=len(d),rank=count(d.Rank),status=count(d.Status),nativity=count(d.Nativity),
         flags={c:count(d[c]) for c in ("Single-island endemic","Only endemic at infraspecific rank",*FLAGS)},
         island_codebook_verified=codeok,codebook_public_rows=names,
         exact_species_scope_rows=len(species),candidate_counts=count(candidate.candidate))
    return candidate,receipt

def galapagos_data(path):
    verify(path,"galapagos");d=pd.read_csv(path,encoding="cp1252",dtype=str,keep_default_na=False)
    islands=["Darwin","Española","Fernandina","Floreana","Genovesa","Isabela","Marchena","Pinta","Pinzón","San Cristóbal","Santa Cruz","Santa Fé","Santiago","Unknown Island","Wolf"]
    assert set(islands)<=set(d)
    sp=(d.Genus.map(val)+" "+d["Specific Epithtet"].map(val))
    good=d["Taxon Status"].eq("1")&d["Infraspecific Epithet"].map(val).eq("")&sp.map(binomial)
    native=set(sp[good&d.Origin.eq("Na")&d.Suborigin.isin(["En","Id"])])
    # group-level/archipelago status only, no literal island inference.
    return native,dict(rows=len(d),accepted_exact_species=int(good.sum()),archipelago_native_names=len(native),
         origin=count(d.Origin),suborigin=count(d.Suborigin),taxon_status=count(d["Taxon Status"]),
         island_group_value_counts={c:count(d[c]) for c in islands},individual_island_join_permitted=False)
def caribbean_schema(path):
    verify(path,"caribbean");w=book(path);sh=w["All trees"]
    top=[]
    for r in sh.iter_rows(min_row=1,max_row=2,values_only=True):top.append([val(x)[:180] for x in r])
    # Public header layout only, plus finite marker vocabulary for nonfree-text columns.
    cc=[Counter() for _ in range(sh.max_column)]
    for r in sh.iter_rows(min_row=3,values_only=True):
        for j,x in enumerate(r):
            if len(cc[j])<=12:cc[j][val(x)]+=1
    vocab={str(j+1):dict(x) for j,x in enumerate(cc) if len(x)<=12 and all(len(k)<=40 for k in x)}
    ans=dict(rows=sh.max_row,columns=sh.max_column,first_two_header_rows=top,finite_column_vocabularies=vocab,
             individual_island_native_status_not_assumed=True)
    w.close();return ans
def source_audit(folder,out):
    h,hr=hawaii_data(folder/FILES["hawaii"][0])
    g,gr=galapagos_data(folder/FILES["galapagos"][0])
    cr=caribbean_schema(folder/FILES["caribbean"][0])
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(status="scope_review_only",hawaii=hr,galapagos=gr,caribbean=cr,
                     provider_sha256={k:v[1] for k,v in FILES.items()},new_status_labels_promoted=0),ensure_ascii=False,sort_keys=True,indent=2)+"\n")
def geography(root,polygons,codeok):
    import geopandas as gpd
    from shapely.geometry import Point
    geo=gpd.read_file(polygons).to_crs(4326)
    assert geo.island_id.is_unique and len(geo)==8265
    mapped={};receipt={}
    for code,(_,lon,lat,area) in ANCHORS.items():
        p=Point(lon,lat);hit=geo[geo.geometry.contains(p)]
        ok=len(hit)==1 and codeok[code]
        if ok:
            ratio=float(hit.area_km2.iloc[0])/(area*2.589988110336)
            ok=.75<=ratio<=1.25
        receipt[code]={"unique_interior":bool(len(hit)==1),"codebook_match":bool(codeok[code]),"area_gate":bool(ok)}
        if ok:mapped[code]=str(hit.island_id.iloc[0])
    assert len(set(mapped.values()))==len(mapped)
    return geo,mapped,receipt
def gate(q,scope,n):
    f=q[q[scope]>=n]
    return dict(islands=int(len(f)),blocks=int(f.block.nunique()),sources=int(f.source.nunique()),
       estimable=bool(len(f)>=30 and f.block.nunique()>=10 and f.source.nunique()>=10))
def join(folder,root,polygons,out):
    from run_island_b_native_status_frame import INPUTS
    from run_island_b_axis_neighborhood import _complete_direct,_by_genus,strict_direct_928_flora
    for p,h in INPUTS.items():
        if hashlib.sha256((root/p).read_bytes()).hexdigest()!=h:raise ValueError("protected input digest drift")
    ledger=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
         usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
         usecols=["island_id","accepted_species","origin_status"])
    original,gate0=strict_direct_928_flora(ledger,flora)
    triple=_complete_direct(ledger)
    orig=original[original.accepted_species.isin(triple.index)].copy()
    assert gate0["n_original_eligible_islands"]==928 and orig.island_id.nunique()==928 and len(triple)==2234
    assert orig.origin_status.value_counts().to_dict()=={"unresolved":71745,"native":7536,"introduced":2354}
    ca,hr=hawaii_data(folder/FILES["hawaii"][0]);gala,gr=galapagos_data(folder/FILES["galapagos"][0])
    allgeo,mapped,mapreceipt=geography(root,polygons,hr["island_codebook_verified"])
    assert set(orig.island_id).issubset(set(allgeo.island_id))
    candidates=ca[ca.code.isin(mapped)].copy()
    candidates["island_id"]=candidates.code.map(mapped)
    candidates=candidates[["island_id","accepted_species","candidate"]]
    merged=orig.merge(candidates,how="left",on=["island_id","accepted_species"],validate="one_to_one")
    unknown=merged.origin_status.eq("unresolved")
    strict=merged.candidate.eq("native_strict");intro=merged.candidate.eq("introduced")
    arch=merged.candidate.isin(["native_strict","archipelago_native_present"])
    # Explicitly preserve all original known statuses.
    merged["literal_new"]=merged.origin_status
    merged.loc[unknown&strict,"literal_new"]="native"
    merged.loc[unknown&intro,"literal_new"]="introduced"
    merged["archipelago_scope"]=merged.origin_status.eq("native")|(unknown&arch)
    assert merged.loc[~unknown,"literal_new"].equals(merged.loc[~unknown,"origin_status"])
    assert not (merged.archipelago_scope&merged.origin_status.eq("introduced")).any()
    conflicts=(merged.origin_status.eq("introduced")&arch)|(merged.origin_status.eq("native")&intro)
    geo=pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
        usecols=["island_id","analysis_regime","spatial_block","island_latitude","island_longitude"]).drop_duplicates()
    assert geo.island_id.is_unique
    loc=geo.set_index("island_id")
    src=pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
        usecols=["island_id","source_mode","source_rank","entity_ID"])
    src=src[src.island_id.isin(orig.island_id)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    assert not src.duplicated(["island_id","source_rank"]).any()
    donors=src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    main=pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",usecols=["entity_ID","work_species"])
    gift=main[main.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    rows=[]
    for i,x in merged.groupby("island_id"):
        old=set(x.loc[x.origin_status.eq("native"),"accepted_species"])
        new=set(x.loc[x.literal_new.eq("native"),"accepted_species"])
        wide=set(x.loc[x.archipelago_scope,"accepted_species"])
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        donor=set().union(*(gift.get(j,set()) for j in ds))-set(x.accepted_species)
        dg=len(_by_genus(donor))
        rows.append(dict(region=str(loc.at[i,"analysis_regime"]),block=str(loc.at[i,"spatial_block"]),source=int(ds[0]),
           covered=i in mapped.values(),old=min(dg,len(_by_genus(old))),strict=min(dg,len(_by_genus(new))),archipelago=min(dg,len(_by_genus(wide))),
           old_resolved=float(x.origin_status.isin(["native","introduced"]).mean()),
           strict_resolved=float(x.literal_new.isin(["native","introduced"]).mean())))
    t=pd.DataFrame(rows)
    panels=[]
    for region in sorted(t.region.unique()):
        for covered in (False,True):
            q=t[t.region==region]
            if covered:q=q[q.covered]
            for n in (10,15):
                p=dict(region=region,covered_only=covered,n=n,parent_islands=int(len(q)))
                for scope in ("old","strict","archipelago"):
                    p[scope]=gate(q,scope,n)
                    if scope!="archipelago":
                        for frac in (.5,.75):p[scope+"_resolved"+str(int(frac*100))]=gate(q[q[scope+"_resolved"]>=frac],scope,n)
                panels.append(p)
    # Galapagos broad geography screen: NOT an individual island assignment.
    gg=geo[geo.island_latitude.between(-2,2)&geo.island_longitude.between(-93,-89)]
    gm=orig[orig.island_id.isin(gg.island_id)]
    cross=pd.crosstab(merged.loc[merged.candidate.notna(),"candidate"],merged.loc[merged.candidate.notna(),"origin_status"])
    res=dict(status="checklist_candidate_reconciliation_only",original_parent=928,original_reference_species=2234,
        provider_sha256={k:v[1] for k,v in FILES.items()},hawaii_codebook_and_geometry=mapreceipt,
        hawaii_mapped_polygons=len(mapped),hawaii_original_parent_islands=int(t.covered.sum()),
        matched_existing_direct_rows=int(merged.candidate.notna().sum()),matched_status_counts={str(k):{str(j):int(v) for j,v in z.items()} for k,z in cross.to_dict(orient="index").items()},
        existing_conflicts=int(conflicts.sum()),new_strict_native_candidates=int((unknown&strict).sum()),
        new_introduced_candidates=int((unknown&intro).sum()),new_archipelago_native_candidates=int((unknown&arch).sum()),
        galapagos_archipelago_opportunity=dict(screen_parent_islands=int(gm.island_id.nunique()),screen_direct_rows=int(len(gm)),
            exact_native_name_overlap_rows=int(gm.accepted_species.isin(gala).sum()),
            unresolved_exact_native_name_overlap_rows=int((gm.accepted_species.isin(gala)&gm.origin_status.eq("unresolved")).sum()),
            individual_island_native_candidates=0),
        source_status_overwritten=0,source_roster_rows_added=0,new_status_labels_promoted_to_frozen_data=0,
        minimum_support=[30,10,10],panels=panels,
        note="Candidate scope only; no new empirical effect fit or independent biological replication; no raw source export")
    # Replay canonical old counts at both tropical and northern midlatitude n.
    for n,tn,nn in [(10,42,88),(15,36,82)]:
        for reg,expected in [("tropical",tn),("northern_midlatitude",nn)]:
            z=[p for p in panels if p["region"]==reg and p["n"]==n and not p["covered_only"]][0]
            assert z["old"]["islands"]==expected
    out.parent.mkdir(parents=True,exist_ok=True)
    text=json.dumps(res,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)
    assert not any('"'+k+'"' in text for k in ("island_id","accepted_species","entity_ID","spatial_block","source_signature","latitude","longitude"))
    out.write_text(text+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--folder",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--root",type=Path);p.add_argument("--polygons",type=Path)
    a=p.parse_args()
    try:
        if a.root is None:source_audit(a.folder,a.output)
        else:
            if a.polygons is None:raise ValueError("geometry required")
            join(a.folder,a.root,a.polygons,a.output)
    except Exception as exc:
        raise SystemExit("Checklist pilot stopped: "+type(exc).__name__) from None
