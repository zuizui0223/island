"""Outcome-blind Marshall bee checklist to own-flora overlap gate, not a fit.
Run inside original island runner; export aggregate receipts only.
"""
import argparse, json, re
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from shapely import make_valid
from marshall_island_bee_intake import URL, DOI, get, extract, polygons
from chapter1_flower_axis_decoupling import LOCK, digest, trait_pairs, make_frame, REGIONS

DATA_SHA="76c05d284c6c2b7d6766f6f779b5e5746baab8d5c2da45725422251ac9e1224f"
CODE_SHA="9535b6b76fc07c1d0821ab441ce0a08f068729ed460b0f965787d074adb3c4af"
THRESHOLDS=(.8,.9,.95)
EXPECTED={.8:270,.9:234,.95:160}

def read_public_csv(path):
    # Match the verified intake's strict UTF-8 then Latin-1 decoding.
    # Never drop or replace undecodable bytes; record the chosen codec.
    for enc in ("utf-8-sig","latin-1"):
        try:
            return pd.read_csv(path,dtype=str,encoding=enc),enc
        except UnicodeDecodeError:
            if enc=="latin-1":raise
    raise ValueError("unreadable locked CSV")

def ids(s):
    t=s.astype("string").str.strip()
    if not t.str.fullmatch(r"\d+(?:\.0+)?").fillna(False).all():
        raise ValueError("noncanonical OBJECTID_1; no fuzzy join")
    return t.str.replace(r"\.0+$","",regex=True).astype("int64")

def label(s):
    return s.astype("string").str.strip().str.casefold().str.replace(r"\s+"," ",regex=True)

def pairs(g,target):
    if "OBJECTID_1" not in g: raise ValueError("geometry lacks exact checklist ID")
    a=g.to_crs(4326).copy().reset_index(drop=True)
    a["sid"]=ids(a.OBJECTID_1)
    a["feature"]=np.arange(len(a)) # feature identity is distinct from checklist ID
    a=a[a.geometry.notna()&~a.is_empty].copy()
    a.geometry=a.geometry.map(make_valid)
    a=a[a.geom_type.isin(["Polygon","MultiPolygon"])]
    aa=a.bounds; a=a[(aa.maxx-aa.minx)<180].copy()
    b=target.copy().reset_index(drop=True);bb=b.bounds
    b=b[(bb.maxx-bb.minx)<180].copy()
    a=a[["feature","sid","geometry"]].to_crs(6933); b=b[["island_id","geometry"]].to_crs(6933)
    a=a[a.area.gt(0)];b=b[b.area.gt(0)]
    r=[]
    for i,z in gpd.sjoin(a,b,how="inner",predicate="intersects").iterrows():
        x=a.loc[i].geometry;y=b.loc[z.index_right].geometry;m=x.intersection(y).area
        if m>0:r.append((int(z.feature),int(z.sid),str(z.island_id),m/x.area,m/y.area))
    return pd.DataFrame(r,columns=["feature","sid","island_id","source_fraction","target_fraction"])

def unique(q,t):
    z=q[q.source_fraction.ge(t)&q.target_fraction.ge(t)].copy()
    return z[z.feature.map(z.feature.value_counts()).eq(1)&z.island_id.map(z.island_id.value_counts()).eq(1)].copy()

def strict_unique(q,t,g):
    # Exclude ALL features of any duplicated source ID, even if only one
    # component matches a target. Never assign whole-group richness to a part.
    freq=ids(g.OBJECTID_1).value_counts()
    z=unique(q,t)
    return z[z.sid.map(freq).eq(1)].copy()

def geometry_key_audit(g):
    x=g.copy();x["sid"]=ids(x.OBJECTID_1)
    freq=x.sid.value_counts()
    duplicate=x[x.sid.duplicated(keep=False)]
    dupgroups=list(duplicate.groupby("sid"))
    return {"features":len(x),"distinct_ids":int(len(freq)),
            "duplicated_ids":int(freq.gt(1).sum()),
            "features_with_duplicated_id":int(len(duplicate)),
            "multiplicity_histogram":{str(k):int(v) for k,v in freq.value_counts().sort_index().items()},
            "duplicated_groups_byte_identical_wkb":sum(len(set(z.geometry.to_wkb().tolist()))==1 for _,z in dupgroups),
            "duplicated_groups_distinct_names":sum(label(z.IslandName).nunique()>1 for _,z in dupgroups) if "IslandName" in x else None,
            "geometry_name_available":"IslandName" in x,
            "policy":"exclude all duplicated IDs without dissolving, guessing or selecting a component"}

def numbers(s):
    return pd.to_numeric(s,errors="coerce").replace([np.inf,-np.inf],np.nan)

def field_summary(s):
    x=numbers(s)
    return {"nonmissing_numeric":int(x.notna().sum()),"min":float(x.min()) if x.notna().any() else None,
            "median":float(x.median()) if x.notna().any() else None,"max":float(x.max()) if x.notna().any() else None}

def audit_tables(g,c,m):
    for d,cols in [(c,["OBJECTID_1","IslandName","Corrected","full_name","Uncertain","NonNative"]),
                   (m,["OBJECTID_1","IslandName","FinalRichNat","n_records","Cov","coverage_adj"])]:
        if not set(cols)<=set(d):raise ValueError("source table schema changed")
        d["sid"]=ids(d.OBJECTID_1)
    if not m.sid.is_unique:raise ValueError("model table ID duplicated")
    g=g.copy();g["sid"]=ids(g.OBJECTID_1)
    geom_keys=geometry_key_audit(g)
    g_unique=g[~g.sid.duplicated(keep=False)].copy()
    names=c.assign(nm=label(c.IslandName)).groupby("sid").nm.agg(lambda x:x.dropna().unique().tolist())
    m=m.copy();m["nm"]=label(m.IslandName)
    m["checklist_name_match"]=[pd.notna(n) and len(names.get(i,[]))==1 and names.get(i,[])[0]==n for i,n in zip(m.sid,m.nm)]
    if "IslandName" in g:
        gn=g_unique.set_index("sid").IslandName
        gn=label(gn)
        m["geometry_name_match"]=m.sid.map(gn).eq(m.nm).fillna(False)
    else:
        m["geometry_name_match"]=m.sid.isin(g_unique.sid) # exact unique key; no independent name
    c=c.copy()
    # Exact binomial candidates on each public field separately. Corrected has
    # 4147 distinct raw labels in intake; do not assume full_name is a binomial.
    name_profiles={}
    for field in ("Corrected","full_name"):
        raw=c[field].astype("string").str.strip()
        normalized=label(raw)
        ok=normalized.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)
        candidate=ok&normalized.str.startswith("bombus ").fillna(False)
        name_profiles[field]={"nonblank_rows":int(raw.notna().sum()),"distinct_raw_labels":int(raw.nunique()),
             "original_case_binomial_rows":int(raw.str.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+").fillna(False).sum()),
             "case_normalized_binomial_rows":int(ok.sum()),"candidate_bombus_rows":int(candidate.sum()),
             "candidate_bombus_labels":int(normalized[candidate].nunique()),
             "public_label_examples":raw.dropna().drop_duplicates().head(8).tolist(),
             "public_nonbinomial_examples":raw[~ok].dropna().drop_duplicates().head(8).tolist(),
             "public_candidate_bombus_examples":raw[candidate].drop_duplicates().head(8).tolist()}
        if field=="Corrected":
            c["taxon"]=normalized
            c["named"]=ok
            c["bombus_record"]=candidate
    # These are string candidates pending the published code/schema review,
    # never native absence or a calibrated detection state.
    cg=c.groupby("sid")
    m["checklist_rows"]=m.sid.map(cg.size()).fillna(0).astype(int)
    m["named_taxa"]=m.sid.map(c[c.named].groupby("sid").taxon.nunique()).fillna(0).astype(int)
    m["bombus_positive_record"]=m.sid.isin(c.loc[c.bombus_record,"sid"])
    for k in ["FinalRichNat","n_records","Cov","coverage_adj"]:m[k]=numbers(m[k])
    # Published island-level richness is not contingent on a regex for taxon names.
    # Require the actual source checklist and exact unique geographic ID/name.
    m["model_eligible"]=m.checklist_name_match & m.geometry_name_match & m.checklist_rows.gt(0) & m.FinalRichNat.ge(0)
    m["taxon_candidate_eligible"]=m.model_eligible & m.named_taxa.gt(0)
    flags={k:{str(a):int(b) for a,b in c[k].fillna("<missing>").value_counts().items()} for k in ["Uncertain","NonNative"]}
    return m,{"checklist_rows":len(c),"checklist_units":int(c.sid.nunique()),"model_units":len(m),
      "geometry_units":len(g),"geometry_key_audit":geom_keys,"model_checklist_name_matches":int(m.checklist_name_match.sum()),
      "model_geometry_name_or_key_matches":int(m.geometry_name_match.sum()),
      "geometry_name_available":"IslandName" in g,"model_eligible":int(m.model_eligible.sum()),
      "explicit_binomial_rows":int(c.named.sum()),"taxon_candidate_eligible":int(m.taxon_candidate_eligible.sum()),"public_taxon_schema":name_profiles,"flag_counts":flags,
      "model_fields":{k:field_summary(m[k]) for k in ["FinalRichNat","n_records","Cov","coverage_adj"]},
      "native_bombus_not_inferred":True}

def count(d):
    return {"islands":len(d),"blocks":int(d.spatial_block.nunique()),
      "positive_bombus_string_candidates":int(d.bombus_positive_record.sum()),
      "native_richness_summary":field_summary(d.FinalRichNat),
      "coverage_summary":field_summary(d.Cov),
      "record_count_summary":field_summary(d.n_records),
      "coverage_numeric_ge_0_5":int(d.Cov.ge(.5).sum()),"coverage_numeric_ge_0_8":int(d.Cov.ge(.8).sum()),
      "n_records_ge_10_and_cov_ge_0_8":int((d.n_records.ge(10)&d.Cov.ge(.8)).sum()),
      "candidate_gate_50_islands_10_blocks":bool(len(d)>=50 and d.spatial_block.nunique()>=10)}

def panel(p,m,d):
    x=p.merge(m.loc[m.model_eligible,["sid","FinalRichNat","n_records","Cov","coverage_adj","bombus_positive_record"]],on="sid",validate="one_to_one")
    z=d.merge(x,on="island_id",validate="one_to_one")
    result={}
    for region in REGIONS:
        r=z[z.analysis_regime.eq(region)]
        result[region]={"any_paired_carriers":count(r),
           "n10":count(r[r.carrier_n.ge(10)]),
           "n10_both_depth_groups_n5":count(r[r.carrier_n.ge(10)&r.deep_n.ge(5)&r.shallow_n.ge(5)])}
    return result

ATOMIC={
    "self_compatibility":("self_incompatibility",("SC","SI")),
    "selfing_mating_system":("mating_system",("predominantly_selfing","obligate_selfing","predominantly_outcrossing")),
    "autonomous_selfing":("autonomous_selfing_capacity",("autonomous","delayed","absent")),
    "plain_colour":("flower_primary_color",("white","green_brown_inconspicuous","yellow_orange","red_pink","blue_purple")),
    "generalized_form":("floral_form",("open_radial","brush_puff","composite_head","tubular","bell_campanulate","funnel_trumpet","urn_urceolate","bilabiate","salverform","papilionaceous","spurred")),
    "actinomorphic_symmetry":("floral_symmetry",("actinomorphic","zygomorphic")),
    "shallow_open_tube":("tube_depth_class",("absent_or_open","shallow","deep"))
}

def atomic_support(flora,ledger,geo,m,q,g):
    ans={}
    good=m.loc[m.model_eligible,["sid","FinalRichNat","n_records","Cov","bombus_positive_record"]]
    geo=geo[["island_id","analysis_regime","spatial_block"]].dropna().copy()
    geo=geo[geo.spatial_block.astype(str).str.strip().ne("")]
    for scope in ("all_recorded","literal_native","high_only"):
        fl=flora if scope!="literal_native" else flora[flora.origin_status.eq("native")]
        l=ledger[ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high"] if scope=="high_only" else ["high","medium"])].copy()
        l["normalized_value"]=l.normalized_value.str.strip()
        z=geo.copy()
        for endpoint,(trait,states) in ATOMIC.items():
            v=l[l.trait_name.eq(trait)&l.normalized_value.isin(states)]
            if v.accepted_species.duplicated().any():
                raise ValueError("duplicated retained atomic state: "+trait)
            n=fl[fl.accepted_species.isin(v.accepted_species)].groupby("island_id").size()
            z[endpoint]=z.island_id.map(n).fillna(0).astype(int)
        ans[scope]={}
        for t in THRESHOLDS:
            a=z.merge(strict_unique(q,t,g)[["sid","island_id"]],on="island_id",validate="one_to_one").merge(good,on="sid",validate="one_to_one")
            rows={}
            for region in REGIONS:
                b=a[a.analysis_regime.eq(region)]
                counts={}
                for name in ATOMIC:
                    for k in (10,30):
                        counts[name+"_n"+str(k)]=count(b[b[name].ge(k)])
                    if name!="self_compatibility":
                        counts[name+"_n10_and_SC_n10"]=count(b[b[name].ge(10)&b.self_compatibility.ge(10)])
                rows[region]=counts
            ans[scope][str(t)]=rows
    return {"definition":"same-island endpoint-specific single-state species-direct support; n10 and n30 are separate count diagnostics, not promoted fit gates. SC and floral counts need not be same species.", "panels":ans}

def self_test():
    from shapely.geometry import box
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as tmp:
        f=Path(tmp)/"test.csv"
        f.write_bytes("IslandName\nRéunion\n".encode("latin-1"))
        x,enc=read_public_csv(f)
        assert enc=="latin-1" and x.IslandName.iloc[0]=="Réunion"
        f.write_bytes("IslandName\nRéunion\n".encode("utf-8"))
        x,enc=read_public_csv(f)
        assert enc=="utf-8-sig" and x.IslandName.iloc[0]=="Réunion"
    g=gpd.GeoDataFrame({"OBJECTID_1":[10,20],"IslandName":["A","B"],"geometry":[box(0,0,1,1),box(3,3,4,4)]},crs=4326)
    b=gpd.GeoDataFrame({"island_id":["x","y"],"geometry":[box(0,0,1,1),box(3,3,3.5,4)]},crs=4326)
    assert len(unique(pairs(g,b),.9))==1
    dup=g.copy();dup.loc[1,"OBJECTID_1"]=10
    assert len(unique(pairs(dup,b),.9))==1 and strict_unique(pairs(dup,b),.9,dup).empty
    assert geometry_key_audit(dup)["duplicated_ids"]==1
    c=pd.DataFrame({"OBJECTID_1":["10","20"],"IslandName":["A","B"],"Corrected":["bombus testus","apis testus"],"full_name":["Bombus testus Author","Apis testus Author"],"Uncertain":["0","1"],"NonNative":["0","0"]})
    m=pd.DataFrame({"OBJECTID_1":["10.0","20"],"IslandName":["A","wrong"],"FinalRichNat":["1","2"],"n_records":["10","10"],"Cov":[".9",".9"],"coverage_adj":["1","2"]})
    x,a=audit_tables(g,c,m)
    assert x.model_eligible.tolist()==[True,False] and x.bombus_positive_record.tolist()==[True,False]
    unparsed=c.copy();unparsed["Corrected"]=["unknown-format","unknown-format"]
    xu,au=audit_tables(g,unparsed,m.copy())
    assert xu.model_eligible.tolist()==[True,False] and not xu.taxon_candidate_eligible.any()
    xd,_=audit_tables(dup,c.copy(),m.copy())
    assert not xd.model_eligible.any()
    d=pd.DataFrame({"island_id":["x"],"analysis_regime":["tropical"],"spatial_block":["b"],"carrier_n":[10],"deep_n":[5],"shallow_n":[5]})
    y=panel(unique(pairs(g,b),.9),x,d)
    assert y["tropical"]["n10_both_depth_groups_n5"]["islands"]==1
    assert not y["tropical"]["n10_both_depth_groups_n5"]["candidate_gate_50_islands_10_blocks"]
    print("MARSHALL_FLORA_OVERLAP_SELF_TEST_PASS")

def published_code_schema(root):
    # Only the public deposited R code. Emit narrowly scoped lines for review,
    # not a guessed interpretation of coverage or native status.
    out=[]
    pattern=re.compile(r"FinalRichNat|coverage_adj|\bCov\b|islandspecieslist|mainland_checklist|\bCorrected\b|\bfull_name\b|NonNative|Uncertain",re.I)
    for f in sorted(root.rglob("*.R")):
        raw=f.read_bytes()
        try:t=raw.decode("utf-8-sig");enc="utf-8-sig"
        except UnicodeDecodeError:t=raw.decode("latin-1");enc="latin-1"
        hits=[{"line":i,"text":v[:350]} for i,v in enumerate(t.splitlines(),1) if pattern.search(v)]
        out.append({"file":f.name,"sha256":digest(f),"decoder":enc,"matching_lines":len(hits),"excerpts":hits[:60]})
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ["flora","ledger","geography","work","out"]:p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test();return
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h:raise ValueError("protected input hash mismatch "+k)
    a.work.mkdir(parents=True,exist_ok=True);a.out.parent.mkdir(parents=True,exist_ok=True)
    r=requests.get(URL,timeout=(15,45));r.raise_for_status();j=r.json()
    assert j["doi"]==DOI and str(j["id"])=="23222636"
    data={x["key"]:x for x in j["files"]}
    for n,h,limit,dest in [("Data.zip",DATA_SHA,300_000_000,"data"),("R Code.zip",CODE_SHA,1_000_000,"code")]:
        z=a.work/n;get(data[n]["links"]["self"],z,limit)
        if digest(z)!=h:raise ValueError("public archive hash mismatch "+n)
        extract(z,a.work/dest)
    source_semantics=published_code_schema(a.work/"code")
    for x in source_semantics:
        print("MARSHALL_PUBLIC_CODE_SCHEMA "+json.dumps(x,ensure_ascii=True),flush=True)
    root=a.work/"data"/"Data"
    g=gpd.read_file(root/"islands.shp")
    c,cenc=read_public_csv(root/"islandspecieslist.csv")
    m,menc=read_public_csv(root/"model_table.csv")
    print("MARSHALL_CSV_DECODERS "+json.dumps({"checklist":cenc,"model":menc}),flush=True)
    assert len(g)==309 and len(c)==11424 and len(m)==305
    m,table=audit_tables(g,c,m)
    table["csv_decoders"]={"checklist":cenc,"model":menc}
    print("MARSHALL_TABLE_AUDIT "+json.dumps(table,allow_nan=False),flush=True)
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    assert len(geo)==8264 and geo.island_id.is_unique and len(flora)==1039757 and flora.island_id.nunique()==4505
    assert not flora.duplicated(["island_id","accepted_species"]).any()
    gd=a.work/"gshhg";gd.mkdir(exist_ok=True)
    target,ta=polygons(geo,gd);assert ta["exact_polygon_ids"]==8264
    q=pairs(g,target);assert len(q)==468
    report={"source_doi":DOI,"data_sha256":DATA_SHA,"code_sha256":CODE_SHA,
      "protected_parent_hashes":LOCK,"tables":table,"public_code_schema":source_semantics,"geometry":{},"support":{},
      "gate":"Same-island roster only; >=50 islands and >=10 blocks within region; additional semantic/effort/source applicability gates before fit",
      "warning":"No model fit. Bombus string candidates from Corrected are not verified identities or native occurrence; no non-detection or absence interpretation. Published FinalRichNat support does not depend on species-name parsing; source code semantics still require review. No raw keys/rows exported; no Article A change."}
    for t in THRESHOLDS:
        z=unique(q,t)
        if len(z)!=EXPECTED[t]:raise ValueError("intake crosswalk count not reproduced")
        strict=strict_unique(q,t,g)
        report["geometry"][str(t)]={"feature_unique":len(z),"strict_unique_id":len(strict),
           "excluded_ambiguous_id_features":len(z)-len(strict),
           "eligible_table_joins":int(strict.sid.isin(m.loc[m.model_eligible,"sid"]).sum())}
    print("MARSHALL_GEOMETRY_AUDIT "+json.dumps(report["geometry"],allow_nan=False),flush=True)
    for scope in ["all_recorded","literal_native","high_only"]:
        v=trait_pairs(ledger,scope=="high_only");d,_,_,_=make_frame(flora,v,geo,scope)
        parent=d[d.analysis_regime.eq("tropical")&d.carrier_n.ge(10)&d.deep_n.ge(5)&d.shallow_n.ge(5)]
        if scope=="all_recorded" and len(parent)!=257:raise ValueError("original 257 tropical carrier cohort not reproduced")
        report["support"][scope]={"tropical_parent":len(parent),"thresholds":{str(t):panel(strict_unique(q,t,g),m,d) for t in THRESHOLDS}}
    # Endpoint-specific counts avoid imposing the paired morphology restriction
    # on the question of whether a reproductive or single floral axis is testable.
    # Use only single-state species-direct H/M (or High) evidence. This is not
    # the full canonical H1 audit, which also accepts compatible multi-states.
    report["atomic_support"]=atomic_support(flora,ledger,geo,m,q,g)
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    # Keep stdout bounded: the full aggregate receipt contains all planned panels.
    print("MARSHALL_FLORA_OVERLAP "+json.dumps({k:v for k,v in report.items() if k not in ("atomic_support","public_code_schema")},allow_nan=False),flush=True)
    for scope,panels in report["atomic_support"]["panels"].items():
        for t,regions in panels.items():
            print("MARSHALL_ATOMIC_SUPPORT "+json.dumps({"scope":scope,"threshold":t,"regions":{r:{k:{"islands":v["islands"],"blocks":v["blocks"],"gate":v["candidate_gate_50_islands_10_blocks"],"cov_ge_0_8":v["coverage_numeric_ge_0_8"],"n_records10_cov8":v["n_records_ge_10_and_cov_ge_0_8"]} for k,v in z.items()} for r,z in regions.items()}},allow_nan=False),flush=True)
if __name__=="__main__":main()
