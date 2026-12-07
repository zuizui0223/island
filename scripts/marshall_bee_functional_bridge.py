"""EuPollTrait female/worker-labelled morphology bridge, outcome-selected sensitivity.
Measured ITD and allometrically derived tongue length are not independent traits.
Exact source columns and locked common species carriers; no imputation or service inference.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_bee_functional_intake as intake
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b
from marshall_bee_flora_overlap import label

INTAKE_SHA="532d6db33fa1f9a0586ecc295d97ceb711af1a1efce7e89de9f37bd34ff41524"
ARCHIVE_SHA="b6e6b2c0b9f4c348e11185382d3f604610d1aad4181b0088b18a146f6180f782"
WORKBOOK_SHA="c8cdaafbf642dc9de845655b8498a3ad778dc9efdd1190bf9314068dc210c242"
META_SHA="2674f927e70ae1c2766ff6236c246b7d4bc383d53305f5a5b132765c77ab4d0d"
END=a.END
FIELDS={"itd_mm":(48,"ITD_F_mm"),"itd_n":(49,"ITD_F_n"),
        "tongue_mm":(54,"TongueLength_F_mm"),"tongue_n":(55,"TongueLength_F_n")}
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae"}
REGIONS=b.REGIONS
# All specs fixed before examining any morphology/plant coefficients.
PANELS=(
 ("inclusive_common",True,"all_recorded",5,.5,1,"published","common",False),
 ("strict_common",False,"all_recorded",5,.5,1,"published","common",False),
 ("inclusive_coverage80",True,"all_recorded",5,.8,1,"published","common",False),
 ("inclusive_n10",True,"all_recorded",10,.5,1,"published","common",False),
 ("inclusive_specimens5",True,"all_recorded",5,.5,5,"published","common",False),
 ("inclusive_high",True,"high_only",5,.5,1,"published","common",False),
 ("inclusive_native",True,"literal_native",5,.5,1,"published","common",False),
 ("inclusive_raw_effort",True,"all_recorded",5,.5,1,"raw","common",False),
 ("inclusive_no_effort",True,"all_recorded",5,.5,1,"none","common",False),
 ("inclusive_plant_coverage",True,"all_recorded",5,.5,1,"published","common",True),
 ("inclusive_itd_only",True,"all_recorded",5,.5,1,"published","itd_only",False),
)

def integer_count(x):
    return x.notna() & x.gt(0) & np.isclose(x,x.round(),atol=1e-8,rtol=0)

def extract_traits(t):
    for k,(i,h) in FIELDS.items():
        if intake.txt(t.iloc[2,i])!=h:raise ValueError("exact field mismatch "+k)
    for i,h in enumerate(("Order","Family","Genus","Species","Genus_and_Species")):
        assert intake.txt(t.iloc[0,i])==h
    z=t.iloc[3:].copy()
    z=z[label(z.iloc[:,0]).eq("hymenoptera").fillna(False)]
    taxon=label(z.iloc[:,4]);ep=label(z.iloc[:,3]);genus=label(z.iloc[:,2])
    expected=(genus+" "+ep).mask(ep.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False),ep)
    ok=taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)&taxon.eq(expected).fillna(False)
    if not ok.all() or not taxon.is_unique:raise ValueError("taxonomic roster mismatch")
    v=pd.DataFrame({"taxon":taxon,"family":label(z.iloc[:,1])})
    for k,(i,h) in FIELDS.items():v[k]=pd.to_numeric(z.iloc[:,i],errors="coerce").replace([np.inf,-np.inf],np.nan)
    v["itd_valid"]=v.itd_mm.gt(0)&integer_count(v.itd_n)&v.family.notna()
    v["tongue_valid"]=v.itd_valid & v.tongue_mm.gt(0)&integer_count(v.tongue_n)&v.tongue_n.eq(v.itd_n)&v.family.isin(FAMILIES)
    audit={"bee_rows":len(v),"itd_positive":int(v.itd_mm.gt(0).sum()),
       "itd_positive_and_integer_n":int(v.itd_valid.sum()),
       "tongue_positive":int(v.tongue_mm.gt(0).sum()),
       "tongue_positive_and_integer_n":int((v.tongue_mm.gt(0)&integer_count(v.tongue_n)).sum()),
       "tongue_count_mismatch_positive":int((v.tongue_mm.gt(0)&~v.tongue_n.eq(v.itd_n)).sum()),
       "tongue_positive_outside_supported_families":int((v.tongue_mm.gt(0)&~v.family.isin(FAMILIES)).sum()),
       "common_valid":int(v.tongue_valid.sum()),"common_specimens5":int((v.tongue_valid&v.itd_n.ge(5)).sum()),
       "family_counts_common":{str(k):int(x) for k,x in v[v.tongue_valid].family.value_counts().items()}}
    for k in ("itd_mm","tongue_mm"):
        x=v.loc[v.itd_valid if k=="itd_mm" else v.tongue_valid,k]
        audit[k+"_min_median_max"]=[float(x.min()),float(x.median()),float(x.max())] if len(x) else None
    return v.reset_index(drop=True),audit

def carrier_frame(pairs,counts,traits,mode,min_specimens):
    v=traits[traits.itd_valid&traits.itd_n.ge(min_specimens)].copy()
    keys=["itd"]
    if mode=="common":
        v=v[v.tongue_valid].copy();keys+=["tongue"]
    for k in keys:
        v[k]=np.log2(v[k+"_mm"])
        v[k+"_family_ref"]=v.groupby("family")[k].transform("mean")
        v[k+"_residual"]=v[k]-v[k+"_family_ref"]
    j=pairs.merge(v[["taxon","family",*[f for k in keys for f in (k,k+"_family_ref",k+"_residual")]]],on="taxon",validate="many_to_one")
    if j.duplicated(["sid","taxon"]).any():raise ValueError("duplicate retained trait occurrence")
    cols=[f for k in keys for f in (k,k+"_family_ref",k+"_residual")]
    g=j.groupby("sid")[cols].mean()
    g["matched"]=j.groupby("sid").size()
    q=counts[["sid","listed_total"]].merge(g.reset_index(),on="sid",how="left",validate="one_to_one")
    q["matched"]=q.matched.fillna(0).astype(int)
    assert q.matched.le(q.listed_total).all()
    for k in keys:
        z=q.dropna(subset=[k])
        assert np.allclose(z[k],z[k+"_family_ref"]+z[k+"_residual"],atol=1e-12)
    return q

def analyze(d,metric,conditional,effort,min_species,min_fraction,plant_cov=False,within_family=False):
    d=a.prepare(d,conditional=conditional)
    d=d[d.FinalRichNat.gt(0)&d.listed_total.eq(d.FinalRichNat)].copy()
    d["fraction"]=d.matched/d.FinalRichNat
    d=d[d.matched.ge(min_species)&d.fraction.ge(min_fraction)].copy()
    cols=[b.DIST,*b.COV]
    if effort=="published":cols+=["effort"]
    elif effort=="raw":cols+=["raw_effort"]
    cols+=["bee"]
    if conditional:cols+=["sc"]
    if plant_cov:cols+=["plant_n","plant_coverage","fraction"]
    focus=metric
    if within_family:
        cols+=[metric+"_family_ref"]
        focus=metric+"_residual"
    cols+=[focus]
    y=END+"_y"
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,y,"spatial_block"])
    d=d[d.spatial_block.astype(str).str.strip().ne("")].sort_values("island_id")
    n=len(d);g=int(d.spatial_block.nunique())
    out={"n":n,"blocks":g,"median_fraction":float(d.fraction.median()) if n else None,
         "median_matched":float(d.matched.median()) if n else None}
    if n<50 or g<10:return out|{"status":"insufficient_support"}
    x=b.design(d,cols)
    if x is None:return out|{"status":"constant_predictor"}
    x[:,-1]*=float(d[focus].std(ddof=0))
    yy=d[y].to_numpy(float);groups=d.spatial_block.to_numpy(str)
    r=b.fit(x,yy,groups,x.shape[1]-1)
    out.update(r)
    if r["status"]!="fit":return out
    out["incremental_block_cv"]=b.cv(d,yy,cols)
    out["bee_baseline"]=b.fit(x[:,:-1],yy,groups,1+cols.index("bee"))
    out["bee_plus_morphology"]=b.fit(x,yy,groups,1+cols.index("bee"))
    out["focus_residual_sd"]=float(np.std(x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]))
    loo=[]
    for block in sorted(set(groups)):
        use=groups!=block
        if np.linalg.matrix_rank(x[use])==x.shape[1]:
            loo.append(float(np.linalg.lstsq(x[use],yy[use],rcond=None)[0][-1]))
    out["leave_one_block"]={"valid":len(loo),"min":min(loo) if loo else None,"max":max(loo) if loo else None}
    return out

def self_test():
    # Test exactly the spelling used by the real workflow, not just --self-test.
    args=["--flora","flora.csv","--ledger","ledger.csv","--geography","geo.csv",
          "--work","work","--parent","parent.json","--intake-parent","intake.json","--out","out.json"]
    x=parse_args(args)
    assert x.intake_parent==Path("intake.json") and x.parent==Path("parent.json") and x.out==Path("out.json")
    assert parse_args([v.replace("--intake-parent","--intake_parent") for v in args]).intake_parent==x.intake_parent
    t=pd.DataFrame(np.full((6,108),None,dtype=object))
    for i,h in enumerate(("Order","Family","Genus","Species","Genus_and_Species")):t.iloc[0,i]=h
    for i,h in FIELDS.values():t.iloc[2,i]=h
    for i,vals in enumerate([["Hymenoptera","Apidae","Bombus","testus","Bombus testus"],
                   ["Hymenoptera","Melittidae","Melitta","testus","Melitta testus"],
                   ["Hymenoptera","Apidae","Apis","testus","Apis testus"]],3):t.iloc[i,:5]=vals
    for i,vals in enumerate([(2,5,4,5),(2,5,4,5),(1,3,2,4)],3):
        for (j,h),v in zip(FIELDS.values(),vals):t.iloc[i,j]=v
    v,au=extract_traits(t)
    assert au["itd_positive_and_integer_n"]==3 and au["common_valid"]==1
    assert au["tongue_count_mismatch_positive"]==1
    p=pd.DataFrame({"sid":[1,1,2],"taxon":v.taxon})
    c=pd.DataFrame({"sid":[1,2],"listed_total":[2,1]})
    q=carrier_frame(p,c,v,"common",1)
    assert q.matched.tolist()==[1,0] and q.itd.iloc[0]==1 and q.tongue.iloc[0]==2
    print("MARSHALL_FUNCTIONAL_BRIDGE_SELF_TEST_PASS")

def parse_args(argv=None):
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--intake-parent","--intake_parent",dest="intake_parent",type=Path)
    p.add_argument("--self-test",action="store_true")
    arg=p.parse_args(argv)
    if not arg.self_test:
        for k in ("flora","ledger","geography","work","out","parent","intake_parent"):
            if getattr(arg,k) is None:p.error("missing --"+k.replace("_","-"))
    return arg

def main():
    arg=parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==a.PARENT_SHA and b.digest(arg.intake_parent)==INTAKE_SHA
    parent=json.loads(arg.parent.read_text());old=json.loads(arg.intake_parent.read_text())
    t,src=intake.source(arg.work/"eupolltrait")
    assert src["archive_sha256"]==ARCHIVE_SHA and src["workbook_sha256"]==WORKBOOK_SHA and src["metadata_sha256"]==META_SHA
    assert old["source"]["archive_sha256"]==ARCHIVE_SHA
    v,au=extract_traits(t)
    assert au["bee_rows"]==2139 and au["itd_positive"]==1755
    # The previous heuristic missed Tongue_length and treated *_n as
    # candidates. Exact female-labelled positive mm fields with valid n
    # supersede it, while preserving the historical intake receipt.
    validation=intake.find_one(arg.work/"eupolltrait"/"unpacked","trait_validation_bees.xlsx")
    val=pd.read_excel(validation,header=None,sheet_name=None,dtype=object)
    au["validation_workbook_sha256"]=b.digest(validation)
    au["validation_schema"]={k:{"shape":list(z.shape),"first_rows":[[intake.txt(x)[:150] for x in row] for row in z.iloc[:3].to_numpy().tolist()]} for k,z in val.items()}
    print("MARSHALL_FUNCTIONAL_BRIDGE_TRAITS "+json.dumps(au,ensure_ascii=True,allow_nan=False),flush=True)
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    checklists={s:intake.named_pairs(c,s) for s in (False,True)}
    rows=[]
    for panel,unc,scope,minimum,fraction,nspec,effort,mode,plant_cov in PANELS:
        pp,cc=checklists[unc]
        m=carrier_frame(pp,cc,v,mode,nspec)
        d=frames[scope].merge(m,on="sid",validate="one_to_one")
        for region in REGIONS:
            z=d[d.analysis_regime.eq(region)]
            for metric in (["itd","tongue"] if mode=="common" else ["itd"]):
                for sc in (False,True):
                    for residual in ((False,True) if panel=="inclusive_common" else (False,)):
                        r=analyze(z,metric,sc,effort,minimum,fraction,plant_cov,residual)
                        rows.append({"panel":panel,"region":region,"scope":scope,"uncertain_included":unc,
                           "metric":metric,"sc_conditioned":sc,"family_residual":residual}|r)
    main=[r for r in rows if r["panel"]=="inclusive_common" and r["region"]=="northern_midlatitude" and not r["family_residual"]]
    residual=[r for r in rows if r["panel"]=="inclusive_common" and r["region"]=="northern_midlatitude" and r["family_residual"]]
    assert len(main)==len(residual)==4
    b.holm(main);b.holm(residual)
    report={"source":src,"source_fields":FIELDS,"trait_audit":au,"intake_parent_sha256":INTAKE_SHA,
       "parent_sha256":a.PARENT_SHA,"parent_replayed":22,"protected_source_hashes":b.LOCK,
       "panels":rows,"estimand":"Equal-island partial association of plant shallow/open tube share with mean log2 female-labelled ITD or derived tongue length (per doubling geometric mean), fixed common carriers; total bee richness, corrected distance, area, climate and published effort. Optional SC; alternate family-reference decomposition uses source-wide species mean of log2 length by family and mean within-family deviation, not a mainland pool or independent mouthpart measurement. Incremental spatial block CV against identical-row baseline. Northern inclusive common-carrier 4-test Holm family and separate 4 residual tests. Strict source flags remain strict and failed slots retained.",
       "warning":"Outcome-selected exploratory sensitivity conditional on source Uncertain=1 inclusion; not a primary strict composition fit. No independent verification of native status or every source trait. F is the source's female/worker-labelled field; sex/caste not imputed. ITD is measured body-size proxy and tongue length is calculated from ITD by family, not direct proboscis measurement. Metadata validation workbook profiled but not promoted as species-level independent certification. European geographic coverage, no tropical extrapolation, no historical loss or causal inference, Article A/B unchanged."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for r in rows:print("MARSHALL_FUNCTIONAL_BRIDGE_PANEL "+json.dumps(r,allow_nan=False),flush=True)
    print("MARSHALL_FUNCTIONAL_BRIDGE_COMPLETE "+str(len(rows)),flush=True)
if __name__=="__main__":main()
