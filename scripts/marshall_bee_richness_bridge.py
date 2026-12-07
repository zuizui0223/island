"""Post-hoc matched island bee-richness/plant composition bridge.
No causal mediation, pollinator identity, or native absence inference.
All protected rows remain in original island runner; aggregate coefficients only.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
from scipy.stats import t as student_t
from marshall_bee_flora_overlap import (
    URL,DOI,DATA_SHA,CODE_SHA,LOCK,THRESHOLDS,EXPECTED,ATOMIC,read_public_csv,
    digest,get,extract,polygons,pairs,strict_unique,unique,audit_tables)
from chapter1_flower_axis_decoupling import DIST,COV

REGIONS=("northern_midlatitude","tropical")
POS={
 "self_compatibility":("SC",),
 "selfing_mating_system":("predominantly_selfing","obligate_selfing"),
 "autonomous_selfing":("autonomous","delayed"),
 "plain_colour":("white","green_brown_inconspicuous"),
 "generalized_form":("open_radial","brush_puff","composite_head"),
 "actinomorphic_symmetry":("actinomorphic",),
 "shallow_open_tube":("absent_or_open","shallow")}
FLORAL=tuple(list(ATOMIC)[3:])
EXPECTED_N={"northern_midlatitude":[91,90,91,91,91,91,88],
            "tropical":[118,87,110,122,118,122,115]}
# Every planned panel is returned, including insufficient support.
PANELS=(
 ("primary","all_recorded",.9,10,"published",False,False),
 ("no_bee_effort","all_recorded",.9,10,"none",False,False),
 ("raw_bee_effort","all_recorded",.9,10,"raw",False,False),
 ("plant_coverage","all_recorded",.9,10,"published",True,False),
 ("genus_equal","all_recorded",.9,10,"published",False,True),
 ("n30","all_recorded",.9,30,"published",False,False),
 ("high_only","high_only",.9,10,"published",False,False),
 ("literal_native","literal_native",.9,10,"published",False,False),
 ("geo80","all_recorded",.8,10,"published",False,False),
 ("geo95","all_recorded",.95,10,"published",False,False),
 ("coverage80","all_recorded",.9,10,"published",False,False),
)
def counts(flora,ledger,scope):
    f=flora if scope!="literal_native" else flora[flora.origin_status.eq("native")]
    l=ledger[ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high"] if scope=="high_only" else ["high","medium"])].copy()
    l["normalized_value"]=l.normalized_value.str.strip()
    total=f.groupby("island_id").size()
    out=pd.DataFrame({"island_id":total.index,"flora_n":total.to_numpy()}).set_index("island_id")
    for endpoint,(trait,states) in ATOMIC.items():
        v=l[l.trait_name.eq(trait)&l.normalized_value.isin(states)][["accepted_species","normalized_value"]].copy()
        if not v.accepted_species.is_unique:raise ValueError("duplicated atomic evidence")
        v["positive"]=v.normalized_value.isin(POS[endpoint]).astype(float)
        j=f[["island_id","accepted_species"]].merge(v[["accepted_species","positive"]],on="accepted_species",validate="many_to_one")
        g=j.groupby("island_id").positive.agg(["size","mean"])
        out[endpoint+"_n"]=g["size"]
        out[endpoint+"_y"]=g["mean"]
        j["genus"]=j.accepted_species.str.split().str[0]
        eq=j.groupby(["island_id","genus"]).positive.mean().groupby(level=0).mean()
        out[endpoint+"_genus_y"]=eq
    return out.reset_index()

def holm(rows):
    # Include unsupported tests in the planned family with p=1.
    p=np.array([r.get("p",1.) if r.get("status")=="fit" else 1. for r in rows])
    order=np.argsort(p);adj=np.maximum.accumulate(np.minimum(1.,(len(p)-np.arange(len(p)))*p[order]))
    for i,x in zip(order,adj):rows[i]["holm_p"]=float(x)

def fit(x,y,groups,focus):
    n,k=x.shape; u,ind=np.unique(groups,return_inverse=True);g=len(u)
    if n<50 or g<10 or n<=k or g<=k:return {"status":"insufficient_support","n":n,"blocks":g}
    if np.linalg.matrix_rank(x)!=k:return {"status":"rank_failure","n":n,"blocks":g}
    inv=np.linalg.inv(x.T@x);b=inv@x.T@y;e=y-x@b
    infl=(x@inv[:,focus])*e
    sums=np.bincount(ind,weights=infl,minlength=g)
    se=float(np.sqrt(sums@sums*g/(g-1)*(n-1)/(n-k)))
    if not np.isfinite(se) or se<=1e-14:return {"status":"degenerate_se","n":n,"blocks":g}
    beta=float(b[focus]);crit=float(student_t.ppf(.975,g-1))
    return {"status":"fit","n":n,"blocks":g,"beta":beta,"se":se,"interval":[beta-crit*se,beta+crit*se],
            "p":float(2*student_t.sf(abs(beta/se),g-1)),"r2":float(1-(e@e)/np.sum((y-y.mean())**2)) if np.var(y)>0 else None}

def design(d,cols):
    z=d[cols].to_numpy(float)
    # preserve log10 bee effect units; scale other columns for conditioning.
    sd=z.std(0)
    if np.any(sd<=1e-12):return None
    z=(z-z.mean(0))/sd
    if "bee" in cols:z[:,cols.index("bee")]*=sd[cols.index("bee")]
    return np.column_stack([np.ones(len(z)),z])

def cv(d,y,cols):
    # Matched leave-one-spatial-block-out predictions, no held-out geography fitting.
    # OLS here predicts shares and can leave [0,1]; do not clip either model.
    x=d[cols].to_numpy(float);groups=d.spatial_block.to_numpy(str)
    if len(set(groups))<10:return None
    sq0=[];sq1=[]
    for b in sorted(set(groups)):
        tr=groups!=b;te=~tr
        xx=x[tr];sd=xx.std(0)
        if np.any(sd<=1e-12):continue
        a=np.column_stack([np.ones(tr.sum()),(xx-xx.mean(0))/sd])
        c=np.column_stack([np.ones(te.sum()),(x[te]-xx.mean(0))/sd])
        if np.linalg.matrix_rank(a)!=a.shape[1]:continue
        p1=c@np.linalg.lstsq(a,y[tr],rcond=None)[0]
        p0=c[:,:-1]@np.linalg.lstsq(a[:,:-1],y[tr],rcond=None)[0]
        sq0.append(float(np.mean((y[te]-p0)**2)));sq1.append(float(np.mean((y[te]-p1)**2)))
    if len(sq0)!=len(set(groups)):return {"status":"incomplete_folds","valid_blocks":len(sq0)}
    return {"status":"complete","blocks":len(sq0),"block_equal_mse_baseline":float(np.mean(sq0)),
            "block_equal_mse_plus_bee":float(np.mean(sq1)),"gain":float(np.mean(sq0)-np.mean(sq1))}

def estimate(d,endpoint,panel,minimum,effort,plant_cov,genus_equal,conditional=False):
    ncol=endpoint+"_n";ycol=endpoint+("_genus_y" if genus_equal else "_y")
    d=d[d[ncol].ge(minimum)].copy()
    if conditional:d=d[d.self_compatibility_n.ge(minimum)].copy()
    if panel=="coverage80":d=d[d.Cov.ge(.8)&d.n_records.ge(10)].copy()
    roster_n=len(d);roster_blocks=int(d.spatial_block.nunique())
    d["bee"]=np.log10(d.FinalRichNat+1)
    d["bee_effort"]=np.log10(d.coverage_adj.where(d.coverage_adj.ge(0))+.01)
    d["raw_effort"]=np.log10(d.n_records.where(d.n_records.ge(0))+1)
    d["plant_n"]=np.log(d[ncol]);d["plant_coverage"]=d[ncol]/d.flora_n
    d["sc"]=d.self_compatibility_y
    cols=[DIST,*COV]
    if effort=="published":cols+=["bee_effort"]
    elif effort=="raw":cols+=["raw_effort"]
    if plant_cov:cols+=["plant_n","plant_coverage"]
    if conditional:cols+=["sc"]
    cols+=["bee"]
    for k in [*cols,ycol]:d[k]=pd.to_numeric(d[k],errors="coerce")
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,ycol,"spatial_block"])
    d=d[d.spatial_block.astype(str).str.strip().ne("")].sort_values("island_id")
    out={"roster_n":roster_n,"roster_blocks":roster_blocks,"n":len(d),"blocks":int(d.spatial_block.nunique())}
    if len(d)<50 or d.spatial_block.nunique()<10:return out|{"status":"insufficient_support"}
    x=design(d,cols)
    if x is None:return out|{"status":"constant_predictor"}
    y=d[ycol].to_numpy(float);b=d.spatial_block.to_numpy(str)
    r=fit(x,y,b,x.shape[1]-1);out.update(r)
    if r["status"]!="fit":return out
    # Same rows: distance coefficient without/with richness (standardized distance).
    out["distance_baseline"]=fit(x[:,:-1],y,b,1)
    out["distance_plus_bee"]=fit(x,y,b,1)
    out["bee_residual_sd"]=float(np.std(x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]))
    if panel=="primary":
        out["block_cv"]=cv(d,y,cols)
        deletions=[]
        for g in sorted(set(b)):
            ok=b!=g
            if np.linalg.matrix_rank(x[ok])==x.shape[1]:
                deletions.append(float(np.linalg.lstsq(x[ok],y[ok],rcond=None)[0][-1]))
        out["leave_one_block"]={"valid":len(deletions),"min":min(deletions) if deletions else None,
                                "max":max(deletions) if deletions else None}
        if "Archipelago" in d:
            # Alternative clustering, only complete published archipelago labels.
            ok=d.Archipelago.notna()&d.Archipelago.astype(str).str.strip().ne("")
            out["archipelago_cluster"]=fit(x[ok],y[ok],d.loc[ok,"Archipelago"].to_numpy(str),x.shape[1]-1)
    return out

def self_test():
    rng=np.random.default_rng(42);n=120;b=np.repeat(np.arange(20),6)
    z=rng.normal(size=n);bee=rng.normal(size=n)
    x=np.column_stack([np.ones(n),z,bee]);y=.4+.1*z-.2*bee+rng.normal(0,.01,n)
    r=fit(x,y,b,2);assert r["status"]=="fit" and abs(r["beta"]+.2)<.01
    assert fit(x[:40],y[:40],b[:40],2)["status"]=="insufficient_support"
    a=[{"status":"fit","p":.01},{"status":"fit","p":.03},{"status":"insufficient_support"}];holm(a)
    assert np.allclose([v["holm_p"] for v in a],[.03,.06,1])
    f=pd.DataFrame({"island_id":["a","a","a"],"accepted_species":["A a","A b","B a"],"origin_status":["native"]*3})
    l=pd.DataFrame({"accepted_species":f.accepted_species,"trait_name":["self_incompatibility"]*3,"normalized_value":["SC","SC","SI"],"evidence_scope":["species_direct"]*3,"evidence_quality":["high"]*3})
    q=counts(f,l,"all_recorded").iloc[0]
    assert q.self_compatibility_n==3 and np.isclose(q.self_compatibility_y,2/3) and np.isclose(q.self_compatibility_genus_y,.5)
    print("MARSHALL_BEE_RICHNESS_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ["flora","ledger","geography","work","out"]:p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test();return
    for k,h in LOCK.items():
        if digest(getattr(a,k))!=h:raise ValueError("protected source hash mismatch "+k)
    a.work.mkdir(parents=True,exist_ok=True);a.out.parent.mkdir(parents=True,exist_ok=True)
    r=requests.get(URL,timeout=(30,60));r.raise_for_status();j=r.json()
    assert j["doi"]==DOI and str(j["id"])=="23222636"
    z=a.work/"Data.zip";data={x["key"]:x for x in j["files"]}
    get(data["Data.zip"]["links"]["self"],z,300_000_000)
    assert digest(z)==DATA_SHA;extract(z,a.work/"data")
    root=a.work/"data"/"Data";g=gpd.read_file(root/"islands.shp")
    c,_=read_public_csv(root/"islandspecieslist.csv");m,_=read_public_csv(root/"model_table.csv")
    assert len(g)==309 and len(c)==11424 and len(m)==305
    m,table=audit_tables(g,c,m);assert table["model_eligible"]==289
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    assert len(geo)==8264 and geo.island_id.is_unique and len(flora)==1039757 and not flora.duplicated(["island_id","accepted_species"]).any()
    gd=a.work/"gshhg";gd.mkdir(exist_ok=True);target,ta=polygons(geo,gd);assert ta["exact_polygon_ids"]==8264
    q=pairs(g,target);assert len(q)==468
    matches={}
    for t in THRESHOLDS:
        assert len(unique(q,t))==EXPECTED[t]
        z=strict_unique(q,t,g).merge(m[m.model_eligible][["sid","FinalRichNat","n_records","Cov","coverage_adj","Archipelago"]],on="sid",validate="one_to_one")
        assert len(z)=={.8:258,.9:225,.95:153}[t]
        matches[t]=z.merge(geo,on="island_id",validate="one_to_one")
    frames={s:counts(flora,ledger,s) for s in ("all_recorded","high_only","literal_native")}
    primary=matches[.9].merge(frames["all_recorded"],on="island_id",validate="one_to_one")
    for region,expected in EXPECTED_N.items():
        z=primary[primary.analysis_regime.eq(region)]
        assert [int(z[k+"_n"].ge(10).sum()) for k in ATOMIC]==expected
    result=[]
    for panel,scope,t,n,effort,plant_cov,genus_equal in PANELS:
        d=matches[t].merge(frames[scope],on="island_id",validate="one_to_one")
        family=[];conditional=[]
        for region in REGIONS:
            z=d[d.analysis_regime.eq(region)]
            for endpoint in ATOMIC:
                info={"panel":panel,"scope":scope,"region":region,"endpoint":endpoint,"sc_conditioned":False}
                family.append(info|estimate(z,endpoint,panel,n,effort,plant_cov,genus_equal))
                if endpoint in FLORAL:
                    info=info|{"sc_conditioned":True}
                    conditional.append(info|estimate(z,endpoint,panel,n,effort,plant_cov,genus_equal,True))
        holm(family);holm(conditional);result.extend(family+conditional)
    assert len(result)==len(PANELS)*22
    report={"source_doi":DOI,"data_sha256":DATA_SHA,"protected_parent_hashes":LOCK,
            "primary_roster_replayed":EXPECTED_N,"panels":result,
            "estimand":"Equal-island OLS proportion change per log10(FinalRichNat+1), regional fits, distance/area/climate and original published log10(coverage_adj+0.01). CR1 spatial-cluster t. Primary Holm14; conditional Holm8, sensitivities separately corrected. Genus-equal composition sensitivity, not within-genus evolution. SC-conditioned models not causal mediation. Distance coefficients per within-roster SD. Block-equal CV MSE comparison on identical test rows.",
            "warning":"Exploratory cross-sectional species-richness association; not visitation, pollen transfer, actual historical loss, native Bombus, independent occurrence-source replication or causal selection. No Article A/B change."}
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for v in result:print("MARSHALL_BEE_RICHNESS_PANEL "+json.dumps(v,allow_nan=False),flush=True)
    print("MARSHALL_BEE_RICHNESS_COMPLETE "+str(len(result)),flush=True)
if __name__=="__main__":main()
