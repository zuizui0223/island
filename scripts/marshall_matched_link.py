"""Final matched-roster link audit of the isolation/bee/tube hypothesis.
The omitted-variable slope identity is descriptive, not causal mediation.
Keep the original primary and adverse results; no manuscript modification.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b

END=a.END
REGIONS=b.REGIONS
PARENT=a.PARENT_SHA
SPECS=(
 ("primary","all_recorded",10,"published",False),
 ("raw_effort","all_recorded",10,"raw",False),
 ("no_effort","all_recorded",10,"none",False),
 ("own_flora","all_recorded",10,"published",True),
 ("n30","all_recorded",30,"published",False),
 ("high_only","high_only",10,"published",False),
 ("literal_native","literal_native",10,"published",False),
)

def coefficient(x,y,focus):
    if np.linalg.matrix_rank(x)!=x.shape[1]:raise ValueError("rank deficient")
    return float(np.linalg.lstsq(x,y,rcond=None)[0][focus])

def slope_accounting(x,y,bee_raw):
    # X=[intercept, standardized distance, controls, raw-centered bee].
    # Raw bee response differs from X's last column by an intercept only.
    z=x[:,:-1]
    upstream=coefficient(z,bee_raw,1)
    marginal=coefficient(z,y,1)
    direct=coefficient(x,y,1)
    bee_beta=coefficient(x,y,x.shape[1]-1)
    delta=marginal-direct
    product=upstream*bee_beta
    assert abs(delta-product)<1e-10
    return {"distance_without_bee":marginal,"distance_with_bee":direct,
            "bee_coefficient":bee_beta,"distance_bee_coefficient":upstream,
            "difference_in_distance_slopes":delta,"descriptive_product":product}

def prepare(d,minimum,conditional,effort,plant_richness):
    d=a.prepare(d,minimum,conditional)
    cols=[b.DIST,*b.COV]
    if effort=="published":cols+=["effort"]
    elif effort=="raw":cols+=["raw_effort"]
    if plant_richness:cols+=["own_richness"]
    if conditional:cols+=["sc"]
    cols+=["bee"]
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,END+"_y","spatial_block"])
    d=d[d.spatial_block.astype(str).str.strip().ne("")].sort_values("island_id")
    return d,cols

def fit_panel(d,minimum,conditional,effort,plant_richness):
    d,cols=prepare(d,minimum,conditional,effort,plant_richness)
    n=len(d);g=int(d.spatial_block.nunique())
    out={"n":n,"blocks":g,"distance_sd":float(d[b.DIST].std(ddof=0)) if n else None}
    if n<50 or g<10:return out|{"status":"insufficient_support"}
    x=b.design(d,cols)
    if x is None:return out|{"status":"constant_predictor"}
    if np.linalg.matrix_rank(x)!=x.shape[1]:return out|{"status":"rank_failure"}
    y=d[END+"_y"].to_numpy(float);bee=d.bee.to_numpy(float);groups=d.spatial_block.to_numpy(str)
    out["upstream"]=b.fit(x[:,:-1],bee,groups,1)
    out["distance_without_bee"]=b.fit(x[:,:-1],y,groups,1)
    out["distance_with_bee"]=b.fit(x,y,groups,1)
    out["bee_given_distance"]=b.fit(x,y,groups,x.shape[1]-1)
    out["accounting"]=slope_accounting(x,y,bee)
    # Same data in both nested models; distance last for CV helper.
    cv_cols=cols[1:-1]+[cols[0]]
    out["upstream_block_cv"]=b.cv(d,bee,cv_cols)
    loo=[]
    for block in sorted(set(groups)):
        take=groups!=block
        if np.linalg.matrix_rank(x[take])==x.shape[1]:
            loo.append(slope_accounting(x[take],y[take],bee[take]))
    out["delete_block_ranges"]={k:[min(z[k] for z in loo),max(z[k] for z in loo)] for k in out["accounting"]} if loo else {}
    out["delete_block_valid"]=len(loo)
    return out|{"status":"fit" if out["upstream"]["status"]=="fit" and out["bee_given_distance"]["status"]=="fit" else "cluster_inference_unsupported"}

def matched_source_upstream(matches,region,effort):
    d=matches[matches.analysis_regime.eq(region)].copy()
    d["bee"]=np.log10(d.FinalRichNat+1)
    d["effort"]=np.log10(d.coverage_adj.where(d.coverage_adj.ge(0))+.01)
    d["raw_effort"]=np.log10(d.n_records.where(d.n_records.ge(0))+1)
    cols=[b.DIST,*b.COV]
    if effort=="published":cols+=["effort"]
    elif effort=="raw":cols+=["raw_effort"]
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["bee","spatial_block"])
    d=d[d.spatial_block.astype(str).str.strip().ne("")]
    n=len(d);g=d.spatial_block.nunique()
    x=b.design(d,cols) if n else None
    out={"region":region,"effort":effort,"n":n,"blocks":int(g)}
    if x is None:return out|{"status":"constant_or_empty"}
    return out|b.fit(x,d.bee.to_numpy(float),d.spatial_block.to_numpy(str),1)

def self_test():
    rng=np.random.default_rng(20261205)
    n=120
    d=rng.normal(size=n);z=rng.normal(size=n)
    bee=-.4*d+.3*z+rng.normal(0,.5,n)
    y=.5+.1*d-.2*bee+.05*z+rng.normal(0,.02,n)
    x=np.column_stack([np.ones(n),d,z,bee-bee.mean()])
    q=slope_accounting(x,y,bee)
    assert abs(q["difference_in_distance_slopes"]-q["descriptive_product"])<1e-10
    assert q["distance_bee_coefficient"]<0 and q["bee_coefficient"]<0
    assert q["descriptive_product"]>0
    # Check identity with standardized predictor matrix generated by parent.
    data=pd.DataFrame({"distance":d,"z":z,"bee":bee})
    x=b.design(data,["distance","z","bee"])
    q=slope_accounting(x,y,bee)
    assert np.isclose(q["difference_in_distance_slopes"],q["descriptive_product"])
    print("MARSHALL_MATCHED_LINK_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==PARENT
    parent=json.loads(arg.parent.read_text())
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    rows=[]
    for spec,scope,minimum,effort,pr in SPECS:
        for region in REGIONS:
            d=frames[scope][frames[scope].analysis_regime.eq(region)]
            for sc in (False,True):
                r=fit_panel(d,minimum,sc,effort,pr)
                rows.append({"spec":spec,"scope":scope,"region":region,"sc_conditioned":sc}|r)
    assert len(rows)==28
    primary=[r for r in rows if r["spec"]=="primary"]
    for r in primary:
        old=next(z for z in parent["panels"] if z["panel"]=="primary" and z["region"]==r["region"] and z["endpoint"]==END and z["sc_conditioned"]==r["sc_conditioned"])
        assert r["n"]==old["n"] and r["blocks"]==old["blocks"]
        for k,j in (("distance_without_bee","distance_baseline"),("distance_with_bee","distance_plus_bee")):
            for v in ("beta","se","p"):assert np.isclose(r[k][v],old[j][v],atol=1e-10,rtol=1e-8)
        assert np.isclose(r["bee_given_distance"]["beta"],old["beta"],atol=1e-10,rtol=1e-8)
    tests=[r["upstream"].copy() for r in primary if not r["sc_conditioned"]]
    b.holm(tests)
    for r,t in zip([r for r in primary if not r["sc_conditioned"]],tests):r["upstream_holm2"]=t["holm_p"]
    source=[matched_source_upstream(matches,r,e) for r in REGIONS for e in ("published","raw","none")]
    report={"parent_sha256":PARENT,"parent_replayed":22,"primary_depth_slope_replayed":4,
       "protected_source_hashes":b.LOCK,"source_doi":b.DOI,"source_sha256":b.DATA_SHA,
       "panels":rows,"matched_geography_without_plant_filter":source,
       "estimand":"Log10(FinalRichNat+1) change per one within-roster SD of corrected log mainland distance, conditional on original area/climate/effort. Primary unconditioned northern/tropical upstream Holm2; SC-conditioned and other panels secondary. Exact linear omitted-variable identity: marginal distance slope minus distance slope after adding bee = upstream slope times bee coefficient. This is algebraic accounting, not a mediated effect; no product significance or causal interpretation. Block-held-out prediction and delete-block ranges use same roster.",
       "warning":"Selected endpoint, exploratory cross-sectional link. Distance, richness, plant composition and recording effort may share causes; published effort may depend on richness. Matched cohort is not the original Marshall global model or independent replicate. A positive product cannot establish historical pollinator loss, mechanism, selection or a causal path. No relaxation of 50 islands/10 blocks or Article A/B changes."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for r in rows:print("MARSHALL_MATCHED_LINK_PANEL "+json.dumps(r,allow_nan=False),flush=True)
    print("MARSHALL_MATCHED_LINK_SOURCE "+json.dumps(source,allow_nan=False),flush=True)
    print("MARSHALL_MATCHED_LINK_COMPLETE "+str(len(rows)),flush=True)
if __name__=="__main__":main()
