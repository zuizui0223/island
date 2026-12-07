"""Diagnose separation/rank failures and audit conditioning on measured richness.
Post-result sensitivity; positive family records only, no biological absences or floral fit.
"""
import argparse,json,math,warnings
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from hawkmoth_historical_doi_direct_contrast import prepare,paired_poisson
from hawkmoth_historical_doi_gradient import ARCHIVE,DIST,COV,EXPECTED,design,fit,holm2
from hawkmoth_global_gbif_collect import polygons,collect,summary,dump,SCOPE
from hawkmoth_historical_doi_support import acquire,normalize,DOI
from chapter1_flower_axis_decoupling import LOCK,digest

def diagnose(X,y,blocks,pool):
    n,k=X.shape
    report={"n":n,"columns":k,"design_rank":int(np.linalg.matrix_rank(X)),"blocks":len(set(blocks)),"groups":[]}
    for j in range(2):
        q={"total":int(y[:,j].sum())}
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                r=sm.GLM(y[:,j],X,family=sm.families.Poisson(),offset=np.full(n,math.log(pool[j]))).fit(maxiter=200,tol=1e-10)
            mu=np.asarray(r.fittedvalues);H=X.T@(mu[:,None]*X)
            q.update(converged=bool(r.converged),finite_parameters=bool(np.isfinite(r.params).all()),
                     max_abs_parameter=float(np.max(np.abs(r.params))),information_rank=int(np.linalg.matrix_rank(H)),
                     information_condition=float(np.linalg.cond(H)),min_fitted=float(mu.min()),
                     score_max=float(np.max(np.abs(X.T@(y[:,j]-mu)))),
                     score_tolerance=float(1e-5*(1+y[:,j].sum())),
                     warnings=sorted({type(v.message).__name__ for v in w}))
            if not q["converged"] or not q["finite_parameters"]:q["failure"]="nonconvergence_or_nonfinite"
            elif q["information_rank"]<k:q["failure"]="information_rank"
            elif q["score_max"]>q["score_tolerance"]:q["failure"]="score_residual"
            else:q["failure"]=None
        except Exception as e:q["failure"]=type(e).__name__+": "+str(e)[:160]
        report["groups"].append(q)
    report["prior_estimator_returned_fit"]=paired_poisson(X,y,blocks,pool) is not None
    return report

def analyse(d,M,y,islong,groups,mask,covs,exclude_zero_regions=False,diagnostics=False):
    ok=mask & d[[DIST,*covs,"analysis_regime","spatial_block"]].notna().all(axis=1).to_numpy()
    dd=d.loc[ok].reset_index(drop=True); yy=y[ok];m=M[ok]
    region={}
    for r in sorted(dd.analysis_regime.unique()):
        sel=dd.analysis_regime.eq(r).to_numpy()
        region[r]={"n":int(sel.sum()),"group_total":yy[sel].sum(0).astype(int).tolist(),
                   "zero_measured":int((yy[sel].sum(1)==0).sum())}
    excluded=[r for r,x in region.items() if min(x["group_total"])==0]
    original_n=len(dd)
    if exclude_zero_regions:
        keep=~dd.analysis_regime.isin(excluded).to_numpy()
        dd=dd.loc[keep].reset_index(drop=True);yy=yy[keep];m=m[keep]
    blocks=dd.spatial_block.to_numpy(str);g=len(set(blocks));n=len(dd)
    out={"n":n,"blocks":g,"n_before_exclusion":original_n,"region_support_before":region,
         "zero_group_regions":excluded,"excluded_zero_group_regions":excluded if exclude_zero_regions else [],
         "zero_measured":int((yy.sum(1)==0).sum()),"status":"insufficient_support"}
    if n<50 or g<10:return out
    X,names=design(dd,covs);pool=np.array([islong.sum(),(~islong).sum()])
    if diagnostics:out["original_poisson_diagnostics"]=diagnose(X,yy,blocks,pool)
    raw=yy[:,0]-yy[:,1];norm=100*(yy[:,0]/pool[0]-yy[:,1]/pool[1])
    Y=np.column_stack([yy,raw,norm])
    lin=fit(X,Y,blocks)
    poi=paired_poisson(X,yy,blocks,pool)
    out["predictors"]=names
    out["poisson"]=poi
    if lin is not None:
        res,w=lin
        out["linear"]=dict(zip(["long_count","other_count","raw_difference","pool_normalized_difference_pp"],res))
        for r in res:
            r["per_doubling"]=r["beta"]*math.log(2)
        assert abs(res[2]["beta"]-res[0]["beta"]+res[1]["beta"])<1e-10
    else:out["linear"]=None
    if poi is not None and lin is not None:
        q=holm2([poi["long_minus_other"]["p"],res[2]["p"]])
        poi["long_minus_other"]["holm2"]=q[0];res[2]["holm2"]=q[1]
    # Fixed observed species roster; condition on genus composition and
    # preserve number of labels in each genus. Zero measured islands remain.
    if lin is not None and diagnostics:
        a=w@m;p=islong.astype(float);p0=p.copy()
        for ids in groups:p0[ids]=p[ids].mean()
        scale=100*(1/pool[0]+1/pool[1])
        observed=float(scale*(a@(p-p0)))
        baseline=float(100*(a@p0/pool[0]-a@(1-p0)/pool[1]))
        assert abs(res[3]["beta"]-baseline-observed)<1e-10
        active=[ids for ids in groups if len(ids)>1 and np.ptp(p[ids])>0 and np.ptp(a[ids])>1e-12]
        rng=np.random.default_rng(20261202);null=[]
        for _ in range(9999):
            v=p.copy()
            for ids in active:v[ids]=rng.permutation(p[ids])
            null.append(float(scale*(a@(v-p0))))
        null=np.asarray(null)
        out["genus_permutation"]={"active_genera":len(active),"p":float((1+(np.abs(null)>=abs(observed)-1e-12).sum())/10000),
                                 "baseline":baseline,"within_genus":observed}
    out["status"]="fit" if poi is not None and lin is not None else "partial_or_failed"
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","geography","work","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    t=json.loads((a.preflight/"taxonomy.json").read_text());assert len(t["accepted_unique"])==162
    p,s=acquire(a.work);assert digest(p)==ARCHIVE
    n,traits,screen=normalize(p,a.work,t);assert len(traits)==151
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    acc,flow=collect(n,islands,traits);assert flow["exact_nominal_island_rows"]==49175
    report={"scope":"post-result selection sensitivity; no inference about biological absence or colonization","doi":DOI,"source_sha256":ARCHIVE,"scopes":{}}
    for scope in SCOPE:
        _,su=summary(acc[scope],geo,traits,scope);gg=su["global"]
        assert (gg["islands_with_positive_records"],gg["islands_ge5_measured"],gg["blocks_ge5_measured"])==EXPECTED[scope]
        d,M,y,L,G,threshold=prepare(acc[scope],traits,geo)
        allmask=np.ones(len(d),dtype=bool)
        out={"threshold_mm":threshold,"global_pool":[int(L.sum()),int((~L).sum())]}
        for k in (0,1,2,3,4,5):
            mask=d.n_measured.ge(k).to_numpy()
            for tag,covs in [("base",COV),("records",COV+["log_records"])]:
                name=f"min{k}_{tag}"
                out[name]=analyse(d,M,y,L,G,mask,covs,exclude_zero_regions=True,diagnostics=(k==0 and tag=="base"))
        # Preserve the originally failing specification rather than silently change it.
        for tag,covs in [("base",COV),("records",COV+["log_records"])]:
            out["original_all_"+tag]=analyse(d,M,y,L,G,allmask,covs,False,True)
        report["scopes"][scope]=out
    dump(a.out/"receipt.json",report)
    # Concise aggregate log; full details are in the receipt.
    for s,ss in report["scopes"].items():
        for k,x in ss.items():
            if not isinstance(x,dict):continue
            z=x.get("poisson")
            print("SELECTION_RESULT",json.dumps({"scope":s,"panel":k,"n":x["n"],"blocks":x["blocks"],"status":x["status"],"zero_group_regions":x["zero_group_regions"],"relative":z["long_minus_other"] if z else None,"linear":x.get("linear"),"diagnostic":x.get("original_poisson_diagnostics"),"genus_permutation":x.get("genus_permutation"),"region_support":x["region_support_before"]},allow_nan=False),flush=True)
if __name__=="__main__":main()
