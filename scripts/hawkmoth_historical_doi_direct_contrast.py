"""Post-result direct comparison of long vs other measured hawkmoth count gradients.
Historical GBIF record incidence, not biological absence, survival or colonization.
"""
import argparse,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t as student
from hawkmoth_historical_doi_gradient import ARCHIVE,DIST,COV,EXPECTED,design,fit,holm2
from hawkmoth_global_gbif_collect import polygons,collect,summary,dump,SCOPE
from hawkmoth_historical_doi_support import acquire,normalize,DOI
from chapter1_flower_axis_decoupling import LOCK,digest

def interval(b,se,g):
    if not np.isfinite(se) or se<=1e-14:return {"beta":float(b),"se":float(se),"interval":None,"p":None}
    c=student.ppf(.975,g-1)
    return {"beta":float(b),"se":float(se),"interval":[float(b-c*se),float(b+c*se)],"p":float(2*student.sf(abs(b/se),g-1))}

def paired_poisson(X,y,blocks,pool):
    # Two separate log-mean equations with shared island-level spatial scores.
    # Offset uses global measured pool size, constant within group; it does not
    # stand for a regional accessible species pool. All nuisance slopes can differ.
    n,k=X.shape;g=len(set(blocks))
    if n<=k or g<=k or np.linalg.matrix_rank(X)<k:return None
    infl=[];betas=[];dsp=[]
    for j in range(2):
        if y[:,j].sum()==0:return None
        mod=sm.GLM(y[:,j],X,family=sm.families.Poisson(),offset=np.full(n,math.log(pool[j])))
        r=mod.fit(maxiter=200,tol=1e-10)
        if not r.converged or not np.all(np.isfinite(r.params)):return None
        mu=np.asarray(r.fittedvalues)
        h=X.T@(mu[:,None]*X)
        if np.linalg.matrix_rank(h)<k:return None
        inv=np.linalg.inv(h)
        if np.max(np.abs(X.T@(y[:,j]-mu)))>1e-5*(1+y[:,j].sum()):return None
        infl.append((X@inv[:,1])*(y[:,j]-mu))
        betas.append(float(r.params[1]))
        dsp.append(float(np.sum((y[:,j]-mu)**2/mu)/(n-k)))
    U=np.array([[a[blocks==b].sum() for a in infl] for b in sorted(set(blocks))])
    V=U.T@U*g/(g-1)*(n-1)/(n-k)
    c=np.array([1.,-1.])
    d=interval(betas[0]-betas[1],np.sqrt(max(0.,float(c@V@c))),g)
    out={"long":interval(betas[0],np.sqrt(max(0.,V[0,0])),g),
         "other":interval(betas[1],np.sqrt(max(0.,V[1,1])),g),"long_minus_other":d,
         "joint_slope_covariance":V.tolist(),"pearson_dispersion":dsp}
    for r in [out["long"],out["other"],d]:
        r["pct_per_doubling"]=100*math.expm1(r["beta"]*math.log(2))
        r["pct_interval"]=[100*math.expm1(x*math.log(2)) for x in r["interval"]] if r["interval"] else None
    return out

def prepare(acc,traits,geo):
    keys=sorted(traits);v=np.array([math.log(traits[k]["proboscis_mm"]) for k in keys])
    threshold=np.quantile(v,.75);islong=v>=threshold
    group=defaultdict(list)
    for i,k in enumerate(keys):
        g=traits[k].get("genus")
        if not g:raise ValueError("missing accepted genus")
        group[g].append(i)
    ix={k:i for i,k in enumerate(keys)}
    rows=[];M=[]
    for i,a in sorted(acc.items()):
        m=np.zeros(len(keys))
        m[[ix[k] for k in a["measured"]]]=1
        rows.append({"island_id":i,"n_measured":int(m.sum()),"log_records":math.log1p(a["n_records"]),"coverage":len(a["measured"])/len(a["keys"])})
        M.append(m)
    d=pd.DataFrame(rows).merge(geo[["island_id",DIST,*COV,"analysis_regime","spatial_block"]],on="island_id",how="left",validate="one_to_one",sort=False)
    for c in [DIST,*COV]:d[c]=pd.to_numeric(d[c],errors="coerce").replace([np.inf,-np.inf],np.nan)
    M=np.asarray(M);y=np.column_stack([M@islong.astype(float),M@(~islong).astype(float)])
    assert np.allclose(y.sum(1),d.n_measured)
    return d,M,y,islong,list(group.values()),float(np.exp(threshold))

def panel(d,M,y,islong,groups,mask,covs,diagnostics=False):
    ok=mask & d[[DIST,*covs,"analysis_regime","spatial_block"]].notna().all(axis=1).to_numpy()
    dd=d.loc[ok].reset_index(drop=True);m=M[ok];yy=y[ok]
    n=len(dd);blocks=dd.spatial_block.to_numpy(str);g=len(set(blocks))
    out={"n":n,"blocks":g,"n_zero_long":int((yy[:,0]==0).sum()),"n_zero_other":int((yy[:,1]==0).sum()),"mean_counts":yy.mean(0).tolist() if n else None,"status":"insufficient_support"}
    if n<50 or g<10:return out
    X,names=design(dd,covs);pool=np.array([islong.sum(),(~islong).sum()])
    f=paired_poisson(X,yy,blocks,pool)
    # Raw count and pool-size-normalized absolute contrasts on identical roster.
    Y=np.column_stack([yy,yy[:,0]-yy[:,1],100*(yy[:,0]/pool[0]-yy[:,1]/pool[1])])
    lin=fit(X,Y,blocks)
    if f is None or lin is None:return out|{"status":"rank_or_convergence_failure"}
    results,w=lin
    linear=dict(zip(["long_count","other_count","raw_count_difference","global_pool_fraction_difference_pp"],results))
    for r in linear.values():
        r["effect_per_doubling"]=r["beta"]*math.log(2)
        r["interval_per_doubling"]=[x*math.log(2) for x in r["interval"]] if r["interval"] else None
    assert abs(linear["raw_count_difference"]["beta"]-linear["long_count"]["beta"]+linear["other_count"]["beta"])<1e-10
    q=holm2([f["long_minus_other"]["p"],linear["raw_count_difference"]["p"]])
    f["long_minus_other"]["holm2"]=q[0];linear["raw_count_difference"]["holm2"]=q[1]
    out.update(status="fit",predictors=names,relative_log_count=f,linear_count_contrasts=linear)
    if diagnostics:
        # Permutation reference preserves within-genus number of long species.
        # Center on the conditional expected slope: the genus component need not be zero.
        a=w@m
        p=islong.astype(float);p0=p.copy()
        for inds in groups:p0[inds]=p[inds].mean()
        scale=100*(1/pool[0]+1/pool[1])
        obs=float(scale*(a@(p-p0)))
        genus=float(100*(a@p0/pool[0]-a@(1-p0)/pool[1]))
        assert abs(linear["global_pool_fraction_difference_pp"]["beta"]-genus-obs)<1e-10
        active=[inds for inds in groups if len(inds)>1 and np.ptp(p[inds])>0 and np.ptp(a[inds])>1e-12]
        rng=np.random.default_rng(20261202);null=[]
        for _ in range(9999):
            v=p.copy()
            for inds in active:v[inds]=rng.permutation(p[inds])
            null.append(float(scale*(a@(v-p0))))
        z=np.array(null)
        out["genus_conditioned_label_permutation"]={"active_genera":len(active),"draws":len(z),"expected_genus_mix_beta":genus,"within_genus_residual_beta":obs,"p_two_sided":float((1+np.sum(np.abs(z)>=abs(obs)-1e-12))/(len(z)+1)),"null_range":np.quantile(z,[.025,.5,.975]).tolist()}
        loo=[]
        for b in sorted(set(blocks)):
            keep=blocks!=b
            try:
                XX,_=design(dd.loc[keep],covs)
                r=paired_poisson(XX,yy[keep],blocks[keep],pool)
                if r:loo.append(r["long_minus_other"]["beta"])
            except (ValueError,np.linalg.LinAlgError,OverflowError):pass
        out["relative_delete_block"]={"valid":len(loo),"planned":g,"range": [float(min(loo)),float(max(loo))] if loo else None}
    return out

def test():
    rng=np.random.default_rng(44);n=120
    x=np.linspace(-2,2,n);X=np.column_stack([np.ones(n),x])
    y=np.column_stack([rng.poisson(np.exp(2+.2*x)),rng.poisson(np.exp(2-.3*x))])
    blocks=np.repeat(np.arange(30),4)
    r=paired_poisson(X,y,blocks,[38,113]);rr=paired_poisson(X,y[:,::-1],blocks,[113,38])
    assert r and rr and r["long_minus_other"]["beta"]>0
    assert abs(r["long_minus_other"]["beta"]+rr["long_minus_other"]["beta"])<1e-10
    assert abs(r["long_minus_other"]["se"]-rr["long_minus_other"]["se"])<1e-10
    assert abs(r["long_minus_other"]["se"]**2-(np.array([1,-1])@np.array(r["joint_slope_covariance"])@np.array([1,-1])))<1e-10
    print("PAIRED_COUNT_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","geography","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    t=json.loads((a.preflight/"taxonomy.json").read_text());assert len(t["accepted_unique"])==162
    p,s=acquire(a.work);assert digest(p)==ARCHIVE
    n,traits,screen=normalize(p,a.work,t);assert len(traits)==151
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    acc,flow=collect(n,islands,traits);assert flow["exact_nominal_island_rows"]==49175
    report={"scope":"post-result direct count-slope comparison; historical observed incidence; no plant model","doi":DOI,"archive_sha256":ARCHIVE,"scopes":{}}
    for scope in SCOPE:
        _,su=summary(acc[scope],geo,traits,scope);gg=su["global"]
        assert (gg["islands_with_positive_records"],gg["islands_ge5_measured"],gg["blocks_ge5_measured"])==EXPECTED[scope]
        d,M,y,islong,groups,threshold=prepare(acc[scope],traits,geo)
        mask=d.n_measured.ge(5).to_numpy()
        report["scopes"][scope]={"threshold_mm":threshold,"global_measured_pool":[int(islong.sum()),int((~islong).sum())],
          "primary":panel(d,M,y,islong,groups,mask,COV,True),
          "record_count_sensitivity":panel(d,M,y,islong,groups,mask,COV+["log_records"]),
          "coverage_sensitivity":panel(d,M,y,islong,groups,mask,COV+["log_records","coverage"]),
          "all_positive_family_islands_sensitivity":panel(d,M,y,islong,groups,np.ones(len(d),dtype=bool),COV),
          "all_positive_family_islands_record_adjusted":panel(d,M,y,islong,groups,np.ones(len(d),dtype=bool),COV+["log_records"])}
    dump(a.out/"receipt.json",report);print("DIRECT_CONTRAST_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
