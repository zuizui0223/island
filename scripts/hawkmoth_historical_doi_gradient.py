"""Exploratory global animal-side gradient on the frozen historical DOI support roster."""
import argparse,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import t as student
from hawkmoth_global_gbif_collect import polygons,collect,summary,dump,SCOPE
from hawkmoth_historical_doi_support import acquire,normalize,DOI
from chapter1_flower_axis_decoupling import LOCK,digest

ARCHIVE="f163be6bc051ab6f582d571258e9f0473dfdc3ee452fa5d598f386d1f1e1b5ca"
DIST="log_distance_to_continent_km"
COV=["log_island_area_km2","climate_pc1","climate_pc2","climate_pc3","climate_pc4"]
NMIN=50
GMIN=10
EXPECTED={"known_1km":(604,50,28),"including_unknown":(700,58,31)}
SEED=20261202
DRAWS=9999

def design(d,covs,effort=False):
    # Equal-island weights; distance in original natural-log units.
    x=[np.ones(len(d)),d[DIST].to_numpy(float)]
    names=["intercept",DIST]
    for c in covs+(['log_records','coverage'] if effort else []):
        v=d[c].to_numpy(float)
        if np.std(v)<=1e-12:raise ValueError("constant covariate "+c)
        x.append((v-v.mean())/v.std());names.append(c)
    regions=sorted(d.analysis_regime.unique())
    for r in regions[1:]:
        x.append(d.analysis_regime.eq(r).to_numpy(float));names.append(r)
    return np.column_stack(x),names

def fit(X,Y,blocks):
    n,k=X.shape;g=len(set(blocks))
    if n<=k or g<=k or np.linalg.matrix_rank(X)<k:return None
    inv=np.linalg.inv(X.T@X); coef=inv@X.T@Y
    res=Y-X@coef
    a=(X@inv[:,1])[:,None]*res
    u=np.stack([a[blocks==b].sum(0) for b in sorted(set(blocks))])
    var=np.sum(u*u,axis=0)*g/(g-1)*(n-1)/(n-k)
    se=np.sqrt(np.maximum(var,0));b=coef[1];crit=student.ppf(.975,g-1)
    ans=[]
    for j in range(Y.shape[1]):
        if se[j]<=1e-14:ans.append({"beta":float(b[j]),"p":None,"se":float(se[j]),"interval":None});continue
        ans.append({"beta":float(b[j]),"se":float(se[j]),"interval":[float(b[j]-crit*se[j]),float(b[j]+crit*se[j])],"p":float(2*student.sf(abs(b[j]/se[j]),g-1))})
    return ans, X@inv[:,1]

def holm2(x):
    v=[1. if z is None else z for z in x];order=np.argsort(v);q=[1.,1.];q[order[0]]=min(1.,2*v[order[0]]);q[order[1]]=max(q[order[0]],v[order[1]]);return q

def length_components(acc,traits):
    keys=sorted(traits)
    v=np.array([math.log(traits[k]["proboscis_mm"]) for k in keys])
    g=[traits[k].get("genus") for k in keys]
    if any(not z for z in g):raise ValueError("missing verified accepted genus")
    ix={k:j for j,k in enumerate(keys)}
    groups=defaultdict(list)
    for j,z in enumerate(g):groups[z].append(j)
    mu=v.copy()
    for inds in groups.values():mu[inds]=np.mean(v[inds])
    M=[];rows=[];threshold=float(np.quantile(v,.75))
    for i,a in sorted(acc.items()):
        m=sorted(a["measured"])
        if len(m)<5:continue
        weights=np.zeros(len(keys))
        weights[[ix[k] for k in m]]=1/len(m)
        M.append(weights)
        rows.append({"island_id":i,"mean_log_mm":float(weights@v),"genus_component":float(weights@mu),
                     "within_genus":float(weights@(v-mu)),"long_share":float(weights@(v>=threshold)),
                     "coverage":len(m)/len(a["keys"]),"log_records":math.log1p(a["n_records"]),
                     "log_recorded_richness":math.log1p(len(a["keys"])),
                     "measured_species":len(m),"dataset_count":len(a["datasets"])})
    d=pd.DataFrame(rows)
    assert np.allclose(d.mean_log_mm,d.genus_component+d.within_genus,atol=1e-12)
    return d,np.asarray(M),v,mu,list(groups.values()),float(np.exp(threshold))

def components_panel(d,M,v,mu,groups,covs,effort=False,diagnostics=False):
    required=[DIST,*covs,"analysis_regime","spatial_block"]+(['log_records','coverage'] if effort else [])
    z=d[required].notna().all(axis=1)
    idx=np.flatnonzero(z.to_numpy())
    dd=d.iloc[idx].reset_index(drop=True);m=M[idx]
    n=len(dd);blocks=dd.spatial_block.to_numpy(str);g=len(set(blocks))
    report={"n":n,"blocks":g,"regions":dd.analysis_regime.value_counts().to_dict(),"status":"insufficient_support"}
    if n<NMIN or g<GMIN:return report
    X,names=design(dd,covs,effort);names_y=["mean_log_mm","genus_component","within_genus","long_share"]
    Y=dd[names_y].to_numpy(float)
    f=fit(X,Y,blocks)
    if f is None:return report|{"status":"rank_or_df_failure"}
    result,weights=f
    out=dict(zip(names_y,result))
    assert abs(out["mean_log_mm"]["beta"]-out["genus_component"]["beta"]-out["within_genus"]["beta"])<1e-10
    q=holm2([out["mean_log_mm"]["p"],out["within_genus"]["p"]])
    out["mean_log_mm"]["holm2"]=q[0];out["within_genus"]["holm2"]=q[1]
    # Translate the log-distance slope to doubling (1+distance in km).
    for k in names_y[:3]:
        out[k]["pct_per_doubling_1plus_km"]=100*math.expm1(out[k]["beta"]*math.log(2))
        if out[k]["interval"]:out[k]["pct_interval"]=[100*math.expm1(x*math.log(2)) for x in out[k]["interval"]]
    report.update(status="fit",predictors=names,results=out)
    if diagnostics:
        # Fixed incidence, coherent species-label permutations within genus across all islands.
        # Not a geography resampling CI or proof that residual species were selected.
        w=weights@m;obs=float(w@(v-mu))
        active=[x for x in groups if len(x)>1 and np.ptp(v[x])>1e-12 and np.ptp(w[x])>1e-12]
        assert abs(obs-out["within_genus"]["beta"])<1e-10
        rng=np.random.default_rng(SEED);null=[]
        for _ in range(DRAWS):
            a=v.copy()
            for x in active:a[x]=rng.permutation(v[x])
            null.append(float(w@(a-mu)))
        null=np.array(null)
        report["within_genus_coherent_permutation"]={"active_genera":len(active),"draws":DRAWS,"p_two_sided":float((1+np.sum(np.abs(null)>=abs(obs)-1e-12))/(DRAWS+1)),"null_range":np.quantile(null,[.025,.5,.975]).tolist()}
        # Fixed full-data design for delete-block sensitivity, recalculate rank after removal.
        loo=[]
        for b in sorted(set(blocks)):
            keep=blocks!=b
            try:
                Xk,_=design(dd.loc[keep],covs,effort)
                ff=fit(Xk,Y[keep],blocks[keep])
                if ff is not None:loo.append([r["beta"] for r in ff[0]])
            except (ValueError,np.linalg.LinAlgError):pass
        a=np.asarray(loo)
        report["delete_block"]={"valid":len(loo),"planned":g,"beta_ranges":{k:[float(a[:,j].min()),float(a[:,j].max())] for j,k in enumerate(names_y)} if len(loo) else {}}
    return report

def richness_panel(acc,geo):
    # Only positive-record islands; conditional observed richness, not absolute richness.
    d=pd.DataFrame([{"island_id":i,"response":math.log1p(len(a["keys"])),"log_records":math.log1p(a["n_records"])} for i,a in acc.items()]).merge(geo,on="island_id",validate="one_to_one")
    out={}
    for label,extra in [("area_climate_region",[]),("plus_record_count",["log_records"])]:
        cols=[DIST,*COV,*extra,"analysis_regime","spatial_block"]
        dd=d.dropna(subset=cols);n=len(dd);g=dd.spatial_block.nunique()
        report={"n":n,"blocks":int(g),"status":"insufficient_support"}
        if n>=NMIN and g>=GMIN:
            X,_=design(dd,COV+extra);f=fit(X,dd[["response"]].to_numpy(),dd.spatial_block.to_numpy(str))
            if f is not None:report.update(status="fit",result=f[0][0])
        out[label]=report
    return out

def test():
    # Additive regression coefficients on identical design and coherent membership.
    rng=np.random.default_rng(9);n=60
    d=pd.DataFrame({DIST:rng.normal(size=n),"log_island_area_km2":rng.normal(size=n),"analysis_regime":["a"]*30+["b"]*30})
    X,_=design(d,["log_island_area_km2"]);a=rng.normal(size=n);b=rng.normal(size=n)
    f,_=fit(X,np.column_stack([a+b,a,b]),np.repeat(np.arange(20),3))
    assert abs(f[0]["beta"]-f[1]["beta"]-f[2]["beta"])<1e-12
    assert np.allclose(holm2([.01,.03]),[.02,.03])
    print("GLOBAL_GRADIENT_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","geography","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    t=json.loads((a.preflight/"taxonomy.json").read_text())
    assert len(t["accepted_unique"])==162
    p,s=acquire(a.work)
    assert digest(p)==ARCHIVE,"historical archive hash mismatch"
    n,traits,screen=normalize(p,a.work,t);assert len(traits)==151
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    assert len(geo)==8264 and geo.island_id.is_unique
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    acc,flow=collect(n,islands,traits);assert flow["exact_nominal_island_rows"]==49175
    report={"source_doi":DOI,"source_sha256":ARCHIVE,"geography_sha256":LOCK["geography"],"scope":"exploratory animal-side 2010-2021; observed incidence only","geometry":gr,"record_flow":flow,"scopes":{}}
    for scope in SCOPE:
        _,su=summary(acc[scope],geo,traits,scope)
        global_=su["global"];assert (global_["islands_with_positive_records"],global_["islands_ge5_measured"],global_["blocks_ge5_measured"])==EXPECTED[scope]
        d,M,v,mu,groups,threshold=length_components(acc[scope],traits)
        d=d.merge(geo[["island_id",DIST,*COV,"analysis_regime","spatial_block"]],on="island_id",how="left",validate="one_to_one",sort=False)
        for c in [DIST,*COV]:d[c]=pd.to_numeric(d[c],errors="coerce").replace([np.inf,-np.inf],np.nan)
        report["scopes"][scope]={"support":global_,"measured_feeder_upper_quartile_mm":threshold,
          "primary":components_panel(d,M,v,mu,groups,COV,diagnostics=True),
          "area_region_sensitivity":components_panel(d,M,v,mu,groups,COV[:1]),
          "record_count_coverage_sensitivity":components_panel(d,M,v,mu,groups,COV,effort=True),
          "observed_family_richness":richness_panel(acc[scope],geo)}
    dump(a.out/"receipt.json",report);print("GRADIENT_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
