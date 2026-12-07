"""Post-result same-roster diagnostic: absolute counts vs proportional long reach."""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from hawkmoth_historical_doi_gradient import (ARCHIVE,DIST,COV,EXPECTED,design,fit,length_components,holm2)
from hawkmoth_global_gbif_collect import polygons,collect,summary,dump,SCOPE
from hawkmoth_historical_doi_support import acquire,normalize,DOI
from chapter1_flower_axis_decoupling import LOCK,digest

def panel(d,covs):
    names=["family_log1p","long_count","short_count","measured_count","long_share"]
    z=d[[DIST,*covs,"analysis_regime","spatial_block"]].notna().all(axis=1)
    dd=d.loc[z]
    n=len(dd);blocks=dd.spatial_block.to_numpy(str);g=len(set(blocks))
    if n<50 or g<10:return {"status":"insufficient_support","n":n,"blocks":g}
    X,_=design(dd,covs)
    f=fit(X,dd[names].to_numpy(float),blocks)
    if f is None:return {"status":"rank_failure","n":n,"blocks":g}
    out=dict(zip(names,f[0]))
    assert abs(out["measured_count"]["beta"]-out["long_count"]["beta"]-out["short_count"]["beta"])<1e-10
    q=holm2([out["family_log1p"]["p"],out["long_share"]["p"]])
    out["family_log1p"]["holm2"]=q[0];out["long_share"]["holm2"]=q[1]
    for k,r in out.items():
        scale=100 if k=="long_share" else 1
        if k=="family_log1p":
            convert=lambda x:100*math.expm1(x*math.log(2))
        else:convert=lambda x:scale*x*math.log(2)
        r["effect_per_doubling"]=convert(r["beta"])
        r["interval_per_doubling"]=[convert(x) for x in r["interval"]] if r["interval"] else None
    return {"status":"fit","n":n,"blocks":g,"results":out}

def main():
    p=argparse.ArgumentParser()
    for k in ("preflight","geography","work","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    assert digest(a.geography)==LOCK["geography"]
    t=json.loads((a.preflight/"taxonomy.json").read_text());assert len(t["accepted_unique"])==162
    p,s=acquire(a.work);assert digest(p)==ARCHIVE
    n,traits,screen=normalize(p,a.work,t);assert len(traits)==151
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    assert len(geo)==8264 and geo.island_id.is_unique
    islands,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    acc,flow=collect(n,islands,traits);assert flow["exact_nominal_island_rows"]==49175
    report={"scope":"post-result same-roster diagnostic; no independent replication or plant bridge","doi":DOI,"archive_sha256":ARCHIVE,"scopes":{}}
    for scope in SCOPE:
        _,su=summary(acc[scope],geo,traits,scope);gg=su["global"]
        assert (gg["islands_with_positive_records"],gg["islands_ge5_measured"],gg["blocks_ge5_measured"])==EXPECTED[scope]
        d,M,v,mu,groups,threshold=length_components(acc[scope],traits)
        d=d.merge(geo[["island_id",DIST,*COV,"analysis_regime","spatial_block"]],on="island_id",how="left",validate="one_to_one",sort=False)
        for c in [DIST,*COV]:d[c]=pd.to_numeric(d[c],errors="coerce").replace([np.inf,-np.inf],np.nan)
        d["family_log1p"]=d.log_recorded_richness
        d["measured_count"]=d.measured_species
        d["long_count"]=np.rint(d.long_share*d.measured_species).astype(int)
        d["short_count"]=d.measured_count-d.long_count
        assert np.allclose(d.long_count/d.measured_count,d.long_share,atol=1e-12)
        report["scopes"][scope]={"same_roster":panel(d,COV),"record_count_sensitivity":panel(d,COV+["log_records"]),"long_threshold_mm":threshold}
    dump(a.out/"receipt.json",report);print("SAME_ROSTER_RESULT",json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
