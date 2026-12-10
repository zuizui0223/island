"""Geographic upper-bound audit of targeted observation capacity (no new observations)."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix

QSHA="c643b8432e04de0392867028810606f0f60f5a1d45b94bca1e28a1696ffc292d"
GSHA="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
GATE=dict(background_record_count=50,background_spatial_units=3,
          background_temporal_units=2,distinct_dataset_count=2,latest_background_year=2006)
REGIONS=("northern_midlatitude","northern_high_latitude","tropical","southern_extratropical")

def counts(d):
    return {"islands":len(d),"blocks":int(d.spatial_block.nunique()),
            "detected_qualified":int(d.ret.sum()),"nondetected_qualified":int(d.neg.sum()),
            "known_low_effort_positive":int((d.known_positive&~d.ret).sum()),
            "unknown_candidates":int((~d.known_positive&~d.neg).sum()),
            "positive_block_upper_bound":int(d.loc[~d.neg,"spatial_block"].nunique()),
            "negative_block_upper_bound":int(d.loc[~d.known_positive,"spatial_block"].nunique())}

def feasible(d,by_source=False,block_min=10,total_min=50):
    """Optimistic binary allocation: all included effort could qualify.
    x_i=1 prospective detection, 0 prospective non-detection. Known positive
    and historical qualified non-detection fixed for the bound, not recoded.
    Distinct block coverage enforced by binary indicators for both arms.
    """
    n=len(d); k=int(d.spatial_block.nunique())
    if n<max(20,total_min) or k<block_min:return False
    if int((~d.neg).sum())<10 or int((~d.known_positive).sum())<10:return False
    if d.loc[~d.neg,"spatial_block"].nunique()<block_min:return False
    if d.loc[~d.known_positive,"spatial_block"].nunique()<block_min:return False
    lo=np.zeros(n+2*k); hi=np.ones(n+2*k)
    lo[:n]=d.known_positive.to_numpy(dtype=int)
    hi[:n]=(~d.neg).to_numpy(dtype=int)
    assert np.all(lo<=hi)
    bc=pd.Categorical(d.spatial_block); blocks=bc.codes
    specs=[]
    def add(ix,val,l,u):specs.append((ix,val,l,u))
    add(np.arange(n),np.ones(n),10,n-10)
    if by_source:
        for label in d.source_region_id.unique():
            ix=np.flatnonzero(d.source_region_id.to_numpy()==label)
            if len(ix)<20:return False
            add(ix,np.ones(len(ix)),10,len(ix)-10)
    for b in range(k):
        ix=np.flatnonzero(blocks==b)
        add(np.r_[ix,n+b],np.r_[np.ones(len(ix)),-1],0,np.inf)
        add(np.r_[ix,n+k+b],np.r_[np.ones(len(ix)),1],-np.inf,len(ix))
    if block_min:
        add(np.arange(n,n+k),np.ones(k),block_min,np.inf)
        add(np.arange(n+k,n+2*k),np.ones(k),block_min,np.inf)
    mat=lil_matrix((len(specs),n+2*k)); lower=[];upper=[]
    for i,(ix,v,l,u) in enumerate(specs):
        mat[i,ix]=v; lower.append(l);upper.append(u)
    out=milp(np.zeros(n+2*k),integrality=np.ones(n+2*k),bounds=Bounds(lo,hi),
             constraints=LinearConstraint(mat.tocsr(),np.array(lower),np.array(upper)),
             options={"time_limit":30})
    if out.status==2:return False
    if out.status!=0:raise RuntimeError(f"solver unresolved: {out.status}")
    x=np.rint(out.x[:n]).astype(bool)
    assert x[d.known_positive.to_numpy()].all() and not x[d.neg.to_numpy()].any()
    assert min(int(x.sum()),int((~x).sum()))>=10
    assert min(d.loc[x,"spatial_block"].nunique(),d.loc[~x,"spatial_block"].nunique())>=block_min
    if by_source:
        for label in d.source_region_id.unique():
            v=x[d.source_region_id.to_numpy()==label]
            assert min(v.sum(),(~v).sum())>=10
    return True

def report(d):
    return {**counts(d),"count_10_each":feasible(d,block_min=0,total_min=20),
            "block_10_each":feasible(d,block_min=10,total_min=20),
            "full_50_islands_10_blocks_each":feasible(d,block_min=10,total_min=50)}

def synthetic():
    s=pd.DataFrame({"spatial_block":[str(i//5) for i in range(50)],
                    "source_region_id":"synthetic","known_positive":False,
                    "ret":False,"neg":False})
    assert feasible(s,by_source=True)
    s.spatial_block=[str(i//20) for i in range(50)]
    assert not feasible(s)
    assert feasible(s,block_min=0)
    s.known_positive=True
    assert not feasible(s,block_min=0)
    print("GEOGRAPHIC_CAPACITY_SYNTHETIC_PASS",flush=True)

def main(a):
    synthetic()
    assert hashlib.sha256(a.qualification.read_bytes()).hexdigest()==QSHA
    assert hashlib.sha256(a.geography.read_bytes()).hexdigest()==GSHA
    with zipfile.ZipFile(a.qualification) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open("output/nee_projected_channel_state.csv"),dtype=str,
            usecols=["island_id","channel_id","source_state","source_region_id","observation_state",*GATE])
    d=d[d.channel_id.eq("bombus")&d.source_state.eq("available")].copy()
    assert len(d)==7154 and d.island_id.is_unique
    effort=d[list(GATE)].apply(pd.to_numeric,errors="coerce")
    p=effort.ge(pd.Series(GATE))
    p["latest_background_year"] &= effort.latest_background_year.le(2026)
    d["fails"]=(~p).sum(axis=1)
    d["ret"]=d.fails.eq(0)&d.observation_state.eq("detected")
    d["neg"]=d.fails.eq(0)&d.observation_state.eq("adequate_non_detection")
    d["known_positive"]=d.observation_state.eq("detected")
    assert (int(d.ret.sum()),int(d.neg.sum()))==(144,23)
    labels=sorted(d.loc[d.neg,"source_region_id"].unique())
    d=d[d.source_region_id.isin(labels)].copy()
    assert len(labels)==12 and len(d)==587
    g=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str},
                 usecols=["island_id","spatial_block","analysis_regime"])
    assert len(g)==8264 and g.island_id.is_unique
    j=d.merge(g,on="island_id",how="inner",validate="one_to_one")
    assert j.spatial_block.notna().all() and j.analysis_regime.isin(REGIONS).all()
    groups=[]
    # Stable anonymous group numbers; no source or island identifiers emitted.
    for k,label in enumerate(labels,1):
        f=j[j.source_region_id.eq(label)].copy()
        groups.append({"group":k,"historical_n":int(d.source_region_id.eq(label).sum()),
                       "corrected_n":len(f),
                       "regime_counts":{r:int(f.analysis_regime.eq(r).sum()) for r in REGIONS},
                       "all":report(f),
                       "near":report(f[f.fails.le(2)].copy()),
                       "block_sizes":sorted(f.groupby("spatial_block").size().astype(int).tolist(),reverse=True)})
    target=[x for x in groups if x["historical_n"]==69 and x["all"]["nondetected_qualified"]==5]
    assert len(target)==1 and target[0]["all"]["blocks"]==3 and target[0]["regime_counts"]["tropical"]==69
    region_panels=[]
    for region in REGIONS:
        q=j[j.analysis_regime.eq(region)].copy()
        for scope in ("all","near"):
            u=q if scope=="all" else q[q.fails.le(2)].copy()
            rows=[];keep=[]
            for k,label in enumerate(labels,1):
                f=u[u.source_region_id.eq(label)]
                if f.empty:continue
                row={"group":k,**report(f)}
                rows.append(row)
                if row["count_10_each"]:keep.append(label)
            pooled=u[u.source_region_id.isin(keep)].copy()
            v={"region":region,"scope":scope,"all_candidate_counts":counts(u),"source_strata":rows,
               "count_feasible_source_strata":len(keep),
               "pooled_count_feasible_strata":counts(pooled),
               "pooled_50_and_10_each_blocks":feasible(pooled,by_source=True)}
            region_panels.append(v)
            print("REGIONAL_CAPACITY",json.dumps({k:v[k] for k in ("region","scope","all_candidate_counts","count_feasible_source_strata","pooled_count_feasible_strata","pooled_50_and_10_each_blocks")},allow_nan=False),flush=True)
    result={"qualification_sha256":QSHA,"geography_sha256":GSHA,
            "historical_islands":len(d),"corrected_matched_islands":len(j),
            "unmatched_historical_islands":len(d)-len(j),"historical_source_labels":len(labels),
            "groups":groups,"previous_69_island_priority":target[0],
            "regional_panels":region_panels,
            "full_group_pass_all":sum(x["all"]["full_50_islands_10_blocks_each"] for x in groups),
            "full_group_pass_near":sum(x["near"]["full_50_islands_10_blocks_each"] for x in groups),
            "pooled_region_passes":sum(x["pooled_50_and_10_each_blocks"] for x in region_panels),
            "native_source_status_verified":False,"new_occurrences_retrieved":False,
            "plant_outcomes_opened":False,"biological_fit":False,
            "warning":"Optimistic geographic/count feasibility only; no actual new state, native source applicability, detection probability or statistical power. Fixed historical states are not recoded. Geography/source labels do not establish independent sampling."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("GEOGRAPHIC_CAPACITY_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("qualification","geography","out"):p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
