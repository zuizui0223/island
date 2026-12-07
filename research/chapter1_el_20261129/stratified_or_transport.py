#!/usr/bin/env python3
"""Final matched genus-stratified common-OR diagnostic, retaining Gate 2/PR367 replay.
Same observed margins, folds, donors and unknown-genus fallback. Aggregate output only.
"""
from __future__ import annotations

import argparse
import json
import zipfile
from itertools import combinations

import numpy as np
import pandas as pd
import yaml

from matched_recurrence import (
    ROOT, PINS, REGIONS, FLORAL, BLOCK, REGION, DIST, COV, SEED,
    assert_hash, read_zip, strict_mask, states, make_pair, design,
)

PAIRS = tuple(combinations(FLORAL, 2))
SCOPES = ("strict", "axis", "high", "native", "strict_n30")
ALPHA = 5.
DRAWS = 499
MODELS = ("independent", "joint")
METRICS = ("profile_squared_error", "log_loss", "association_squared_error")


def cells(st):
    a, b = st.T.astype(int)
    return np.eye(4)[2*a+b]  # 00, 01, 10, 11


def independent(p):
    a = p[..., 2] + p[..., 3]
    b = p[..., 1] + p[..., 3]
    return np.stack([(1-a)*(1-b), (1-a)*b, a*(1-b), a*b], axis=-1)


def association(p):
    return p[..., 3] - (p[..., 2]+p[..., 3])*(p[..., 1]+p[..., 3])


def profiles(c, genus, allowed):
    assert len(allowed) == len(np.unique(allowed))
    prior = (c[allowed].sum(0)+.5)/(len(allowed)+2.)
    count = np.bincount(genus[allowed], minlength=int(genus.max())+1)
    s = np.zeros((len(count), 4))
    np.add.at(s, genus[allowed], c[allowed])
    j = (s+ALPHA*prior)/(count[:, None]+ALPHA)
    i = independent(j)
    assert np.allclose(i.sum(1), 1) and np.allclose(j.sum(1), 1)
    assert np.allclose(i[:, 2:].sum(1), j[:, 2:].sum(1))
    assert np.allclose(i[:, [1,3]].sum(1), j[:, [1,3]].sum(1))
    return i, j, count


def common_or_profile(j, prior):
    # Same per-genus marginals as both original models; impose the odds
    # ratio of the smoothed, pooled donor-species four-cell distribution.
    a = j[:, 2] + j[:, 3]
    b = j[:, 1] + j[:, 3]
    target = float(np.log(prior[[0,3]]).sum() - np.log(prior[[1,2]]).sum())
    lo = np.maximum(0., a+b-1.)
    hi = np.minimum(a,b)
    def table(t):
        return np.stack([1.-a-b+t, b-t, a-t, t], axis=1)
    for _ in range(70):
        mid = (lo+hi)/2.
        p = np.maximum(table(mid), 1e-300)
        lr = np.log(p[:,[0,3]]).sum(1)-np.log(p[:,[1,2]]).sum(1)
        lo = np.where(lr<target,mid,lo)
        hi = np.where(lr>=target,mid,hi)
    p = table((lo+hi)/2.)
    assert np.all(p>0) and np.allclose(p.sum(1),1,atol=1e-12)
    assert np.allclose(p[:,2:].sum(1),a,atol=1e-12)
    assert np.allclose(p[:,[1,3]].sum(1),b,atol=1e-12)
    lr = np.log(p[:,[0,3]]).sum(1)-np.log(p[:,[1,2]]).sum(1)
    assert np.allclose(lr,target,atol=1e-5,rtol=0), "common odds ratio solver"
    return p


def stratified_profile(c,genus,allowed,jp,count):
    # Mantel-Haenszel common association uses within-genus cross-products,
    # not between-genus covariation. Fixed 0.5 additive correction to each
    # summed cross-product; no target labels, tuning or donor selection.
    z=np.zeros((len(count),4))
    np.add.at(z,genus[allowed],c[allowed])
    assert np.array_equal(z.sum(1),count)
    n=np.maximum(count,1)
    num=float(np.sum(z[:,0]*z[:,3]/n))
    den=float(np.sum(z[:,1]*z[:,2]/n))
    lor=float(np.log(num+.5)-np.log(den+.5))
    # A symmetric table with the desired OR; only its odds ratio enters
    # the original fixed-marginal bisection solver.
    diag=1/(2*(1+np.exp(-lor/2)))
    prior=np.array([diag,.5-diag,.5-diag,diag])
    hp=common_or_profile(jp,prior)
    ip=independent(jp)
    # Hold unknown-genus predictions identical across all new comparisons.
    ip[count==0]=jp[count==0]
    hp[count==0]=jp[count==0]
    return ip,hp,{"log_odds_ratio":lor,"numerator":num,"denominator":den,
                  "informative_genera":int(np.sum((z[:,0]*z[:,3]+z[:,1]*z[:,2])>0)),
                  "known_genera":int(np.sum(count>0))}


def three_gain(loss):
    return np.column_stack([loss[:,0]-loss[:,1],loss[:,1]-loss[:,2],loss[:,0]-loss[:,2]])


def comparator(d, obs, pp, b, take, ix, c, genus):
    # model order: original independent, common OR, original genus joint
    sq = np.sum((pp-obs[:,None,:])**2,axis=2)
    ll = -np.sum(obs[:,None,:]*np.log(pp),axis=2)
    ae = (association(pp)-association(obs)[:,None])**2
    metrics = {}
    for k,v in zip(METRICS,(sq,ll,ae)):
        g = three_gain(v)
        assert np.allclose(g[:,0]+g[:,1],g[:,2],atol=1e-12)
        metrics[k] = gain_summary(g,b)
    acc = np.zeros((len(c),6))
    freq = np.zeros(len(c))
    for k,i in enumerate(take):
        ids = ix[i]
        pred_i = pp[k]
        losses = np.sum((pred_i[None,:,:]-c[ids,None,:])**2,axis=2)
        logloss = -c[ids]@np.log(pred_i).T
        acc[ids] += np.column_stack([three_gain(losses),three_gain(logloss)])
        freq[ids] += 1
    test = freq>0
    avg = acc[test]/freq[test,None]
    g = genus[test]
    genus_avg = np.stack([avg[g==v].mean(0) for v in np.unique(g)])
    sl = {}
    x = design(d)
    if x is not None and len(set(b))>x.shape[1]:
        for k,y in (("association",np.column_stack([association(obs),association(pp)])),
                    ("joint_positive",np.column_stack([obs[:,3],pp[:,:,3]]))):
            beta = np.linalg.lstsq(x,y,rcond=None)[0][1]
            error = np.abs(beta[1:]-beta[0])
            sl[k] = {"observed":float(beta[0]),"predicted":beta[1:].tolist(),
                     "absolute_error":error.tolist(),
                     "error_gain":three_gain(error[None,:])[0].tolist()}
    return {"metrics":metrics,
            "model_means":{k:v.mean(0).tolist() for k,v in zip(METRICS,(sq,ll,ae))},
            "species_equal_proper_score_gains":avg.mean(0).reshape(2,3).tolist(),
            "genus_equal_proper_score_gains":genus_avg.mean(0).reshape(2,3).tolist(),
            "slope_audit":sl}


def replay_equal(actual, expected, path="root"):
    if isinstance(expected,dict):
        if not isinstance(actual,dict):
            raise ValueError("replay type "+path)
        for k,v in expected.items():
            replay_equal(actual[k],v,path+"."+k)
    elif isinstance(expected,list):
        if not isinstance(actual,list) or len(actual)!=len(expected):
            raise ValueError("replay list "+path)
        for i,(a,b) in enumerate(zip(actual,expected)):
            replay_equal(a,b,path+"."+str(i))
    elif isinstance(expected,(int,float)) and not isinstance(expected,bool):
        if not np.isclose(actual,expected,atol=1e-10,rtol=0):
            raise ValueError("replay numeric "+path)
    elif actual!=expected:
        raise ValueError("replay value "+path)


def rosters(f, geo, pair_states):
    # Do not restrict the embargo to eligible islands or those with full climate
    # data. All accepted target-block pair carriers must be removed.
    index = pd.Series(np.arange(len(pair_states)), index=pair_states.index, name="si")
    g = geo[["island_id", BLOCK, REGION]].dropna()
    g = g.loc[g[REGION].isin(REGIONS) & g[BLOCK].astype(str).str.strip().ne("")]
    x = f.merge(index, left_on="accepted_species", right_index=True, validate="many_to_one")
    x = x.merge(g, on="island_id", validate="many_to_one")
    return {str(k): np.unique(v.si.to_numpy(int)) for k,v in x.groupby(BLOCK)}


def gain_summary(gain, blocks):
    b = np.stack([gain[blocks==k].mean(0) for k in np.unique(blocks)])
    rng = np.random.default_rng(SEED)
    boot = b[rng.integers(len(b),size=(DRAWS,len(b)))].mean(1)
    return {"block_equal_mean": b.mean(0).tolist(),
            "island_equal_mean": gain.mean(0).tolist(),
            "block_positive_fraction": (b>0).mean(0).tolist(),
            "fixed_fold_range_025_975": np.quantile(boot,[.025,.975],axis=0).T.tolist(),
            "not_calibrated_ci": True}


def slopes(d, q, pred, blocks):
    x = design(d)
    if x is None or len(set(blocks)) <= x.shape[1]:
        return None
    assoc = np.column_stack([association(q), association(pred[:,0]), association(pred[:,1])])
    cell = np.column_stack([q[:,3], pred[:,0,3], pred[:,1,3]])
    result = {}
    for name,y in (("association",assoc),("joint_positive",cell)):
        b = np.linalg.lstsq(x,y,rcond=None)[0][1]
        error = np.abs(b[1:]-b[0])
        result[name] = {"observed": float(b[0]), "independent": float(b[1]),
                        "joint": float(b[2]), "absolute_slope_error": error.tolist(),
                        "absolute_slope_error_gain": float(error[0]-error[1])}
    return result


def pair_panel(f_all, f, geo, o, pair, scope):
    s = o[list(pair)].dropna()
    base = {"scope": scope, "pair": list(pair), "pair_species": len(s)}
    if s.empty:
        return [base|{"region":r,"status":"no_pair_carriers"} for r in REGIONS]
    d,m,st,genus = make_pair(f,geo,pair,o)
    assert np.array_equal(st,s.to_numpy(float))
    c = cells(st)
    nmin = 30 if scope=="strict_n30" else 10
    d = d.loc[d.n.ge(nmin)].sort_values("idx").reset_index(drop=True)
    mm = m[d.idx.to_numpy(int)].tocsr()
    q = np.asarray(mm@c)/d.n.to_numpy()[:,None]
    blocks = d[BLOCK].to_numpy(str)
    ix = [mm.indices[mm.indptr[i]:mm.indptr[i+1]] for i in range(len(d))]
    embargo = rosters(f_all,geo,s)
    donors = rosters(f,geo,s)
    pred = np.full((len(d),2,4),np.nan)
    common = np.full((len(d),4),np.nan)
    matched_ind = np.full((len(d),4),np.nan)
    strat = np.full((len(d),4),np.nan)
    fold_info={}
    unknown = np.full(len(d),np.nan)
    ndonor = np.full(len(d),np.nan)
    nblocks = np.full(len(d),np.nan)
    for b in np.unique(blocks):
        test = np.flatnonzero(blocks==b)
        ban = embargo[b]
        target = np.unique(np.concatenate([ix[i] for i in test]))
        assert np.all(np.isin(target,ban))
        groups = [np.setdiff1d(v,ban) for k,v in donors.items() if k!=b]
        groups = [v for v in groups if len(v)]
        if len(groups)<10:
            continue
        allowed = np.unique(np.concatenate(groups))
        if len(allowed)<100:
            continue
        assert not np.intersect1d(allowed,ban).size
        ip,jp,count = profiles(c,genus,allowed)
        prior = (c[allowed].sum(0)+.5)/(len(allowed)+2.)
        cp = common_or_profile(jp,prior)
        assert np.allclose(cp[count==0],jp[count==0],atol=1e-10,rtol=0)
        cp[count==0] = jp[count==0]
        mi,hp,info=stratified_profile(c,genus,allowed,jp,count)
        fold_info[b]=info
        for i in test:
            g = genus[ix[i]]
            pred[i] = np.stack([ip[g].mean(0),jp[g].mean(0)])
            common[i] = cp[g].mean(0)
            matched_ind[i] = mi[g].mean(0)
            strat[i] = hp[g].mean(0)
            unknown[i] = (count[g]==0).mean()
            ndonor[i] = len(allowed)
            nblocks[i] = len(groups)
    valid = np.isfinite(pred).all(axis=(1,2))
    assert np.array_equal(valid,np.isfinite(common).all(1))
    assert np.array_equal(valid,np.isfinite(strat).all(1))
    assert np.array_equal(valid,np.isfinite(matched_ind).all(1))
    if valid.any():
        pp = pred[valid]
        assert np.allclose(pp.sum(2),1)
        assert np.allclose(pp[:,0,2:].sum(1),pp[:,1,2:].sum(1))
        assert np.allclose(pp[:,0,[1,3]].sum(1),pp[:,1,[1,3]].sum(1))
    panels = []
    for region in REGIONS:
        take = np.flatnonzero(d[REGION].eq(region))
        b = blocks[take]
        n = len(take)
        row = base|{"region":region,"islands":n,"blocks":len(set(b)),
                    "scored_islands":int(valid[take].sum()),
                    "status":"insufficient_target_support"}
        if n<50 or len(set(b))<10:
            panels.append(row);continue
        if not valid[take].all():
            row["status"]="incomplete_fold_support"
            panels.append(row);continue
        obs = q[take]
        ps = pred[take]
        sq = np.sum((ps-obs[:,None,:])**2,axis=2)
        log = -np.sum(obs[:,None,:]*np.log(ps),axis=2)
        ae = (association(ps)-association(obs)[:,None])**2
        gain = np.column_stack([a[:,0]-a[:,1] for a in (sq,log,ae)])
        assert np.allclose(gain[:,0],
                           (np.sum(ps[:,0]**2,axis=1)-2*np.sum(ps[:,0]*obs,axis=1))-
                           (np.sum(ps[:,1]**2,axis=1)-2*np.sum(ps[:,1]*obs,axis=1)))
        # Occurrence repeated species sensitivity; average per species, then genus.
        acc = np.zeros((len(c),2))
        freq = np.zeros(len(c))
        for i in take:
            ids = ix[i]
            pred_i = pred[i]
            losses = np.sum((pred_i[None,:,:]-c[ids,None,:])**2,axis=2)
            logloss = -c[ids]@np.log(pred_i).T
            acc[ids] += np.column_stack([losses[:,0]-losses[:,1],logloss[:,0]-logloss[:,1]])
            freq[ids] += 1
        t = freq>0
        avg = acc[t]/freq[t,None]
        g = genus[t]
        genus_avg = np.stack([avg[g==v].mean(0) for v in np.unique(g)])
        row.update({"status":"fit", "gains":gain_summary(gain,b),
                    "model_means":{k:a.mean(0).tolist() for k,a in zip(METRICS,(sq,log,ae))},
                    "taxon_equal_gain":{"species":int(t.sum()),"genera":len(genus_avg),
                                         "species_equal":avg.mean(0).tolist(),
                                         "genus_equal":genus_avg.mean(0).tolist()},
                    "unknown_genus_mass_mean":float(unknown[take].mean()),
                    "donor_species_min_median_max":np.quantile(ndonor[take],[0,.5,1]).tolist(),
                    "donor_blocks_min":int(nblocks[take].min()),
                    "slope_audit":slopes(d.iloc[take],obs,ps,b)})
        pp = np.stack([ps[:,0],common[take],ps[:,1]],axis=1)
        assert np.allclose(pp[:,0,2:].sum(1),pp[:,1,2:].sum(1))
        assert np.allclose(pp[:,0,[1,3]].sum(1),pp[:,1,[1,3]].sum(1))
        row["common_or_comparison"] = comparator(d.iloc[take],obs,pp,b,take,ix,c,genus)
        for k in METRICS:
            assert np.isclose(row["common_or_comparison"]["metrics"][k]["block_equal_mean"][2],row["gains"]["block_equal_mean"][METRICS.index(k)],atol=1e-12)
        for label,first in (("matched_independence",matched_ind),("pooled_OR",common)):
            qq=np.stack([first[take],strat[take],ps[:,1]],axis=1)
            assert np.all(qq>0) and np.allclose(qq.sum(2),1)
            assert np.allclose(qq[:,0,2:].sum(1),qq[:,1,2:].sum(1))
            assert np.allclose(qq[:,1,2:].sum(1),qq[:,2,2:].sum(1))
            assert np.allclose(qq[:,0,[1,3]].sum(1),qq[:,1,[1,3]].sum(1))
            assert np.allclose(qq[:,1,[1,3]].sum(1),qq[:,2,[1,3]].sum(1))
            row.setdefault("stratified_or",{})[label]=comparator(d.iloc[take],obs,qq,b,take,ix,c,genus)
        vals=[fold_info[k] for k in np.unique(b)]
        row["stratified_or"]["fold_support"]={k:np.quantile([v[k] for v in vals],[0,.5,1]).tolist()
                                              for k in vals[0]}
        panels.append(row)
    return panels


def self_test():
    c = cells(np.array([[0,0],[0,1],[1,0],[1,1]]))
    assert np.array_equal(c,np.eye(4))
    p = np.array([.45,.05,.05,.45])
    assert np.allclose(independent(p),.25)
    assert np.isclose(association(p),.2)
    # Independent within genus does not mean independent for a mixture of genera.
    r = np.array([[.81,.09,.09,.01],[.01,.09,.09,.81]])
    assert np.allclose(independent(r),r)
    assert association(r.mean(0))>.1
    g = np.repeat([0,1,2],50)
    st = np.eye(4)[np.tile([0,0,3,3,1],30)]
    ip,jp,count = profiles(st,g,np.arange(100))
    assert count[2]==0 and np.isclose(association(ip[2]),0)
    assert np.allclose(ip.sum(1),1) and np.allclose(jp.sum(1),1)
    z = gain_summary(np.ones((5,3)),np.array(["a","a","a","b","b"]))
    assert np.allclose(z["block_equal_mean"],1)
    prior=np.array([.4,.1,.1,.4])
    cp=common_or_profile(np.array([prior,[.1,.2,.3,.4]]),prior)
    assert np.allclose(cp[0],prior)
    assert np.allclose(common_or_profile(np.array([prior,[.1,.2,.3,.4]]),np.full(4,.25)),independent(np.array([prior,[.1,.2,.3,.4]])))
    assert np.allclose(three_gain(np.array([[3.,2.,1.]])),[[1.,1.,2.]])
    # Opposite across-genus marginal shifts generate pooled coupling even
    # when the within-genus MH association is exactly one.
    z=np.array([[81,9,9,1],[1,9,9,81]])
    cc=np.concatenate([np.repeat(np.eye(4),v,axis=0) for v in z])
    gg=np.repeat([0,1],100)
    gg=np.r_[gg,2]
    cc=np.vstack([cc,np.eye(4)[0]])
    allowed=np.arange(200)
    _,jj,nn=profiles(cc,gg,allowed)
    a,h,info=stratified_profile(cc,gg,allowed,jj,nn)
    assert abs(info["log_odds_ratio"])<1e-12
    assert np.allclose(a,h) and np.array_equal(h[nn==0],jj[nn==0])
    print("STRATIFIED_OR_SELF_TEST_PASS",flush=True)


def run(a):
    for p,k in [(a.analysis,"analysis"),(a.ledger,"ledger")]:
        assert_hash(p.read_bytes(),k)
    with zipfile.ZipFile(a.analysis) as z, zipfile.ZipFile(a.ledger) as l:
        f = read_zip(z,"fixed/canonical/input/chapter1_status_flora.csv.gz","flora",
                     dtype=str,usecols=["island_id","accepted_species","origin_status"])
        audit = read_zip(z,"snapshot/chapter1_trait_state_audit_direct.csv.gz","audit",
                         dtype=str,keep_default_na=False)
        atomic = read_zip(l,"direct_species_trait_ledger.csv.gz","atomic",
                          dtype=str,keep_default_na=False)
    strict,_ = strict_mask(audit,atomic)
    high,_ = strict_mask(audit,atomic.loc[atomic.quality.eq("high")])
    assert len(audit)==133421 and len(strict)==130546
    assert len(f)==1039757 and f.island_id.nunique()==4505
    assert not f.duplicated(["island_id","accepted_species"]).any()
    p=ROOT/"results/geography_20260924/corrected_geography_covariates.csv"
    assert_hash(p.read_bytes(),"geography")
    geo=pd.read_csv(p,dtype={"island_id":str,BLOCK:str})
    assert len(geo)==8264 and geo.island_id.is_unique
    for k in (DIST,*COV):
        geo[k]=pd.to_numeric(geo[k],errors="coerce")
    p=ROOT/"config/chapter1_h1_final_traitwise_t_20261004.yml"
    raw=p.read_bytes().replace(b"\r\n",b"\n")
    assert_hash(raw.replace(b"\n",b"\r\n"),"h1_config_historical_crlf")
    cfg=yaml.safe_load(raw)
    scopes={"strict":(f,strict),"axis":(f,audit),"high":(f,high),
            "native":(f.loc[f.origin_status.eq("native")],strict),"strict_n30":(f,strict)}
    old=json.loads((ROOT/"research/chapter1_el_20261129/GATE2_RESULT_20261129.json").read_text())
    assert old["run"]==46243242861 and len(old["panels"])==120
    keyed={(v["scope"],tuple(v["pair"]),v["region"]):v for v in old["panels"]}
    assert len(keyed)==120
    previous=json.loads((ROOT/"research/chapter1_el_20261129/COMMON_OR_RESULT_20261129.json").read_text())
    assert previous["run"]==46260667939 and len(previous["panels"])==120
    pkey={(v["scope"],tuple(v["pair"]),v["region"]):v for v in previous["panels"]}
    assert len(pkey)==120
    rows=[]
    for scope in SCOPES:
        flora,evidence=scopes[scope]
        o=states(evidence,cfg)
        for pair in PAIRS:
            r=pair_panel(f,flora,geo,o,pair,scope)
            rows.extend(r)
            for v in r:
                replay_equal(v,keyed[(v["scope"],tuple(v["pair"]),v["region"])])
                replay_equal(v,pkey[(v["scope"],tuple(v["pair"]),v["region"])])
                print("STRATIFIED_OR_PANEL "+json.dumps(v,allow_nan=False),flush=True)
    assert len(rows)==120
    summary={}
    for scope in SCOPES:
        v=[r for r in rows if r["scope"]==scope and r["status"]=="fit"]
        summary[scope]={"fit":len(v),"planned":24,
            "positive_both_proper_score_gains":sum(all(x>0 for x in r["gains"]["block_equal_mean"][:2]) for r in v),
            "positive_both_fixed_fold_lower_ranges":sum(all(x[0]>0 for x in r["gains"]["fixed_fold_range_025_975"][:2]) for r in v),
            "positive_association_slope_gain":sum(r["slope_audit"] is not None and r["slope_audit"]["association"]["absolute_slope_error_gain"]>0 for r in v)}
    replay_equal(summary,old["summary"])
    comparisons={}
    for scope in SCOPES:
        v=[r["common_or_comparison"]["metrics"] for r in rows if r["scope"]==scope and r["status"]=="fit"]
        comparisons[scope]={"fit":len(v)}
        for i,name in enumerate(("common_vs_independent","joint_vs_common","joint_vs_independent")):
            comparisons[scope][name]={"both_positive":sum(all(x[k]["block_equal_mean"][i]>0 for k in METRICS[:2]) for x in v),"both_lower_ranges_positive":sum(all(x[k]["fixed_fold_range_025_975"][i][0]>0 for k in METRICS[:2]) for x in v)}
    replay_equal(comparisons,previous["summary"])
    strat_summary={}
    for scope in SCOPES:
        v=[r["stratified_or"] for r in rows if r["scope"]==scope and r["status"]=="fit"]
        strat_summary[scope]={"fit":len(v)}
        for label in ("matched_independence","pooled_OR"):
            strat_summary[scope][label]={}
            for i,name in enumerate(("stratified_vs_baseline","joint_vs_stratified","joint_vs_baseline")):
                z=[x[label] for x in v]
                strat_summary[scope][label][name]={
                    "both_positive":sum(all(x["metrics"][k]["block_equal_mean"][i]>0 for k in METRICS[:2]) for x in z),
                    "both_lower_ranges_positive":sum(all(x["metrics"][k]["fixed_fold_range_025_975"][i][0]>0 for k in METRICS[:2]) for x in z),
                    "genus_equal_both_positive":sum(all(y[i]>0 for y in x["genus_equal_proper_score_gains"]) for x in z),
                    "association_slope_improved":sum(x["slope_audit"].get("association",{}).get("error_gain",[0]*3)[i]>0 for x in z)}
    obj={"owner":"island","source_pins":PINS,"panels":rows,"summary":summary,
         "stratified_or_summary":strat_summary,
         "stratified_parent_run":46260667939,
         "matched_unknown_genus_fallback":True,
         "parent_run":46243242861,"original_fields_replayed":True,
         "common_or_summary":comparisons,
         "comparator_models":["independent","common_pooled_donor_OR","genus_joint"],
         "gain_order":["common_vs_independent","joint_vs_common","joint_vs_independent"],
         "metrics":METRICS,"models":MODELS,"frozen_selector_changed":False,
         "warning":"Post-outcome matched within-genus independent-vs-joint comparison on shared donors, known target genus roster and trait-pair availability. Spatial-block holdouts, not verified archipelagos or new biological datasets. Full target-block species embargo. Fixed-fold ranges descriptive, not calibrated tests; four fixed regions. No causal or prospective assembly claim."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    print("STRATIFIED_OR_COMPLETE "+json.dumps(strat_summary),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    from pathlib import Path
    for name in ("analysis","ledger","out"):
        p.add_argument("--"+name,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:
        self_test()
    else:
        run(a)
