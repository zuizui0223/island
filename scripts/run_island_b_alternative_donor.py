"""Post-result alternative source-pool robustness; protected aggregate output."""
from __future__ import annotations
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_rare_common_diagnostic import Reference, METRICS, summarize, test as coverage_test
from run_island_b_same_k_identity import (
    _by_genus,_seedstr,_complete_direct,strict_direct_928_flora,counts,sufficient,REGIONS
)
SCOPES=("all_recorded","source_native")
RANKS={"pool5":slice(0,5),"nearest":slice(0,1),"omit_nearest":slice(1,5)}
COLS=[a+"_"+m for a in ("U","M","island_shift","donor_shift","paired_change") for m in METRICS]
PRIOR_SHA="03161ae72e90fc0ba5240695e0265d79f39165152835002c180e9a57c5e649b8"


def regional_difference(q,metric,group,label):
    regions=list(REGIONS)
    if set(regions)!={"tropical","northern_midlatitude"}:
        raise ValueError("unexpected regions")
    a=q.loc[q.region=="tropical"]
    b=q.loc[q.region=="northern_midlatitude"]
    out={"tropical_support":counts(a),"north_support":counts(b)}
    if not (sufficient(counts(a)) and sufficient(counts(b))):
        return dict(out,estimable=False)
    ga=a.groupby(group)[metric].mean()
    gb=b.groupby(group)[metric].mean()
    ids=ga.index.union(gb.index)
    x=ga.reindex(ids).to_numpy(float)
    y=gb.reindex(ids).to_numpy(float)
    xa=np.isfinite(x); ya=np.isfinite(y)
    rng=np.random.default_rng(_seedstr(20261205,*label,metric,group))
    w=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=1999)
    na=w@xa.astype(float);nb=w@ya.astype(float)
    ok=(na>0)&(nb>0)
    if ok.sum()<1980:
        raise ValueError("unstable regional joint bootstrap")
    boot=(w[ok]@np.nan_to_num(x))/na[ok]-(w[ok]@np.nan_to_num(y))/nb[ok]
    return dict(out,estimable=True,overlap_clusters=int((xa&ya).sum()),
                estimate=float(ga.mean()-gb.mean()),interval=np.quantile(boot,[.025,.975]).tolist(),
                valid_draws=int(ok.sum()))


def test():
    coverage_test()
    # shared cluster offsets cancel exactly with equal paired group structures
    rows=[]
    for region,shift in (("tropical",.25),("northern_midlatitude",0.)):
        for i in range(12):
            for j in range(3):
                rows.append(dict(region=region,block=str(i),source=str(i),v=i/100+shift))
    r=regional_difference(pd.DataFrame(rows),"v","block",("toy",))
    np.testing.assert_allclose([r["estimate"],*r["interval"]],.25,atol=1e-12)
    print("Joint-cluster contrast and exact coverage tests passed")


def run(root, prior_path, output):
    b=prior_path.read_bytes()
    if hashlib.sha256(b).hexdigest()!=PRIOR_SHA:
        raise ValueError("prior anonymous aggregate digest drift")
    prior=json.loads(b)
    if not prior["raw_expected_coverage_exact"] or prior["wcvp_snapshot_available"]:
        raise ValueError("wrong prior diagnostic")
    ledger=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                       dtype=str,usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
                      dtype=str,usecols=["island_id","accepted_species","origin_status"])
    original,gate=strict_direct_928_flora(ledger,flora)
    triple=_complete_direct(ledger)
    original=original.loc[original.accepted_species.isin(triple.index)]
    support=original.assign(native=original.origin_status.eq("native")).groupby("island_id").native.sum()
    if gate["n_original_eligible_islands"]!=928 or len(support)!=928 or int((support>=30).sum())!=87:
        raise ValueError("original eligibility drift")
    geo=pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
                    usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates()
    if geo.island_id.duplicated().any() or not set(support.index).issubset(set(geo.island_id)):
        raise ValueError("geographic drift")
    loc=geo.set_index("island_id")
    src=pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
                    usecols=["island_id","source_mode","source_rank","entity_ID"])
    src=src.loc[src.island_id.isin(support.index)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    if src.duplicated(["island_id","source_rank"]).any():
        raise ValueError("source rank drift")
    donors=src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    if any(len(donors.get(i,()))!=5 or len(set(donors[i]))!=5 for i in support.index):
        raise ValueError("candidate donor drift")
    mainland=pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",
                         usecols=["entity_ID","work_species"])
    gift=mainland.loc[mainland.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    ref=Reference(triple)

    # Determine all candidate eligibility before fitting, with no outcome selection.
    frames=[]
    for i,g in original.groupby("island_id"):
        region=str(loc.at[i,"analysis_regime"])
        if region not in REGIONS:
            continue
        all_names=set(g.accepted_species)
        for scope,names in (("all_recorded",all_names),("source_native",set(g.loc[g.origin_status.eq("native"),"accepted_species"]))):
            if len(names)<30:
                continue
            left=_by_genus(names)
            for mode,subset in RANKS.items():
                donor=set().union(*(gift.get(j,set()) for j in donors[i][subset]))-all_names
                if len(donor)<30:
                    continue
                right=_by_genus(donor)
                shared=sorted(set(left)&set(right))
                frames.append(dict(key=i,region=region,scope=scope,mode=mode,block=str(loc.at[i,"spatial_block"]),
                                   source=donors[i][0],left=left,right=right,shared=shared))

    def score(f):
        left,right,shared=f["left"],f["right"],f["shared"]
        if len(shared)<5:
            return []
        rosters=[ref.roster(g) for g in (left,right,{g:left[g] for g in shared},{g:right[g] for g in shared})]
        rows=[]
        for n in (5,8):
            if len(shared)<n:continue
            # Baseline labels unchanged from exact run. Other frames also use
            # identical seed labels, so identical rosters give identical draws.
            ui,us,mi,ms=[ref.score(x,n,(f["key"],f["scope"],j)) for j,x in enumerate(rosters)]
            row={k:f[k] for k in ("key","region","scope","mode","block","source")}
            row["n"]=n
            for m in METRICS:
                u=ui[m]-us[m];v=mi[m]-ms[m];di=mi[m]-ui[m];ds=ms[m]-us[m]
                if abs((v-u)-(di-ds))>1e-12:raise AssertionError("side algebra")
                for l,val in (("U",u),("M",v),("island_shift",di),("donor_shift",ds),("paired_change",v-u)):
                    row[l+"_"+m]=val
            if abs(row["paired_change_raw_gap"]-row["paired_change_rare"]+row["paired_change_common"])>1e-12:
                raise AssertionError("component algebra")
            rows.append(row)
        return rows

    base=pd.DataFrame([r for f in frames if f["mode"]=="pool5" for r in score(f)])
    checked=0
    for p in prior["panels"]:
        if p["scope"] not in SCOPES:continue
        for n,label in ((5,"n5_full"),(8,"n8")):
            q=base.loc[(base.region==p["region"])&(base.scope==p["scope"])&(base.n==n)]
            old=p[label]
            if counts(q)!=old["support"] or sufficient(counts(q))!=old["estimable"]:
                raise ValueError("baseline support replay failed")
            if not old["estimable"]:continue
            for c in COLS:
                for grp in ("block","source"):
                    if not np.isclose(q.groupby(grp)[c].mean().mean(),old["estimates"][c][grp]["estimate"],atol=1e-10,rtol=0):
                        raise ValueError("baseline point estimate replay failed")
                    checked+=1
    if checked==0:raise ValueError("empty replay")
    print("Baseline point estimates and support replayed exactly")
    others=[r for f in frames if f["mode"]!="pool5" for r in score(f)]
    data=pd.concat([base,pd.DataFrame(others,columns=base.columns)],ignore_index=True)
    panels=[];region_pairs=[]
    for scope in SCOPES:
        for n in (5,8):
            t=data.loc[(data.scope==scope)&(data.n==n)]
            u=t.loc[t["mode"]=="pool5"]
            if scope=="all_recorded":
                region_pairs.append(dict(scope=scope,n=n,mode="pool5",cohort="full",
                    contrasts={g:regional_difference(u,"paired_change_adjusted_gap",g,(scope,n,"pool5","full")) for g in ("block","source")}))
            for mode in ("nearest","omit_nearest"):
                v=t.loc[t["mode"]==mode]
                a=u.loc[u.key.isin(v.key)].copy()
                b=v.loc[v.key.isin(u.key)].copy()
                if a.key.duplicated().any() or b.key.duplicated().any() or set(a.key)!=set(b.key):
                    raise ValueError("common donor cohort mismatch")
                d=b.set_index("key").copy()
                for c in COLS:
                    d[c]=d[c]-a.set_index("key")[c]
                d=d.reset_index()
                for region in REGIONS:
                    out=dict(region=region,scope=scope,n=n,alternative=mode)
                    for lab,tab in (("pooled_full",u),("alternative_full",v),("pooled_common",a),("alternative_common",b),("alternative_minus_pooled",d)):
                        q=tab.loc[tab.region==region]
                        out[lab]=summarize(q,COLS,(scope,n,mode,region,lab))
                    panels.append(out)
                if scope=="all_recorded":
                    for lab,tab in (("pooled_common",a),("alternative_common",b),("alternative_minus_pooled",d)):
                        region_pairs.append(dict(scope=scope,n=n,mode=mode,cohort=lab,
                            contrasts={g:regional_difference(tab,"paired_change_adjusted_gap",g,(scope,n,mode,lab)) for g in ("block","source")}))
    result=dict(status="post_result_donor_robustness_not_primary",baseline_replayed=True,
                baseline_point_estimates_checked=checked,baseline_sha256=PRIOR_SHA,
                source_artifact_id=10058653212,baseline_aggregate_id=15570854660,
                original_eligible=928,reference_species=2234,original_literal_native_eligible=87,
                wcvp_snapshot_available=False,primary_gate_unchanged=True,
                raw_expected_coverage_exact=True,panels=panels,regional_diagnostics=region_pairs)
    s=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in s for k in ("key","island_id","accepted_species","work_species","entity_ID","genus","family","source_signature","spatial_block","longitude","latitude")):
        raise ValueError("protected identity in aggregate")
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(s+"\n")
    print("Alternative donor comparisons and joint-cluster diagnostics completed")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path)
    p.add_argument("--prior",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        if a.self_test:test()
        else:run(a.root,a.prior,a.output)
    except Exception as exc:
        raise SystemExit("Protected donor diagnostic stopped: "+type(exc).__name__) from None
