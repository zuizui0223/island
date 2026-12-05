"""Exact opportunity-matched documented native genus sampling; aggregate only."""
from __future__ import annotations
import argparse, hashlib, itertools, json, math
from pathlib import Path
import numpy as np
import pandas as pd
import island_b_opportunity_core as oc
import island_b_status_frame_core as old_core
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import AxisGeometry, allocate, AXES, _complete_direct, _by_genus, strict_direct_928_flora, test as axis_test
PRIOR_SHA="7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90"
TERMS=oc.TERMS

def elementary(q,n):
    dp=np.zeros((n+1,q.shape[1]));dp[0]=1.
    for m,r in enumerate(q,1):
        for k in range(min(m,n),0,-1):
            dp[k]=(1-k/m)*dp[k]+k/m*r*dp[k-1]
    return dp

def balanced(q,counts,m,n):
    poly=np.zeros((n+1,q.shape[1]));poly[0]=1.;total=0
    for j in range(4):
        a=q[counts==j];u=int(m[j]);assert u<=len(a)
        if not u:continue
        kmax=min(n,u)
        w=elementary(a,kmax)*np.array([math.comb(u,k) for k in range(kmax+1)])[:,None]
        nxt=np.zeros_like(poly)
        for k in range(kmax+1):nxt[k:]+=poly[:n+1-k]*w[k]
        poly=nxt;total+=u
    assert total>=n
    return np.clip(1-poly[n]/math.comb(total,n),0,1)

def test():
    axis_test()
    q=np.array([[.2,.4],[.4,.1],[.8,.3],[.7,.9],[.5,.2]])
    vals=[]
    for a in itertools.combinations(range(3),2):
        for b in (3,4):
            for x in itertools.combinations((*a,b),2):
                vals.append(q[list(x)].prod(axis=0))
    np.testing.assert_allclose(balanced(q,np.array([0,0,0,1,1]),[2,1,0,0],2),1-np.mean(vals,axis=0),atol=1e-14)
    np.testing.assert_allclose(balanced(q,np.zeros(5,int),[3,0,0,0],2),1-elementary(q,2)[2],atol=1e-14)
    print("Exact opportunity expectation matches exhaustive enumeration")

def run(root,prior_path,output):
    for p,h in INPUTS.items():
        if hashlib.sha256((root/p).read_bytes()).hexdigest()!=h:
            raise ValueError("protected input digest drift")
    raw=prior_path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PRIOR_SHA:raise ValueError("status frame aggregate digest drift")
    prior=json.loads(raw)
    ledger=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                       usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
                      usecols=["island_id","accepted_species","origin_status"])
    original,gate=strict_direct_928_flora(ledger,flora)
    triple=_complete_direct(ledger)
    original=original.loc[original.accepted_species.isin(triple.index)]
    elig=original.groupby("island_id").accepted_species.nunique()
    if gate["n_original_eligible_islands"]!=928 or int((elig>=30).sum())!=928 or len(elig)!=928:
        raise ValueError("historical island gate drift")
    geo=pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
                    usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates()
    if geo.island_id.duplicated().any() or not set(elig.index).issubset(set(geo.island_id)):
        raise ValueError("geography drift")
    loc=geo.set_index("island_id")
    src=pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
                    usecols=["island_id","source_mode","source_rank","entity_ID"])
    src=src.loc[src.island_id.isin(elig.index)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    if src.duplicated(["island_id","source_rank"]).any():raise ValueError("duplicate donor rank")
    donors=src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    if any(len(donors.get(i,()))!=5 or len(set(donors[i]))!=5 for i in elig.index):
        raise ValueError("donor assignment drift")
    mainland=pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",
                         usecols=["entity_ID","work_species"])
    gift=mainland.loc[mainland.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    ref=AxisGeometry(triple)
    if original.origin_status.value_counts().to_dict()!={"unresolved":71745,"native":7536,"introduced":2354}:
        raise ValueError("original status scope drift")
    rows=[]
    for i,x in original.groupby("island_id",sort=True):
        all_names=set(x.accepted_species)
        ng=_by_genus(set(x.loc[x.origin_status.eq("native"),"accepted_species"]))
        if len(ng)<10:continue
        donor=set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        dg=_by_genus(donor)
        if len(dg)<10:continue
        bg=_by_genus(all_names)
        eg=_by_genus(set(x.loc[~x.origin_status.eq("introduced"),"accepted_species"]))
        gg={g:eg[g] for g in ng}
        ekeys=sorted(eg)
        cl=np.array([0 if len(eg[g])==1 else 1 if len(eg[g])==2 else 2 if len(eg[g])<=5 else 3 for g in ekeys])
        m=[sum(g in gg for g,c in zip(ekeys,cl) if c==j) for j in range(4)]
        qs={fr:ref.roster(z) for fr,z in (("B",bg),("E",eg),("G",gg),("N",ng),("D",dg))}
        for n in (10,15):
            if min(len(ng),len(dg))<n:continue
            sc={fr:ref.score(q,n) for fr,q in qs.items()}
            cov=balanced(qs["E"],cl,m,n).reshape(8,100)
            a=allocate(cov)
            sc["O"]={(b,k):{t:float(v[mask].mean()) for t,v in a.items()}
                    for b,ms in ref.bins.items() for k,mask in zip(("rare","common"),ms)}
            meta=dict(key=i,n=n,region=str(loc.at[i,"analysis_regime"]),block=str(loc.at[i,"spatial_block"]),
                      source=int(donors[i][0]),n_carriers=sum(map(len,ng.values())),resolved_fraction=float(x.origin_status.isin(("native","introduced")).mean()))
            row=old_core.make_row(meta,sc,sc["D"])
            for b in oc.BINS:
                for k in ("rare","common"):
                    for t in TERMS:
                        pre=f"{b}_{k}_";o=sc["O"][(b,k)][t]-sc["D"][(b,k)][t]
                        row[pre+"O_"+t]=o
                        row[pre+"O_minus_E_"+t]=o-row[pre+"E_"+t]
                        row[pre+"G_minus_O_"+t]=row[pre+"G_"+t]-o
                        assert abs(row[pre+"G_minus_E_"+t]-row[pre+"O_minus_E_"+t]-row[pre+"G_minus_O_"+t])<1e-12
                for fr in ("O","O_minus_E","G_minus_O"):
                    for t in TERMS:
                        row[f"{b}_rare_minus_common_{fr}_{t}"]=row[f"{b}_rare_{fr}_{t}"]-row[f"{b}_common_{fr}_{t}"]
            rows.append(row)
    assert len(rows)==258
    data=pd.DataFrame(rows);checked=0
    for p in prior["panels"]:
        q=old_core.select(data[(data.n==p["n"])&(data.region==p["region"])],p["stratum"])
        assert old_core.support(q)==p["support"] and old_core.enough(q)==p["estimable"]
        if p["estimable"]:
            for g in ("block","source"):
                z=q.groupby(g)[list(p["estimates"][g])].mean().mean()
                for c,e in p["estimates"][g].items():
                    assert abs(z[c]-e["estimate"])<1e-10
                    checked+=1
    assert checked==4608
    print("4608 prior status-frame point estimates replayed")
    result=oc.summarize(rows,checked)
    result.update(source_archive_sha256="b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999",prior_sha256=PRIOR_SHA,
                  baseline_point_estimates_checked=checked,exact_opportunity_expectation=True,draws=1999)
    for k in ("baseline_checks","bootstrap_draws","unknown_not_assumed_native","ordered_frame_not_causal"):result.pop(k,None)
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","genus","family","longitude","latitude","spatial_block","source_signature")):
        raise ValueError("protected identity export")
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(txt+"\n")
    print("Anonymous exact opportunity diagnostics completed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path);p.add_argument("--prior",type=Path);p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        test()
        if not a.self_test:run(a.root,a.prior,a.output)
    except Exception as e:
        raise SystemExit("Protected opportunity diagnostic stopped: "+type(e).__name__) from None
