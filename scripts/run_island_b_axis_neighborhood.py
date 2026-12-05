"""Post-result exact axis allocation of categorical neighbor coverage.
Only anonymous source aggregate output. No historical filtering inference."""
from __future__ import annotations
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_rarity_geometry import (
    Geometry, expected_coverage, test as geometry_test, support, enough, stats,
    _complete_direct, _by_genus, strict_direct_928_flora, TRAITS,
)
PRIOR_SHA="9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e"
AXES=("colour","form","symmetry")
MASKS=tuple(range(8))


def neighborhood_matrices(profiles):
    a=np.asarray(profiles)
    mismatch=(a[:,None,:]!=a[None,:,:])
    d=mismatch.sum(axis=2)
    exact=d==0
    axis=[(d==1)&mismatch[:,:,i] for i in range(3)]
    mats=[]
    for mask in MASKS:
        adj=exact.copy()
        for i,x in enumerate(axis):
            if mask&(1<<i):adj|=x
        mats.append(adj.astype(float))
    return np.stack(mats)


def allocate(c):
    if c.shape[0]!=8:raise ValueError("subset count")
    inc=c[7]-c[0]
    out={"exact":c[0],"radius1":c[7],"neighbor_increment":inc}
    phi=[]
    for i,name in enumerate(AXES):
        bit=1<<i
        x=np.zeros(c.shape[1],float)
        for mask in MASKS:
            if mask&bit:continue
            k=mask.bit_count()
            weight=math.factorial(k)*math.factorial(2-k)/6
            diff=c[mask|bit]-c[mask]
            if np.min(diff)<-1e-12:raise AssertionError("coverage monotonicity")
            x+=weight*diff
        phi.append(x)
        out["shapley_"+name]=x
        out["axis_only_"+name]=c[bit]-c[0]
        out["leave_out_"+name]=c[7]-c[7^bit]
    np.testing.assert_allclose(np.sum(phi,axis=0),inc,atol=1e-12,rtol=0)
    return out


class AxisGeometry(Geometry):
    def __init__(self,triple):
        super().__init__(triple)
        self.mats=neighborhood_matrices(list(self.ref.volume.profiles))
        np.testing.assert_array_equal(self.mats[0],self.adj[0])
        np.testing.assert_array_equal(self.mats[7],self.adj[1])
        if {b:(int(x.sum()),int(y.sum())) for b,(x,y) in self.bins.items()}!={"species":(29,25),"genera":(37,11)}:
            raise ValueError("rarity bins drift")

    def roster(self,groups):
        ids=[np.array([self.ids[s] for s in groups[g]],int) for g in sorted(groups)]
        freq=np.stack([np.bincount(x,minlength=100)/len(x) for x in ids])
        # Concatenate coverage targets so one vectorized DP handles all eight sets.
        adj=np.concatenate(list(self.mats),axis=1)
        return np.clip(1-freq@adj,0.,1.)

    def score(self,q,n):
        c=expected_coverage(q,n).reshape(8,100)
        a=allocate(c)
        return {(b,rarity):{k:float(v[mask].mean()) for k,v in a.items()}
                for b,masks in self.bins.items()
                for rarity,mask in zip(("rare","common"),masks)}


def test():
    geometry_test()
    profiles=[("a","a","a"),("b","a","a"),("a","b","a"),("a","a","b"),("b","b","a")]
    m=neighborhood_matrices(profiles)
    # Exactly one mismatch is eligible, two are not.
    assert m[1,1,0]==1 and m[1,2,0]==0 and m[7,4,0]==0
    np.testing.assert_array_equal(m[0],np.eye(5))
    # Toy roster, exhaustive deterministic two-genus sampling.
    import itertools
    q=1-np.concatenate(list(m),axis=1)
    c=expected_coverage(q,2).reshape(8,5)
    exhaustive=np.stack([np.mean([adj[list(s)].max(axis=0) for s in itertools.combinations(range(5),2)],axis=0) for adj in m])
    np.testing.assert_allclose(c,exhaustive,atol=1e-14)
    a=allocate(c)
    assert np.min(a["neighbor_increment"])>=0
    # Symmetric union overlap: any axis alone covers the center, Shapley splits evenly.
    toy=np.array([[0.]]+[[1.]]*7)
    p=allocate(toy)
    for name in AXES:np.testing.assert_allclose(p["shapley_"+name],[1/3])
    print("Axis masks, overlap allocation and exhaustive coverage checks passed")


def run(root,prior_path,out):
    raw=prior_path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PRIOR_SHA:raise ValueError("prior geometry digest drift")
    prior=json.loads(raw)
    if not prior["historical_archive_replayed"] or not prior["exact_raw_coverage"]:
        raise ValueError("prior geometry replay missing")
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
    # Match the historical richness support, not the later common-genus design.
    frames=[]
    for i,g in original.groupby("island_id"):
        all_names=set(g.accepted_species)
        donor=set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        right=_by_genus(donor)
        for scope,names in (("all_recorded",all_names),("source_native",set(g.loc[g.origin_status.eq("native"),"accepted_species"]))):
            if len(names)<30:continue
            left=_by_genus(names)
            frames.append(dict(key=i,region=str(loc.at[i,"analysis_regime"]),scope=scope,block=str(loc.at[i,"spatial_block"]),
                               source=donors[i][0],left=left,right=right))
    rows=[]
    for f in frames:
        left,right=f["left"],f["right"]
        if min(len(left),len(right))<10:continue
        l=ref.roster(left);r=ref.roster(right)
        for n in (15,10):
            if min(len(left),len(right))<n:continue
            a=ref.score(l,n);b=ref.score(r,n)
            row={k:f[k] for k in ("key","region","scope","block","source")}
            row["n"]=n
            for (definition,rarity),x in a.items():
                y=b[(definition,rarity)]
                pre=f"{definition}_{rarity}_"
                for term in x:
                    row[pre+"local_"+term]=x[term]
                    row[pre+"donor_"+term]=y[term]
                    row[pre+"delta_"+term]=x[term]-y[term]
                for side in ("local","donor","delta"):
                    p=pre+side+"_"
                    if abs(sum(row[p+"shapley_"+name] for name in AXES)-row[p+"neighbor_increment"])>1e-12:
                        raise AssertionError("aggregate additivity failure")
            rows.append(row)
    data=pd.DataFrame(rows)
    # Verify all prior endpoint point estimates and support before any new summary.
    checked=0
    for p in prior["panels"]:
        q=data.loc[(data.region==p["region"])&(data.scope==p["scope"])&(data.n==p["n"])]
        if support(q)!=p["support"] or enough(support(q))!=p["estimable"]:
            raise ValueError("geometry cohort replay failed")
        for d in p["definitions"]:
            if not d["estimable"]:continue
            b=d["rarity"];term="exact" if d["radius"]==0 else "radius1"
            for rarity in ("rare","common"):
                for side in ("local","donor","delta"):
                    col=f"{b}_{rarity}_{side}_{term}"
                    key=f"{side}_{rarity}"
                    for g in ("block","source"):
                        val=float(q.groupby(g)[col].mean().mean())
                        if not np.isclose(val,d["estimates"][key][g]["estimate"],atol=1e-10,rtol=0):
                            raise ValueError("raw geometry endpoint replay failed")
                        checked+=1
    if checked==0:raise ValueError("empty endpoint replay")
    print("All prior raw endpoints and cohort counts replayed exactly")
    panels=[]
    for p in prior["panels"]:
        region=p["region"];scope=p["scope"];n=p["n"]
        q=data.loc[(data.region==region)&(data.scope==scope)&(data.n==n)]
        entry={k:p[k] for k in ("region","scope","n","support","estimable","stricter_support")}
        entry["definitions"]=[]
        for b in ("species","genera"):
            for rarity in ("rare","common"):
                d=dict(rarity_definition=b,reference_bin=rarity,estimable=p["estimable"])
                if p["estimable"]:
                    pre=f"{b}_{rarity}_"
                    cols=[c for c in q.columns if c.startswith(pre)]
                    d["estimates"]={c[len(pre):]:{g:stats(q,c,g,("axis",region,scope,n)) for g in ("block","source")} for c in cols}
                    for g in ("block","source"):
                        e=d["estimates"]
                        for side in ("local","donor","delta"):
                            if abs(sum(e[side+"_shapley_"+name][g]["estimate"] for name in AXES)-e[side+"_neighbor_increment"][g]["estimate"])>1e-10:
                                raise AssertionError("reported additivity failure")
                entry["definitions"].append(d)
        panels.append(entry)
    result=dict(status="post_result_axis_allocation_not_primary",baseline_replayed=True,
                baseline_point_estimates_checked=checked,baseline_sha256=PRIOR_SHA,
                source_artifact_id=10058653212,baseline_aggregate_id=15574436493,
                original_island_eligible=928,original_species=2234,original_profiles=100,
                exact_raw_coverage=True,all_subsets=8,axis_names=list(AXES),
                no_causal_or_evolutionary_inference=True,primary_gate_unchanged=True,wcvp_unavailable=True,panels=panels)
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","work_species","genus","family","spatial_block","source_signature","longitude","latitude")):
        raise ValueError("protected key exported")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(txt+"\n")
    print("All fixed axis slots and additive accounting validated")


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
        raise SystemExit("Protected axis diagnostic stopped: "+type(exc).__name__) from None
