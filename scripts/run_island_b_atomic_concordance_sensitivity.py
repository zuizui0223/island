"""Post-result matched-roster sensitivity to later atomic-state concordance.

Frozen 2,234-species/100-profile reference and original rarity bins, geography,
origin labels and donor exclusions are unchanged. This is an empirical
restriction, not validated historical provenance or a rights-cleared subset.
Only anonymous aggregates leave original source custody.
"""
import argparse,hashlib,json,traceback,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_native_n15_selection_envelope import Ref,groups,ec,check_dp
from run_island_b_native_status_budget import INPUTS,TRAITS,load
from run_island_b_upstream_metadata_audit import read,sha,single_state,nonempty

REGIONS=("northern_midlatitude","tropical")
BINS=("species","genera")
TERMS=("exact","radius1","neighbor_increment")
FRAMES=("B","N","N_minus_B","G_minus_E")
NS=(15,10)
WEIGHTS=("block","source")
BOOT=1999
GEOMETRY_SHA="9cc4ef3bb751f4f8b6c918e8840602fa13f80aa019dd280e443174196aed163e"
NATIVE_SHA="7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90"
V1_SHA="7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577"

def enough(s):
    return s["islands"]>=30 and s["blocks"]>=10 and s["sources"]>=10
def support(q):
    return {"islands":len(q),"blocks":int(q.block.nunique()),"sources":int(q.source.nunique())}
def seed(*args):
    return int.from_bytes(hashlib.sha256("|".join(map(str,(20261206,*args))).encode()).digest()[:8],"big")
def cols(frames):
    return [f"{b}_rare_{fr}_{t}" for b in BINS for fr in frames for t in TERMS]
def scores(ref,names,n):
    g=groups(names)
    if len(g)<n:raise ValueError("inadequate genus support")
    hit=np.stack([ref.adj[[ref.ids[s] for s in g[k]]].mean(axis=0) for k in sorted(g)])
    c=ec(np.clip(1-hit,0,1),n).reshape(2,100)
    assert np.min(c[1]-c[0])>=-1e-12
    return {(b,t):float(v[m].mean()) for b,m in ref.rare.items()
            for t,v in zip(TERMS,(c[0],c[1],c[1]-c[0]))}

def endpoints(ref,rosters,n,scope):
    r={k:scores(ref,z,n) for k,z in rosters.items()}
    out={}
    for b in BINS:
        for t in TERMS:
            k=(b,t)
            out[f"{b}_rare_B_{t}"]=r["B"][k]-r["D"][k]
            if scope=="native":
                out[f"{b}_rare_N_{t}"]=r["N"][k]-r["D"][k]
                out[f"{b}_rare_N_minus_B_{t}"]=r["N"][k]-r["B"][k]
                out[f"{b}_rare_G_minus_E_{t}"]=r["G"][k]-r["E"][k]
    return out

def native_rosters(x,donor,retained):
    all_names=set(x.accepted_species)&retained
    native=set(x.loc[x.origin_status.eq("native"),"accepted_species"])&retained
    excl=set(x.loc[~x.origin_status.eq("introduced"),"accepted_species"])&retained
    ng=set(groups(native))
    g=set().union(*(set(v) for k,v in groups(excl).items() if k in ng))
    return {"B":all_names,"D":donor&retained,"N":native,"E":excl,"G":g}

def statistics(q,c,g,label):
    a=q.groupby(g,sort=True)[c].mean().to_numpy(float)
    assert np.isfinite(a).all()
    w=np.random.default_rng(seed(*label,g)).multinomial(len(a),np.full(len(a),1/len(a)),size=BOOT)
    ci=np.quantile(w@a/len(a),[.025,.975],axis=0)
    return {k:{"estimate":float(a[:,i].mean()),"interval":ci[:,i].tolist()} for i,k in enumerate(c)}
def regional(q,c,g,label):
    t=q[q.region.eq("tropical")];n=q[q.region.eq("northern_midlatitude")]
    o={"tropical_support":support(t),"north_support":support(n)}
    o["estimable"]=enough(o["tropical_support"]) and enough(o["north_support"])
    if not o["estimable"]:return o
    a=t.groupby(g,sort=True)[c].mean();b=n.groupby(g,sort=True)[c].mean()
    ix=a.index.union(b.index);x=a.reindex(ix).to_numpy(float);y=b.reindex(ix).to_numpy(float)
    xa=np.isfinite(x[:,0]);ya=np.isfinite(y[:,0])
    assert np.isfinite(x[xa]).all() and np.isfinite(y[ya]).all()
    w=np.random.default_rng(seed(*label,g,"regional")).multinomial(len(ix),np.full(len(ix),1/len(ix)),size=BOOT)
    na=w@xa.astype(float);nb=w@ya.astype(float);ok=(na>0)&(nb>0)
    assert ok.sum()>=1980
    v=(w[ok]@np.nan_to_num(x))/na[ok,None]-(w[ok]@np.nan_to_num(y))/nb[ok,None]
    ci=np.quantile(v,[.025,.975],axis=0);m=a.mean().to_numpy()-b.mean().to_numpy()
    o["estimates"]={k:{"estimate":float(m[i]),"interval":ci[:,i].tolist()} for i,k in enumerate(c)}
    o["overlap_clusters"]=int((xa&ya).sum())
    return o

def summarize(q,c,label):
    s=support(q)
    return {"support":s,"estimable":enough(s),
            "estimates":{g:statistics(q,c,g,label) for g in WEIGHTS} if enough(s) else {}}
def fixture():
    check_dp()
    # Removing one species must not reclassify the fixed reference or change
    # donor eligibility by reintroducing a removed focal name.
    x=pd.DataFrame({"accepted_species":["A a","A b","B b"],"origin_status":["native","unresolved","introduced"]})
    old_d={"C c"}
    z=native_rosters(x,old_d,{"A a","B b","C c"})
    assert z=={"B":{"A a","B b"},"D":{"C c"},"N":{"A a"},"E":{"A a"},"G":{"A a"}}
    rows=[dict(region=r,block=i,source=i,v=i/100+d) for r,d in (("tropical",-.04),("northern_midlatitude",0)) for i in range(30)]
    a=regional(pd.DataFrame(rows),["v"],"block",("fixture",))
    np.testing.assert_allclose([a["estimates"]["v"]["estimate"],*a["estimates"]["v"]["interval"]],-.04,atol=1e-12)
    print("Exact coverage, fixed donor exclusion and shared-group bootstrap fixtures passed")

def run(root,v1,geo_receipt,native_receipt):
    d,flora=load(root)
    assert len(d)==928 and len(flora)==81635
    assert sha(geo_receipt)==GEOMETRY_SHA and sha(native_receipt)==NATIVE_SHA
    prior_geo=json.loads(geo_receipt.read_text());prior_nat=json.loads(native_receipt.read_text())
    l=read(root/next(iter(INPUTS)))
    l=l[l.trait_name.isin(TRAITS)&l.evidence_scope.eq("species_direct")&
        l.evidence_quality.isin(["high","medium"])&l.normalized_value.ne("")&
        ~l.normalized_value.str.contains("|",regex=False)].copy()
    assert not l.duplicated(["accepted_species","trait_name"]).any()
    tr=l.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    assert len(tr)==2234
    ref=Ref(tr)
    vp=v1/"direct_species_trait_ledger.csv.gz"
    assert sha(vp)==V1_SHA
    u=read(vp);u=u[u.trait_name.isin(TRAITS)].copy()
    assert not u.duplicated(["accepted_species","trait_name"]).any()
    u["singleton"]=u.state_set.map(single_state)
    z=l.loc[l.accepted_species.isin(tr.index),["accepted_species","trait_name","normalized_value","evidence_quality"]].merge(u[["accepted_species","trait_name","singleton","quality","resolution_status","source_lineages"]],on=["accepted_species","trait_name"],how="left",validate="one_to_one")
    assert len(z)==6702
    match=z.normalized_value.eq(z.singleton)&z.resolution_status.eq("resolved")&z.source_lineages.map(lambda s:nonempty(s) and any(nonempty(t) for t in s.split("|")))
    assert int(match.sum())==6463
    keep=set(z.groupby("accepted_species").size().index[z.assign(ok=match).groupby("accepted_species").ok.all()])
    assert len(keep)==2029
    all_ref=set(tr.index)
    ids={ref.ids[s] for s in keep}
    retained_centers={b:{"reference_rare_centers":int(m.sum()),"represented_by_retained_species":sum(bool(m[i]) for i in ids)} for b,m in ref.rare.items()}
    geo=read(root/"fixed/isolation/results/purpose_shortest_island_data.csv").drop_duplicates("island_id").set_index("island_id")
    a=read(root/"fixed/source/result/island_source_assignments.csv.gz")
    a=a[a.island_id.isin(flora.island_id.astype(str))&a.source_mode.eq("geo_k5")&a.source_rank.astype(int).between(1,5)].copy()
    a["rank"]=a.source_rank.astype(int)
    assert len(a)==4640 and not a.duplicated(["island_id","rank"]).any()
    donors=a.sort_values(["island_id","rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    mainland=read(root/"fixed/source/source/gift_native_mainland_flora.csv.gz")
    gift=mainland[mainland.work_species.isin(all_ref)].groupby("entity_ID").work_species.agg(set).to_dict()
    rows=[]
    for i,x in flora.groupby("island_id",sort=True):
        k=str(i);region=geo.at[k,"analysis_regime"]
        if region not in REGIONS:continue
        ds=donors[k];assert len(ds)==5 and len(set(ds))==5
        names=set(x.accepted_species)
        old_d=set().union(*(gift.get(s,set()) for s in ds))-names
        old=native_rosters(x,old_d,all_ref);new=native_rosters(x,old_d,keep)
        # Original broad parent >=30 carriers, retained broad sensitivity
        # applies the same 30-carrier floor. Native uses the expanded n-genus
        # opportunity rule with no 30-native-carrier floor.
        for n in NS:
            for scope,required in (("broad",("B","D")),("native",("B","E","G","N","D"))):
                if any(len(groups(old[fr]))<n for fr in required):continue
                if scope=="broad":assert len(old["B"])>=30
                eligible=all(len(groups(new[fr]))>=n for fr in required)
                if scope=="broad":eligible=eligible and len(new["B"])>=30
                old_score=endpoints(ref,{fr:old[fr] for fr in required},n,scope)
                row={"key":k,"region":region,"scope":scope,"n":n,"block":geo.at[k,"spatial_block"],
                    "source":ds[0],"eligible":eligible,
                    "original_resolved50":2*int(x.origin_status.isin(["native","introduced"]).sum())>=len(x)}
                row.update({"old_"+p:v for p,v in old_score.items()})
                if eligible:
                    new_score=endpoints(ref,{fr:new[fr] for fr in required},n,scope)
                    row.update({"new_"+p:v for p,v in new_score.items()})
                    row.update({"change_"+p:new_score[p]-v for p,v in old_score.items()})
                rows.append(row)
    q=pd.DataFrame(rows)
    assert not q.duplicated(["key","scope","n"]).any()
    checks=0;maxerr=0.
    panels=[];contrasts=[]
    for n in NS:
        for scope in ("broad","native"):
            cc=cols(("B",) if scope=="broad" else FRAMES)
            oldc=["old_"+c for c in cc];pairc=oldc+["new_"+c for c in cc]+["change_"+c for c in cc]
            p=q[(q.scope==scope)&(q.n==n)]
            for region in REGIONS:
                a=p[p.region.eq(region)];b=a[a.eligible]
                if scope=="broad":
                    base=next(v for v in prior_geo["panels"] if v["region"]==region and v["scope"]=="all_recorded" and v["n"]==n)
                    assert support(a)==base["support"]
                    for g in WEIGHTS:
                        for bin_name in BINS:
                            d0=next(v for v in base["definitions"] if v["rarity"]==bin_name and v["radius"]==0)
                            d1=next(v for v in base["definitions"] if v["rarity"]==bin_name and v["radius"]==1)
                            e0=d0["estimates"]["delta_rare"][g]["estimate"]
                            e1=d1["estimates"]["delta_rare"][g]["estimate"]
                            for term,val in zip(TERMS,(e0,e1,e1-e0)):
                                m=float(a.groupby(g)["old_"+f"{bin_name}_rare_B_{term}"].mean().mean());err=abs(m-val)
                                assert err<1e-10;checks+=1;maxerr=max(maxerr,err)
                else:
                    base=next(v for v in prior_nat["panels"] if v["region"]==region and v["stratum"]=="new" and v["n"]==n)
                    assert support(a)==base["support"]
                    if base["estimable"]:
                        for g in WEIGHTS:
                            for c in cc:
                                m=float(a.groupby(g)["old_"+c].mean().mean());err=abs(m-base["estimates"][g][c]["estimate"])
                                assert err<1e-10;checks+=1;maxerr=max(maxerr,err)
                panels.append({"n":n,"scope":scope,"region":region,
                    "original":summarize(a,oldc,(n,scope,region,"original")),
                    "matched":summarize(b,pairc,(n,scope,region,"matched")),
                    "original_resolved50_matched_support":support(b[b.original_resolved50])})
            b=p[p.eligible]
            contrasts.append({"n":n,"scope":scope,
                "original":{g:regional(p,oldc,g,(n,scope,"original")) for g in WEIGHTS},
                "matched":{g:regional(b,pairc,g,(n,scope,"matched")) for g in WEIGHTS}})
    assert checks>100
    return {"status":"post_result_fixed_reference_atomic_concordance_sensitivity",
        "original_species":2234,"retained_species":2029,"frozen_profiles":100,
        "retained_distinct_profiles":len(ids),"rare_center_representation":retained_centers,
        "original_parent_islands":928,"original_baseline_points_replayed":checks,"max_replay_absolute_error":maxerr,
        "minimum_support":[30,10,10],"bootstrap_draws":BOOT,
        "panels":panels,"regional":contrasts,
        "new_trait_or_origin_labels":0,"primary_gate_unchanged":True,
        "protected_ids_exported":False,"rights_clearance":False,
        "limits":"Same original reference and donor exclusion; matched eligible islands compare original and concordant species rosters using fixed genus sampling. Concordance is a selected later-state match, not verified original evidence or a random deletion. Native status resolution remains on original labels and denominator. No primary rescue or causation."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","geometry","native","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.geometry,a.native)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            if any('"'+k+'"' in s for k in ("key","island_id","accepted_species","entity_ID","work_species","spatial_block","source_signature","longitude","latitude")):raise ValueError("protected key export")
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print("Original endpoint replay and matched-roster sensitivity complete.")
    except Exception as e:
        frames=traceback.extract_tb(e.__traceback__)
        last=next((f for f in reversed(frames) if Path(f.filename).name==Path(__file__).name),frames[-1])
        raise SystemExit("Concordance sensitivity stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
