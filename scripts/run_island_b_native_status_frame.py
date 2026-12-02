"""Native status frame decomposition; same original eligible cohorts, no raw export."""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
import island_b_status_frame_core as core
from run_island_b_axis_neighborhood import (
    AxisGeometry, AXES, support, test as axis_test,
    _complete_direct, _by_genus, strict_direct_928_flora, TRAITS,
)
PRIOR_SHA="4aa0f7069809f49286bc182d80971cbd012a8ab729759d46cfd3feb9ea67d22b"
INPUTS={
"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz":"9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745",
"fixed/canonical/input/chapter1_status_flora.csv.gz":"6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a",
"fixed/isolation/results/purpose_shortest_island_data.csv":"9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a",
"fixed/source/result/island_source_assignments.csv.gz":"8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44",
"fixed/source/source/gift_native_mainland_flora.csv.gz":"3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef"}
TERMS=("exact","radius1","neighbor_increment")+tuple("shapley_"+a for a in AXES)
REGIONS=("northern_high_latitude","northern_midlatitude","southern_extratropical","tropical")
COLS=[f"{b}_{k}_{m}_{t}" for b in ("species","genera") for k in ("rare","common","rare_minus_common")
      for m in ("delta","broad_delta","paired_scope_minus_broad") for t in TERMS]

def compatible(origin, matched, code, ranges):
    return origin=="native" or (
        origin=="unresolved" and matched=="accepted" and isinstance(code,str) and bool(code)
        and isinstance(ranges,str) and code in ranges.split("|"))

def self_test():
    axis_test()
    assert compatible("native","no_match",None,None)
    assert compatible("unresolved","accepted","X","X|Y")
    assert not compatible("introduced","accepted","X","X|Y")
    assert not compatible("unresolved","ambiguous","X","X|Y")
    assert not compatible("unresolved","accepted","X","XX|Y")
    print("Native scope safeguards passed")

def summarize(q,label):
    c=support(q);o={"support":c,"estimable":all(c[k]>=v for k,v in (("islands",30),("blocks",10),("sources",10)))}
    if not o["estimable"]:return o
    o["estimates"]={k:{} for k in COLS}
    o["median_scope_fraction"]=float(q.scope_fraction.median())
    o["median_resolved_fraction"]=float(q.resolved_fraction.median())
    for g in ("block","source"):
        x=q.groupby(g,sort=True)[COLS].mean().to_numpy(float)
        seed=int.from_bytes(hashlib.sha256("|".join(map(str,(20261208,*label,g))).encode()).digest()[:8],"big")
        w=np.random.default_rng(seed).multinomial(len(x),np.full(len(x),1/len(x)),size=1999)
        ci=np.quantile(w@x/len(x),[.025,.975],axis=0)
        for i,k in enumerate(COLS):
            o["estimates"][k][g]={"estimate":float(x[:,i].mean()),"interval":ci[:,i].tolist()}
    return o

def run(root,prior_path,output,native_path):
    for p,h in INPUTS.items():
        if hashlib.sha256((root/p).read_bytes()).hexdigest()!=h:
            raise ValueError("protected input digest drift")
    raw=prior_path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PRIOR_SHA:raise ValueError("axis aggregate digest drift")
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
    rows=[];frame_rows=[]
    for i,x in original.groupby("island_id",sort=True):
        all_names=set(x.accepted_species)
        donor=set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        bg=_by_genus(all_names);dg=_by_genus(donor)
        ns=[n for n in (10,15) if min(len(bg),len(dg))>=n]
        if not ns:continue
        bq=ref.roster(bg);dq=ref.roster(dg)
        bs={n:ref.score(bq,n) for n in ns};ds={n:ref.score(dq,n) for n in ns}
        sr=[("all_recorded",all_names),("source_native",set(x.loc[x.origin_status.eq("native"),"accepted_species"]))]
        for scope,names in sr:
            ng=bg if scope=="all_recorded" else _by_genus(names)
            active=[n for n in ns if len(ng)>=n]
            if not active:continue
            sq=bq if scope=="all_recorded" else ref.roster(ng)
            for n in active:
                ss=bs[n] if scope=="all_recorded" else ref.score(sq,n)
                row=dict(key=i,n=n,scope=scope,region=str(loc.at[i,"analysis_regime"]),block=str(loc.at[i,"spatial_block"]),source=donors[i][0],n_carriers=len(names),scope_fraction=len(names)/len(all_names),resolved_fraction=float(x.origin_status.isin(("native","introduced")).mean()))
                for (b,k),v in ss.items():
                    for term,val in v.items():
                        dv=ds[n][(b,k)][term];bv=bs[n][(b,k)][term];pre=f"{b}_{k}_"
                        for lab,value in (("local",val),("donor",dv),("delta",val-dv),("broad_delta",bv-dv),("paired_scope_minus_broad",val-bv)):
                            row[pre+lab+"_"+term]=value
                for b in ("species","genera"):
                    for term in TERMS:
                        for mode in ("delta","broad_delta","paired_scope_minus_broad"):
                            row[f"{b}_rare_minus_common_{mode}_{term}"]=row[f"{b}_rare_{mode}_{term}"]-row[f"{b}_common_{mode}_{term}"]
                rows.append(row)
                if scope=="source_native":
                    e_names=set(x.loc[~x.origin_status.eq("introduced"),"accepted_species"])
                    eg=_by_genus(e_names)
                    gg={k:eg[k] for k in ng}
                    assert set(gg)==set(ng) and set(ng).issubset(eg)
                    ee=ref.score(ref.roster(eg),n)
                    ge=ref.score(ref.roster(gg),n)
                    meta=dict(key=i,n=n,region=row["region"],block=row["block"],source=int(row["source"]),
                              n_carriers=len(names),resolved_fraction=row["resolved_fraction"],
                              native_fraction_of_E_genera=len(ng)/len(eg),
                              native_fraction_of_E_species=len(names)/len(e_names))
                    frame_rows.append(core.make_row(meta,dict(B=bs[n],E=ee,G=ge,N=ss),ds[n]))
    data=pd.DataFrame(rows);checked=0
    for p in prior["panels"]:
        q=data[(data.scope==p["scope"])&(data.region==p["region"])&(data.n==p["n"])&(data.n_carriers>=30)]
        if support(q)!=p["support"]:raise ValueError("historical cohort replay failed")
        for d in p["definitions"]:
            if not d["estimable"]:continue
            pre=d["rarity_definition"]+"_"+d["reference_bin"]+"_"
            for k,e in d["estimates"].items():
                for g in ("block","source"):
                    if not np.isclose(q.groupby(g)[pre+k].mean().mean(),e[g]["estimate"],atol=1e-10,rtol=0):
                        raise ValueError("historical axis estimate replay failed")
                    checked+=1
    assert checked==2880
    print("2880 old points replayed")
    raw=native_path.read_bytes()
    native_sha=hashlib.sha256(raw).hexdigest()
    if native_sha!="5d21d628be331d60792a5efbb045a20118736321287667ed80711845dfaf4066":
        raise ValueError("canonical native aggregate digest drift")
    native=json.loads(raw);native_checked=0
    data["source"]=data.source.astype(int)
    for p in native["panels"]:
        t=data[(data.scope==p["scope"])&(data.region==p["region"])&(data.n==p["n"])]
        for label,q in (("new_min_genera",t),("old_min30",t[t.n_carriers>=30])):
            old=p[label]
            assert core.support(q)==old["support"] and core.enough(q)==old["estimable"]
            if old["estimable"]:
                for c,s in old["estimates"].items():
                    for g in ("block","source"):
                        if not np.isclose(q.groupby(g)[c].mean().mean(),s[g]["estimate"],atol=1e-10,rtol=0):
                            raise ValueError("canonical native point replay failed")
                        native_checked+=1
    assert native_checked==1296 and len(frame_rows)==258
    print("Canonical native opportunity estimates replayed")
    result=core.summarize(frame_rows,dict(historical_axis_points=checked,native_opportunity_points=native_checked))
    result.update(source_archive_sha256="b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999",
                  native_aggregate_sha256=native_sha,original_island_eligible=928)
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","genus","family","longitude","latitude","spatial_block","source_signature")):
        raise ValueError("protected identity export")
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(txt+"\n")
    print("All native status frame slots complete; anonymous only")

def test():
    self_test()
    donor={(b,k):{t:.25 for t in core.TERMS} for b in core.BINS for k in ("rare","common")}
    sc={fr:{z:{t:.25+d for t in core.TERMS} for z in donor} for fr,d in zip(("B","E","G","N"),(0.,.01,-.03,-.02))}
    q=core.make_row({},sc,donor)
    assert np.isclose(q["species_rare_N_minus_B_neighbor_increment"],-.02)
    assert np.isclose(q["species_rare_G_minus_E_neighbor_increment"],-.04)
    rows=[]
    for region,offset in (("tropical",-.05),("northern_midlatitude",0.)):
        for j in range(12):
            for k in range(3):
                rows.append(dict(region=region,block=j,source=j,**{c:j/100+offset for c in core.COLS}))
    d=core.regional(pd.DataFrame(rows),"source",("toy",))
    assert d["overlap_clusters"]==12
    for v in d["estimates"].values():
        np.testing.assert_allclose([v["estimate"],*v["interval"]],-.05,atol=1e-12)
    print("Ordered additive accounting and joint-cluster contrast verified")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path);p.add_argument("--prior",type=Path)
    p.add_argument("--native",type=Path);p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        if a.self_test:test()
        else:run(a.root,a.prior,a.output,a.native)
    except Exception as e:
        raise SystemExit("Protected native status-frame diagnostic stopped: "+type(e).__name__) from None
