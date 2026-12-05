"""Native carrier opportunity and separately reconstructed WCVP scope.
Run in original protected workspace, or restored private offline source root.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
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

def run(root,prior_path,output,ranges=None,mapping=None):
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
    scopes=["source_native"];receipt=None
    if ranges is not None or mapping is not None:
        if ranges is None or mapping is None:raise ValueError("both external inputs required")
        a=pd.read_csv(ranges,usecols=["accepted_species","native_l3_codes"],dtype=str).fillna("").drop_duplicates()
        dup=a.accepted_species.duplicated(keep=False);ambiguous=int(a.loc[dup,"accepted_species"].nunique());a=a.loc[~dup]
        m=pd.read_csv(mapping,usecols=["island_id","tdwg_l3_code","tdwg_match_status"],dtype=str)
        if not m.island_id.is_unique or not set(original.island_id).issubset(set(m.island_id)):
            raise ValueError("original island ID support not reconstructed")
        original=original.merge(a,on="accepted_species",how="left",validate="many_to_one").merge(m,on="island_id",how="left",validate="many_to_one")
        original["compatible"]=np.fromiter((compatible(*row) for row in original[["origin_status","tdwg_match_status","tdwg_l3_code","native_l3_codes"]].itertuples(index=False,name=None)),bool,count=len(original))
        assert not (original.compatible&original.origin_status.eq("introduced")).any()
        scopes.append("regional_v16_compatible")
        receipt=dict(mapping_sha256=hashlib.sha256(mapping.read_bytes()).hexdigest(),
            range_sha256=hashlib.sha256(ranges.read_bytes()).hexdigest(),
            old_mapping_sha_match=hashlib.sha256(mapping.read_bytes()).hexdigest()=="e28351c297ab1ca7416b50b55a99fafd2c5d4ab6c8b984761fe987e0a57953b3",
            mapping_rows=len(m),mapping_accepted=int(m.tdwg_match_status.eq("accepted").sum()),
            exact_reference_species_matched=int(a.accepted_species.isin(triple.index).sum()),
            ambiguous_names_excluded=ambiguous,
            upgraded_unresolved_rows=int((original.compatible&original.origin_status.eq("unresolved")).sum()),
            regional_not_island_native=True,old_resolved_ledger_recovered=False)
    rows=[]
    for i,x in original.groupby("island_id",sort=True):
        all_names=set(x.accepted_species)
        donor=set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        bg=_by_genus(all_names);dg=_by_genus(donor)
        ns=[n for n in (10,15) if min(len(bg),len(dg))>=n]
        if not ns:continue
        bq=ref.roster(bg);dq=ref.roster(dg)
        bs={n:ref.score(bq,n) for n in ns};ds={n:ref.score(dq,n) for n in ns}
        sr=[("all_recorded",all_names),("source_native",set(x.loc[x.origin_status.eq("native"),"accepted_species"]))]
        if receipt:sr.append(("regional_v16_compatible",set(x.loc[x.compatible,"accepted_species"])))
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
    panels=[]
    for scope in scopes:
        for region in REGIONS:
            for n in (10,15):
                q=data[(data.scope==scope)&(data.region==region)&(data.n==n)]
                panels.append(dict(scope=scope,region=region,n=n,new_min_genera=summarize(q,(scope,region,n,"new")),
                    old_min30=summarize(q[q.n_carriers>=30],(scope,region,n,"old"))))
    out=dict(status="post_result_native_support_not_primary",original_island_eligible=928,reference_species=2234,reference_profiles=100,
             baseline_point_estimates_checked=checked,primary_gate_unchanged=True,wcvp_reconstruction=receipt,minimum_regional_support=[30,10,10],panels=panels)
    txt=json.dumps(out,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","genus","family","longitude","latitude","spatial_block","source_signature","native_l3_codes","tdwg_l3_code"))
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(txt+"\n")
    print("Anonymous native support complete")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path);p.add_argument("--prior",type=Path);p.add_argument("--output",type=Path)
    p.add_argument("--ranges",type=Path);p.add_argument("--mapping",type=Path)
    a=p.parse_args()
    try:
        if a.self_test:self_test()
        else:run(a.root,a.prior,a.output,a.ranges,a.mapping)
    except Exception as e:
        raise SystemExit("Protected native opportunity stopped: "+type(e).__name__) from None
