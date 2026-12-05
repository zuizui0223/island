"""A–B focal/donor and measured-carrier selection accounting; anonymous aggregates only."""
import argparse,hashlib,json,traceback
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_native_status_budget import INPUTS,TRAITS,load
import run_island_b_native_n15_selection_envelope as env

GEO_SHA="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
PRIOR_SHA="7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90"
COV=["log_distance_to_continent_km","log_island_area_km2","climate_pc1","climate_pc2","climate_pc3","climate_pc4"]
REGIONS=["northern_midlatitude","tropical","northern_high_latitude","southern_extratropical"]
TERMS=[f"{b}_{t}" for b in ("species","genera") for t in ("exact","neighbor_increment")]
DRAWS=1999
BRIDGE_SHA="fd6c51384836f3a4aad0705c48767571a7c36d98c5ed3a31a16cbe2681959cc8"
GENUS_SHA="5d7c84f88b47ad995e95f6502ac74a94276fc1b25d962bdcfe45dd036fa6fa0a"
PREFIXES=("gap_","original_","selection_","focal_original_","focal_genus_","focal_measured_","donor_original_","donor_matched_","genus_selection_","within_selection_","donor_selection_")
CENTER=("center_measured_focal","center_measured_donor","center_unmeasured_donor","center_measured_gap","center_unmeasured_gap")

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seed(*parts):return int.from_bytes(hashlib.sha256("|".join(map(str,(20261205,*parts))).encode()).digest()[:8],"big")
def score(ref,names,n):
    g=env.groups(names)
    assert len(g)>=n
    f=np.stack([np.bincount([ref.ids[s] for s in g[k]],minlength=100)/len(g[k]) for k in sorted(g)])
    c=env.ec(np.clip(1-f@ref.adj,0,1),n).reshape(2,100)
    return np.array([v[ref.rare[b]].mean() for b in ("species","genera") for v in (c[0],c[1]-c[0])])
def support(q):
    return dict(islands=len(q),blocks=int(q.block.nunique()),sources=int(q.source.nunique()))
def eligible(q):
    s=support(q)
    return s["islands"]>=30 and s["blocks"]>=10 and s["sources"]>=10
def overlap(a,b):
    x=set(env.groups(a));y=set(env.groups(b))
    return len(x&y)/len(x|y)
def sc_share(names,states):
    g=env.groups(names)
    return float(np.mean([np.mean([states[x]=="SC" for x in names0]) for names0 in g.values()]))
def traits_to_row(prefix,a):
    return {prefix+k:float(v) for k,v in zip(TERMS,a)}

def moments(q,cols,ys,group,counts):
    v=q[cols].to_numpy(float)
    scale=v.std(axis=0)
    if not np.isfinite(v).all() or (scale<=1e-12).any():return None
    X=np.c_[np.ones(len(q)),(v-v.mean(axis=0))/scale]
    Y=q[ys].to_numpy(float)
    assert np.isfinite(Y).all()
    labels=sorted(q[group].unique())
    groups=[np.flatnonzero(q[group].to_numpy()==g) for g in labels]
    A=np.stack([X[z].T@X[z]/len(z) for z in groups])
    B=np.stack([X[z].T@Y[z]/len(z) for z in groups])
    a=A.sum(axis=0);b=B.sum(axis=0)
    if np.linalg.matrix_rank(a)<a.shape[0] or np.linalg.cond(a)>1e10:return None
    point=np.linalg.solve(a,b)
    aa=np.einsum("bg,gij->bij",counts,A);bb=np.einsum("bg,giy->biy",counts,B)
    draws=np.full((len(counts),len(cols)+1,len(ys)),np.nan)
    for i,(ai,bi) in enumerate(zip(aa,bb)):
        if np.linalg.matrix_rank(ai)==ai.shape[0] and np.linalg.cond(ai)<=1e10:
            draws[i]=np.linalg.solve(ai,bi)
    return point,draws

def interval(point,draws):
    a=draws[np.isfinite(draws)]
    r=dict(estimate=float(point),valid_draws=len(a))
    if len(a)>=int(.99*DRAWS):r["interval"]=np.quantile(a,[.025,.975]).tolist()
    return r

def profile_coverage(ref,names,n):
    g=env.groups(names)
    f=np.stack([np.bincount([ref.ids[s] for s in g[k]],minlength=100)/len(g[k]) for k in sorted(g)])
    return env.ec(np.clip(1-f@ref.adj,0,1),n).reshape(2,100)

def verify_accounting(values,ys):
    ix={v:i for i,v in enumerate(ys)}
    def val(prefix,term):return values[...,ix[prefix+term]]
    for term in TERMS:
        gap=val("gap_",term);orig=val("original_",term);sel=val("selection_",term)
        f0=val("focal_original_",term);fg=val("focal_genus_",term);fm=val("focal_measured_",term)
        d0=val("donor_original_",term);dm=val("donor_matched_",term)
        gs=val("genus_selection_",term);ws=val("within_selection_",term);ds=val("donor_selection_",term)
        for u,v in [(gap,fm-dm),(orig,f0-d0),(sel,gap-orig),(gs,fg-f0),(ws,fm-fg),(ds,dm-d0),(sel,gs+ws-ds)]:
            np.testing.assert_allclose(u,v,atol=1e-10,rtol=0,equal_nan=True)
    if all(x in ix for x in CENTER):
        f,d0,d1,g0,g1=[values[...,ix[x]] for x in CENTER]
        np.testing.assert_allclose(g0,f-d0,atol=1e-10,rtol=0,equal_nan=True)
        np.testing.assert_allclose(g1,-d1,atol=1e-10,rtol=0,equal_nan=True)
        np.testing.assert_allclose(g0+g1,val("gap_","species_exact"),atol=1e-10,rtol=0,equal_nan=True)

def regress(q,group,label,previous,center):
    # All responses fitted jointly with the original fixed standardized design
    # and the original cluster draws. No outcome-specific cohort or predictor.
    G=int(q[group].nunique())
    counts=np.random.default_rng(seed(*label,group)).multinomial(G,np.full(G,1/G),DRAWS)
    ys=[prefix+k for prefix in PREFIXES for k in TERMS]+(list(CENTER) if center else [])
    Y=q[ys].to_numpy(float)
    verify_accounting(Y,ys)
    fit=moments(q,COV+["sc"],ys,group,counts)
    assert fit is not None
    point,draw=fit
    p=point[-1];boot=draw[:,-1,:]
    verify_accounting(p,ys)
    verify_accounting(boot,ys)
    old=previous["effects"][group]["add_SC"]["effects"]["sc"]
    err=[]
    for j,key in enumerate(ys[:12]):
        err.append(abs(p[j]-old[key]["estimate"]))
        r=interval(p[j],boot[:,j])
        assert r["valid_draws"]==old[key]["valid_draws"]
        if "interval" in old[key]:
            np.testing.assert_allclose(r["interval"],old[key]["interval"],atol=1e-9,rtol=0)
    assert max(err)<1e-9
    return dict(coefficient_replay_count=len(err),max_replay_error=max(err),
        effects={key:interval(p[j],boot[:,j]) for j,key in enumerate(ys)},
        exact_additive_accounting=True)

def med(q,cols):
    return {c:float(q[c].median()) for c in cols} if len(q) else {}

def run(a):
    for p,h in INPUTS.items():assert digest(a.root/p)==h
    assert digest(a.geo)==GEO_SHA and digest(a.prior)==PRIOR_SHA and digest(a.prior_bridge)==BRIDGE_SHA and digest(a.prior_genus)==GENUS_SHA
    previous=json.loads(a.prior_bridge.read_text())
    prior_genus=json.loads(a.prior_genus.read_text())
    assert prior_genus["prior_common_carrier_replay"]["points"]==288
    prior=json.loads(a.prior.read_text())
    env.check_dp()
    d,f=load(a.root);assert len(d)==928 and len(f)==81635
    led=pd.read_csv(a.root/next(iter(INPUTS)),dtype=str,usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    led=led[led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.str.contains("|",regex=False)].copy()
    t=led[led.trait_name.isin(TRAITS)]
    assert not t.duplicated(["accepted_species","trait_name"]).any()
    tr=t.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr)
    # Use the actual A atomic-state definitions; never merge unknown with SI.
    r=led[led.trait_name.eq("self_incompatibility")&led.accepted_species.isin(tr.index)&led.normalized_value.isin(["SC","SI"])]
    assert not r.duplicated(["accepted_species","trait_name"]).any()
    states=r.set_index("accepted_species").normalized_value.to_dict()
    measured=set(states)
    assert len(measured)==759
    measured_center=np.bincount([ref.ids[s] for s in measured],minlength=100)>0
    rare_measured=ref.rare["species"]&measured_center
    rare_unmeasured=ref.rare["species"]&~measured_center
    assert rare_measured.sum()==8 and rare_unmeasured.sum()==21
    reproductive_counts={}
    for trait,valid in (("self_incompatibility",{"SC","SI"}),("mating_system",{"predominantly_selfing","obligate_selfing","predominantly_outcrossing"}),("autonomous_selfing_capacity",{"autonomous","delayed","absent"})):
        v=led[led.trait_name.eq(trait)&led.accepted_species.isin(tr.index)&led.normalized_value.isin(valid)]
        assert not v.duplicated(["accepted_species","trait_name"]).any()
        reproductive_counts[trait]={"species":len(v),"states":{str(k):int(n) for k,n in v.normalized_value.value_counts().items()}}
    oldgeo=pd.read_csv(a.root/list(INPUTS)[2],usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates().set_index("island_id")
    geo=pd.read_csv(a.geo,usecols=["island_id","analysis_regime","spatial_block",*COV]).set_index("island_id")
    assert geo.index.is_unique and len(geo)==8264 and oldgeo.index.is_unique
    unmatched=set(f.island_id)-set(geo.index)
    assert unmatched<={"gshhg_2.3.7_h_8b13189234b949ee1ff6"}
    common=sorted(set(f.island_id)&set(geo.index))
    for c in ("analysis_regime","spatial_block"):
        assert geo.loc[common,c].astype(str).equals(oldgeo.loc[common,c].astype(str))
    s=pd.read_csv(a.root/list(INPUTS)[3],usecols=["island_id","source_mode","source_rank","entity_ID"])
    s=s[s.island_id.isin(f.island_id)&s.source_mode.eq("geo_k5")&s.source_rank.between(1,5)]
    assert not s.duplicated(["island_id","source_rank"]).any()
    donors=s.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    main=pd.read_csv(a.root/list(INPUTS)[4],usecols=["entity_ID","work_species"])
    gift=main[main.work_species.isin(tr.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    records=[];replay=[];support_rows=[]
    for i,x in f.groupby("island_id",sort=True):
        reg=oldgeo.at[i,"analysis_regime"]
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        all_names=set(x.accepted_species);nat=set(x.loc[x.origin_status.eq("native"),"accepted_species"])
        donor=set().union(*(gift.get(k,set()) for k in ds))-all_names
        dg=env.groups(donor);dm=donor&measured;dmg=env.groups(dm)
        meta=dict(region=reg,block=str(oldgeo.at[i,"spatial_block"]),source=int(ds[0]))
        for n in (10,15):
            if min(len(env.groups(all_names)),len(dg))<n:continue
            bd=score(ref,all_names,n);dd=score(ref,donor,n)
            for scope,names in (("B",all_names),("N",nat)):
                g=env.groups(names)
                if len(g)<n:continue
                orig=bd if scope=="B" else score(ref,names,n)
                if scope=="N" and n==15 and reg in ("tropical","northern_midlatitude"):
                    v=dict(meta,qualified=int(x.origin_status.isin(["native","introduced"]).sum())*2>=len(x))
                    for j,b in enumerate(("species","genera")):
                        for k,term in enumerate(("exact","neighbor_increment")):
                            v[f"{b}_rare_N_{term}"]=float(orig[2*j+k]-dd[2*j+k])
                            v[f"{b}_rare_N_minus_B_{term}"]=float(orig[2*j+k]-bd[2*j+k])
                    replay.append(v)
                nm=names&measured;ng=env.groups(nm)
                available=dict(meta,n=n,scope=scope,known_focal_genera=len(ng),known_donor_genera=len(dmg),
                    known_focal_species=len(nm),focal_species=len(names),
                    measured_species_fraction=len(nm)/len(names),measured_genus_fraction=len(ng)/len(g),
                    donor_measured_genus_fraction=len(dmg)/len(dg),
                    corrected_geo_complete=i in geo.index and np.isfinite(geo.loc[i,COV].to_numpy(float)).all())
                support_rows.append(available)
                if len(ng)<n or not available["corrected_geo_complete"]:continue
                sc=sc_share(nm,states);obs=score(ref,nm,n)
                ng_names=set(ng)
                ig_names={sp for sp in names if env.genus(sp) in ng_names}
                assert set(env.groups(ig_names))==ng_names and nm<=ig_names<=names
                ig=score(ref,ig_names,n)
                for frame in ("focal_SC_original_donor","both_SC"):
                    if frame=="both_SC" and len(dmg)<n:continue
                    dn=dd if frame=="focal_SC_original_donor" else score(ref,dm,n)
                    dn_names=donor if frame=="focal_SC_original_donor" else dm
                    rr=dict(available,frame=frame,sc=sc,genus_overlap=overlap(nm,dn_names),**{c:float(geo.at[i,c]) for c in COV})
                    rr.update(traits_to_row("gap_",obs-dn))
                    rr.update(traits_to_row("original_",orig-dd))
                    rr.update(traits_to_row("selection_",(obs-dn)-(orig-dd)))
                    for prefix,value in (("focal_original_",orig),("focal_genus_",ig),("focal_measured_",obs),
                                         ("donor_original_",dd),("donor_matched_",dn),
                                         ("genus_selection_",ig-orig),("within_selection_",obs-ig),("donor_selection_",dn-dd)):
                        rr.update(traits_to_row(prefix,value))
                    if reg=="northern_midlatitude" and scope=="B" and n==15 and frame=="focal_SC_original_donor":
                        pc=profile_coverage(ref,nm,n)[0]
                        dc=profile_coverage(ref,donor,n)[0]
                        np.testing.assert_allclose(pc[rare_unmeasured],0,atol=1e-12,rtol=0)
                        cm=float(pc[rare_measured].sum()/29)
                        dm0=float(dc[rare_measured].sum()/29)
                        dm1=float(dc[rare_unmeasured].sum()/29)
                        rr.update(dict(center_measured_focal=cm,center_measured_donor=dm0,
                            center_unmeasured_donor=dm1,center_measured_gap=cm-dm0,center_unmeasured_gap=-dm1))
                    records.append(rr)
    checked=env.replay(pd.DataFrame(replay),prior)
    assert checked["points"]==48
    # Support even if zero usable SC rows: this is a real coverage result.
    allq=pd.DataFrame(support_rows);rec=pd.DataFrame(records)
    panels=[]
    oldpanels={(x["region"],x["scope"],x["n"],x["frame"]):x for x in previous["panels"]}
    genuspanels={(x["region"],x["scope"],x["n"],x["frame"]):x for x in prior_genus["panels"]}
    replay_count=0;replay_max=0.
    for reg in REGIONS:
      for scope in ("B","N"):
        for n in (10,15):
          q=allq[(allq.region==reg)&(allq.scope==scope)&(allq.n==n)]
          for frame in ("focal_SC_original_donor","both_SC"):
            q0=q[q.corrected_geo_complete&q.known_focal_genera.ge(n)]
            if frame=="both_SC":q0=q0[q0.known_donor_genera.ge(n)]
            panel=dict(region=reg,scope=scope,n=n,frame=frame,original_support=support(q),matched_support=support(q0),
                original_metadata_medians=med(q,["measured_species_fraction","measured_genus_fraction","donor_measured_genus_fraction"]),
                matched_metadata_medians=med(q0,["measured_species_fraction","measured_genus_fraction","donor_measured_genus_fraction"]),
                estimable=False)
            old=oldpanels[reg,scope,n,frame];gp=genuspanels[reg,scope,n,frame]
            assert panel["original_support"]==old["original_support"]==gp["original_support"]
            assert panel["matched_support"]==old["matched_support"]==gp["matched_support"]
            if eligible(q0) and reg in ("northern_midlatitude","tropical"):
                t=rec[(rec.region==reg)&(rec.scope==scope)&(rec.n==n)&(rec.frame==frame)].copy()
                assert support(t)==support(q0)
                panel["estimable"]=True
                panel["matched_SC_median"]=float(t.sc.median())
                assert old["estimable"] and gp["estimable"] and abs(panel["matched_SC_median"]-old["matched_SC_median"])<1e-12
                center=reg=="northern_midlatitude" and scope=="B" and n==15 and frame=="focal_SC_original_donor"
                panel["effects"]={g:regress(t,g,(reg,scope,n,frame),old,center) for g in ("block","source")}
                for v in panel["effects"].values():
                    replay_count+=v["coefficient_replay_count"];replay_max=max(replay_max,v["max_replay_error"])
            else:assert not old["estimable"] and not gp["estimable"]
            panels.append(panel)
    assert len(panels)==32 and replay_count==288
    result=dict(status="post_result_side_and_measured_carrier_accounting_not_causal",frozen_inputs_verified=True,
      prior_common_carrier_replay=dict(points=replay_count,max_absolute_error=replay_max,support_panels=32),
      species_rare_centers_with_measured_SC_carrier=8,species_rare_centers_without_measured_SC_carrier=21,
      historical_native_point_replay=checked,original_islands=928,reference_species=2234,reference_profiles=100,
      reproductive_direct_coverage=reproductive_counts,corrected_geography_unmatched_islands=len(unmatched),
      corrected_geography_sha256=GEO_SHA,panels=panels,original_primary_changed=False,new_origin_labels=0,
      protected_identifiers_exported=False,notes="All slopes use the same original SC predictor, controls and fixed panels. Focal/donor and ordered carrier-selection terms sum exactly for observed rows, coefficients and bootstrap draws. Selection is a sampling-frame difference, not an intervention; exact center partition fixed by global measured carrier availability. No new primary, origin labels or causal claim.")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("A–B source replay and matched-carrier bridge complete; anonymous panel estimates and support only.")

def fixture():
    env.check_dp()
    # Common rows, exact coefficients and group-equal bootstrap.
    q=pd.DataFrame({"x":np.tile(np.arange(4),12),"y":np.tile(np.arange(4)*.1,12),"g":np.repeat(np.arange(12),4)})
    c=np.random.default_rng(1).multinomial(12,np.ones(12)/12,25)
    f=moments(q,["x"],["y"],"g",c)
    assert f is not None
    np.testing.assert_allclose(f[0][1,0],.1*q.x.to_numpy().std(),atol=1e-12,rtol=0)
    np.testing.assert_allclose(f[1][:,1,0],f[0][1,0],atol=1e-12,rtol=0)
    assert sc_share({"A a","A b","B a"},{"A a":"SC","A b":"SI","B a":"SC"})==.75
    assert overlap({"A a","B a"},{"B b","C a"})==1/3
    arrays={"gap_":np.full(4,.2),"original_":np.full(4,.1),"selection_":np.full(4,.1),
            "focal_original_":np.full(4,.4),"focal_genus_":np.full(4,.5),"focal_measured_":np.full(4,.7),
            "donor_original_":np.full(4,.3),"donor_matched_":np.full(4,.5),"genus_selection_":np.full(4,.1),
            "within_selection_":np.full(4,.2),"donor_selection_":np.full(4,.2)}
    verify_accounting(np.concatenate([arrays[p] for p in PREFIXES]),[p+k for p in PREFIXES for k in TERMS])

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior","prior-bridge","prior-genus","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Common-carrier arithmetic fixtures passed")
        else:
            if any(v is None for k,v in vars(a).items() if k!="test_only"):p.error("source paths required")
            run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("A–B bridge stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
