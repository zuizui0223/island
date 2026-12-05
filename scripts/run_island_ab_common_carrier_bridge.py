"""A–B common-carrier exploratory bridge; aggregate output only."""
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

def regress(q,group,label):
    # Identical panel rows and resampling draws for all nested specifications.
    G=int(q[group].nunique())
    counts=np.random.default_rng(seed(*label,group)).multinomial(G,np.full(G,1/G),DRAWS)
    out={}
    y0=["sc"]
    base=moments(q,COV,y0,group,counts)
    if base is None:out["SC_isolation"]={"estimable":False}
    else:out["SC_isolation"]=dict(estimable=True,distance=interval(base[0][1,0],base[1][:,1,0]))
    ys=[prefix+k for prefix in ("gap_","original_","selection_") for k in TERMS]
    designs=[COV,COV+["sc"],COV+["sc","genus_overlap"]]
    m=[]
    for label0,cols in zip(("distance_controls","add_SC","add_SC_and_genus_overlap"),designs):
        fit=moments(q,cols,ys,group,counts);m.append(fit)
        if fit is None:
            out[label0]={"estimable":False}
            continue
        point,draw=fit
        predictors=["log_distance_to_continent_km"]+[x for x in ("sc","genus_overlap") if x in cols]
        out[label0]=dict(estimable=True,effects={x:{y:interval(point[cols.index(x)+1,j],draw[:,cols.index(x)+1,j]) for j,y in enumerate(ys)} for x in predictors})
    if m[0] is not None:
        for k,fit in zip(("distance_change_add_SC","distance_change_add_SC_and_overlap"),m[1:]):
            if fit is not None:
                out[k]={y:interval(fit[0][1,j]-m[0][0][1,j],fit[1][:,1,j]-m[0][1][:,1,j]) for j,y in enumerate(ys)}
    return out

def med(q,cols):
    return {c:float(q[c].median()) for c in cols} if len(q) else {}

def run(a):
    for p,h in INPUTS.items():assert digest(a.root/p)==h
    assert digest(a.geo)==GEO_SHA and digest(a.prior)==PRIOR_SHA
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
                for frame in ("focal_SC_original_donor","both_SC"):
                    if frame=="both_SC" and len(dmg)<n:continue
                    dn=dd if frame=="focal_SC_original_donor" else score(ref,dm,n)
                    dn_names=donor if frame=="focal_SC_original_donor" else dm
                    rr=dict(available,frame=frame,sc=sc,genus_overlap=overlap(nm,dn_names),**{c:float(geo.at[i,c]) for c in COV})
                    rr.update(traits_to_row("gap_",obs-dn))
                    rr.update(traits_to_row("original_",orig-dd))
                    rr.update(traits_to_row("selection_",(obs-dn)-(orig-dd)))
                    records.append(rr)
    checked=env.replay(pd.DataFrame(replay),prior)
    assert checked["points"]==48
    # Support even if zero usable SC rows: this is a real coverage result.
    allq=pd.DataFrame(support_rows);rec=pd.DataFrame(records)
    panels=[]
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
            if eligible(q0) and reg in ("northern_midlatitude","tropical"):
                t=rec[(rec.region==reg)&(rec.scope==scope)&(rec.n==n)&(rec.frame==frame)].copy()
                assert support(t)==support(q0)
                panel["estimable"]=True
                panel["matched_SC_median"]=float(t.sc.median())
                panel["effects"]={g:regress(t,g,(reg,scope,n,frame)) for g in ("block","source")}
            panels.append(panel)
    result=dict(status="exploratory_same_carrier_bridge_not_causal_mediation",frozen_inputs_verified=True,
      historical_native_point_replay=checked,original_islands=928,reference_species=2234,reference_profiles=100,
      reproductive_direct_coverage=reproductive_counts,corrected_geography_unmatched_islands=len(unmatched),
      corrected_geography_sha256=GEO_SHA,panels=panels,original_primary_changed=False,new_origin_labels=0,
      protected_identifiers_exported=False,notes="Conditional group-equal OLS, fixed standardized design, cluster multinomial bootstrap. Panel eligibility not all submodels estimable. Unknown reproductive state excluded, not SI. Selection_ compares same-island response with original B. SC and overlap conditioning is not causal mediation. No directional assumption or multiplicity-controlled primary.")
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

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior","output"):p.add_argument("--"+k,type=Path)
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
