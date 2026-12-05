"""Post-result SC genus-composition and coherent label-exchange audit. Aggregate only."""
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
PERM=999
BRIDGE_SHA="fd6c51384836f3a4aad0705c48767571a7c36d98c5ed3a31a16cbe2681959cc8"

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


def state_null(states):
    names=sorted(states)
    obs=np.array([float(states[s]=="SC") for s in names])
    idx={s:i for i,s in enumerate(names)}
    groups=[np.array([idx[s] for s in v],int) for v in env.groups(names).values()]
    p=np.empty(len(names))
    perm=np.zeros((len(names),PERM))
    rng=np.random.default_rng(seed("coherent_genus_exchange"))
    for g in groups:
        k=int(obs[g].sum())
        p[g]=k/len(g)
        if k==len(g):perm[g]=1
        elif k:
            ids=np.argsort(rng.random((len(g),PERM)),axis=0)[:k]
            perm[g[ids],np.broadcast_to(np.arange(PERM),ids.shape)]=1
        assert (perm[g].sum(axis=0)==k).all()
    return names,obs,p,perm,groups,idx

def roster_weights(names,idx):
    g=env.groups(names)
    w=np.zeros(len(idx))
    for species in g.values():
        w[[idx[s] for s in species]]=1/(len(g)*len(species))
    assert abs(w.sum()-1)<1e-12
    return w

def profile_coverage(ref,names,n):
    g=env.groups(names)
    f=np.stack([np.bincount([ref.ids[s] for s in g[k]],minlength=100)/len(g[k]) for k in sorted(g)])
    return env.ec(np.clip(1-f@ref.adj,0,1),n).reshape(2,100)

def holm(ps):
    keys=sorted(ps,key=lambda k:(ps[k],k));out={};prev=0.
    for i,k in enumerate(keys):
        prev=max(prev,min(1.,(len(keys)-i)*ps[k]));out[k]=prev
    return out

def direct_species(ref,names,obs,p,perm,groups):
    ids=np.array([ref.ids[s] for s in names])
    features=np.stack([v for b in ("species","genera") for v in (
        ref.rare[b][ids].astype(float),
        (ref.adj[ids,100:][:,ref.rare[b]]-ref.adj[ids,:100][:,ref.rare[b]]).mean(axis=1))],axis=1)
    mixed=[g for g in groups if 0<obs[g].sum()<len(g)]
    result={"all_measured_genera":len(groups),"dual_state_genera":len(mixed),
            "dual_state_species":sum(map(len,mixed)),"estimable":len(mixed)>=10,
            "exact_metric":"single-species rare-profile membership indicator",
            "neighbor_metric":"single-species one-mismatch-only coverage of fixed rare centers"}
    if len(mixed)<10:return result
    rows=[];co=np.zeros_like(features);constant=np.zeros(4)
    for g in mixed:
        k=int(obs[g].sum());l=len(g)-k
        rows.append(features[g][obs[g]==1].mean(axis=0)-features[g][obs[g]==0].mean(axis=0))
        co[g]=features[g]*(1/k+1/l)/len(mixed)
        constant-=features[g].sum(axis=0)/(l*len(mixed))
    a=np.stack(rows);v=a.mean(axis=0)
    np.testing.assert_allclose(obs@co+constant,v,atol=1e-12,rtol=0)
    sim=perm.T@co+constant
    counts=np.random.default_rng(seed("dual_genus_boot")).multinomial(len(mixed),np.full(len(mixed),1/len(mixed)),DRAWS)
    boot=counts@a/len(mixed)
    raw={t:float((1+(np.abs(sim[:,j])>=abs(v[j])-1e-12).sum())/(PERM+1)) for j,t in enumerate(TERMS)}
    adj=holm(raw)
    result["effects"]={t:dict(interval(v[j],boot[:,j]),permutation_p=raw[t],holm_p=adj[t]) for j,t in enumerate(TERMS)}
    return result

def residual(M,k):
    return M[k:,k:]-M[k:,:k]@np.linalg.solve(M[:k,:k],M[:k,k:])

def decomposition_from_moment(M,k):
    r=residual(M,k)
    if r[0,0]<=1e-12:raise ValueError("constant residual SC")
    a=r[:3,3:]/r[0,0]
    np.testing.assert_allclose(a[0],a[1]+a[2],atol=1e-10,rtol=0)
    return a

def decompose(q,group,label,W,obs,p,perm,old,profile=False):
    Ycols=[prefix+k for prefix in ("gap_","original_","selection_") for k in TERMS]
    Y=q[Ycols].to_numpy(float)
    X=q[COV].to_numpy(float);X=np.c_[np.ones(len(q)),(X-X.mean(axis=0))/X.std(axis=0)]
    k=X.shape[1]
    observed=W@obs;expect=W@p;dev=W@(obs-p)
    np.testing.assert_allclose(observed,q.sc.to_numpy(float),atol=1e-12,rtol=0)
    np.testing.assert_allclose(observed,expect+dev,atol=1e-12,rtol=0)
    sd=observed.std()
    assert sd>1e-12
    Z=np.c_[X,(observed-observed.mean())/sd,(expect-expect.mean())/sd,(dev-dev.mean())/sd,Y]
    labs=sorted(q[group].unique());ids=[np.flatnonzero(q[group].to_numpy()==g) for g in labs]
    G=len(ids)
    w=np.zeros(len(q))
    for z in ids:w[z]=1/(G*len(z))
    A=np.stack([Z[z].T@Z[z]/len(z) for z in ids]);M=A.sum(axis=0)/G
    v=decomposition_from_moment(M,k)
    prior=old["effects"][group]["add_SC"]["effects"]["sc"]
    errors=[abs(v[0,j]-prior[y]["estimate"]) for j,y in enumerate(Ycols)]
    assert max(errors)<1e-9
    counts=np.random.default_rng(seed(*label,group)).multinomial(G,np.full(G,1/G),DRAWS)
    mats=np.einsum("bg,gij->bij",counts,A)/G
    boots=np.full((DRAWS,3,4),np.nan)
    for j,m in enumerate(mats):
        if np.linalg.matrix_rank(m[:k,:k])==k and np.linalg.cond(m[:k,:k])<=1e10:
            r=residual(m,k)
            if r[0,0]>1e-12:boots[j]=decomposition_from_moment(m,k)[:,:4]
    out={"coefficient_replay_count":len(errors),"max_replay_error":max(errors),
        "decomposition":{term:{name:interval(v[i,j],boots[:,i,j]) for i,name in enumerate(("total","genus_expected","within_genus_deviation"))} for j,term in enumerate(TERMS)}}
    # Fixed roster and fixed covariates. The coherent null varies a species's label
    # globally, not independently for every island or for each occurrence.
    U=np.c_[X,(expect-expect.mean())/sd]
    root=np.sqrt(w)[:,None]
    yp=Y[:,:4]
    coef,_,rank,_=np.linalg.lstsq(U*root,yp*root,rcond=None)
    yr=yp-U@coef
    ur=dev/sd-U@np.linalg.lstsq(U*root,(dev/sd)*root[:,0],rcond=None)[0]
    var=float(np.dot(w,ur*ur))
    if rank==U.shape[1] and var>1e-12:
        C=W.T@(yr*w[:,None])/sd
        stat=(obs-p)@C
        null=(perm-p[:,None]).T@C
        np.testing.assert_allclose(stat,(yr*ur[:,None]*w[:,None]).sum(axis=0),atol=1e-10,rtol=0)
        out["conditional_exchange"]={"estimable":True,"within_partial_variance":var,"effects":{
           term:{"partial_covariance":float(stat[j]),"within_partial_slope":float(stat[j]/var),
                 "permutation_p":float((1+(np.abs(null[:,j])>=abs(stat[j])-1e-12).sum())/(PERM+1)),
                 "null_95_range":np.quantile(null[:,j],[.025,.975]).tolist()} for j,term in enumerate(TERMS)}}
    else:out["conditional_exchange"]={"estimable":False}
    if profile:
        ys=np.stack(q.profile_exact.to_numpy())/29
        # Coefficients on the same standardized observed-SC predictor, all 29
        # rare centers enter; no profile labels or profile-wise estimates leave CI.
        D=np.c_[X,(observed-observed.mean())/sd]
        b=np.linalg.lstsq(D*root,ys*root,rcond=None)[0][-1]
        np.testing.assert_allclose(b.sum(),v[0,0],atol=1e-10,rtol=0)
        order=np.argsort(-np.abs(b));den=float(np.abs(b).sum())
        out["rare_exact_concentration"]={"centers":29,"centers_with_nonzero_absolute_coefficient":int((np.abs(b)>1e-12).sum()),
            "negative_coefficients":int((b< -1e-12).sum()),"positive_coefficients":int((b>1e-12).sum()),
            "sum_coefficient":float(b.sum()),"largest_absolute_fraction":float(abs(b[order[0]])/den) if den else None,
            "three_largest_absolute_fraction":float(np.abs(b[order[:3]]).sum()/den) if den else None,
            "remaining_sum_after_largest":float(b[order[1:]].sum()),
            "remaining_sum_after_three_largest":float(b[order[3:]].sum())}
    return out

def run(a):
    for p,h in INPUTS.items():assert digest(a.root/p)==h
    assert digest(a.geo)==GEO_SHA and digest(a.prior)==PRIOR_SHA and digest(a.prior_bridge)==BRIDGE_SHA
    previous=json.loads(a.prior_bridge.read_text())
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
    names_sc,obs,p,perm,groups_sc,ix=state_null(states)
    assert len(names_sc)==759
    direct=direct_species(ref,names_sc,obs,p,perm,groups_sc)
    carrier_ids=np.array([ref.ids[s] for s in names_sc])
    center_counts={b:{'rare_centers':int(mask.sum()),'centers_with_any_measured_carrier':int((np.bincount(carrier_ids,minlength=100)[mask]>0).sum()),'centers_with_SC_carrier':int((np.bincount(carrier_ids[obs==1],minlength=100)[mask]>0).sum()),'centers_with_SI_carrier':int((np.bincount(carrier_ids[obs==0],minlength=100)[mask]>0).sum())} for b,mask in ref.rare.items()}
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
    records=[];replay=[];support_rows=[];weights=[]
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
                sc=sc_share(nm,states);local_coverage=score(ref,nm,n)
                for frame in ("focal_SC_original_donor","both_SC"):
                    if frame=="both_SC" and len(dmg)<n:continue
                    dn=dd if frame=="focal_SC_original_donor" else score(ref,dm,n)
                    dn_names=donor if frame=="focal_SC_original_donor" else dm
                    rr=dict(available,frame=frame,sc=sc,genus_overlap=overlap(nm,dn_names),**{c:float(geo.at[i,c]) for c in COV})
                    rr.update(traits_to_row("gap_",local_coverage-dn))
                    rr.update(traits_to_row("original_",orig-dd))
                    rr.update(traits_to_row("selection_",(local_coverage-dn)-(orig-dd)))
                    rr["w_index"]=len(weights);weights.append(roster_weights(nm,ix))
                    if reg=="northern_midlatitude" and scope=="B" and n==15 and frame=="focal_SC_original_donor":
                        rr["profile_exact"]=(profile_coverage(ref,nm,n)[0]-profile_coverage(ref,donor,n)[0])[ref.rare["species"]]
                    records.append(rr)
    checked=env.replay(pd.DataFrame(replay),prior)
    assert checked["points"]==48
    # Support even if zero usable SC rows: this is a real coverage result.
    allq=pd.DataFrame(support_rows);rec=pd.DataFrame(records)
    panels=[];W=np.stack(weights);oldpanels={(x["region"],x["scope"],x["n"],x["frame"]):x for x in previous["panels"]};replay_count=0;replay_max=0.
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
            old=oldpanels[reg,scope,n,frame]
            assert panel["original_support"]==old["original_support"] and panel["matched_support"]==old["matched_support"]
            if eligible(q0) and reg in ("northern_midlatitude","tropical"):
                t=rec[(rec.region==reg)&(rec.scope==scope)&(rec.n==n)&(rec.frame==frame)].copy()
                assert support(t)==support(q0)
                panel["estimable"]=True
                panel["matched_SC_median"]=float(t.sc.median())
                assert old["estimable"] and abs(panel["matched_SC_median"]-old["matched_SC_median"])<1e-12
                selected_W=W[t.w_index.to_numpy(int)]
                profile=reg=="northern_midlatitude" and scope=="B" and n==15 and frame=="focal_SC_original_donor"
                panel["effects"]={g:decompose(t,g,(reg,scope,n,frame),selected_W,obs,p,perm,old,profile) for g in ("block","source")}
                for v in panel["effects"].values():
                    replay_count+=v["coefficient_replay_count"];replay_max=max(replay_max,v["max_replay_error"])
                raw={k:max(panel["effects"][g]["conditional_exchange"]["effects"][k]["permutation_p"] if panel["effects"][g]["conditional_exchange"]["estimable"] else 1. for g in ("block","source")) for k in TERMS}
                panel["conditional_exchange_max_p"]=raw
                panel["conditional_exchange_holm"]=holm(raw)
            else:assert not old["estimable"]
            panels.append(panel)
    assert len(panels)==32 and replay_count==288
    result=dict(status="post_result_sc_genus_decomposition_not_causal",frozen_inputs_verified=True,
      prior_common_carrier_replay=dict(points=replay_count,max_absolute_error=replay_max,support_panels=32),
      direct_genus_paired_species=direct,rare_center_measured_carrier_counts=center_counts,
      coherent_permutations=PERM,
      historical_native_point_replay=checked,original_islands=928,reference_species=2234,reference_profiles=100,
      reproductive_direct_coverage=reproductive_counts,corrected_geography_unmatched_islands=len(unmatched),
      corrected_geography_sha256=GEO_SHA,panels=panels,original_primary_changed=False,new_origin_labels=0,
      protected_identifiers_exported=False,notes="Exact coefficient accounting on original standardized SC denominator. Genus expectation from global measured reference; residual includes local composition within genera. Conditional coherent exchange holds genus SC counts, taxon incidence and floral traits fixed. Post-result null, not causal mediation or prospective primary.")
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
    names,obs,p,perm,g,ix=state_null({"A a":"SC","A b":"SI","B a":"SC","C a":"SI"})
    assert np.all(perm[g[0]].sum(axis=0)==1) and np.allclose(p,[.5,.5,1,0])
    np.testing.assert_allclose(roster_weights({"A a","A b","B a"},ix)@obs,.75)
    rng=np.random.default_rng(1);x=rng.normal(size=(80,2));y=x[:,0]-2*x[:,1];z=np.c_[np.ones(80),x.sum(1),x,y];a=decomposition_from_moment(z.T@z/80,1);np.testing.assert_allclose(a[0],a[1]+a[2],atol=1e-12)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior","prior-bridge","output"):p.add_argument("--"+k,type=Path)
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
