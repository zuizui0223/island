"""Target-led atomic SC/SI acquisition: shared-species support MILP.

This is an optimistic availability calculation, not label adjudication or an
effect fit. The only public output is aggregate JSON. A local owner-only queue
may be created explicitly outside CI using the same authenticated inputs.
"""
import argparse, hashlib, itertools, json, math, os, traceback
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix
from run_island_b_native_status_budget import INPUTS, TRAITS, load
import run_island_b_native_n15_selection_envelope as env
import run_island_b_atomic_sc_recovery as audit
from run_island_ab_common_carrier_bridge import GEO_SHA, COV
ATOMIC_SHA="045efb250ac8f542c4dd191514a489ab5f7e12615aa7dfa444cdface4a006fe1"
PRIMARY_SHA="c9a688421dd897feaa831167273e1e9084c85bdec625126f7f243c09cb98d2ca"
GATE=(30,10,10)

def support(rows):
    return dict(islands=len(rows),blocks=len({r["block"] for r in rows}),
                sources=len({r["source"] for r in rows}))
def passes(s,gate=GATE):
    return all(s[k]>=v for k,v in zip(("islands","blocks","sources"),gate))
def measured_genera(roster,known):
    return set(env.groups(roster&known))
def qualifying(rows,known,n,both):
    return [r for r in rows if len(measured_genera(r["focal"],known))>=n
            and (not both or len(measured_genera(r["donor"],known))>=n)]
def opportunity(rows,old,missing,n,both):
    # Each distinct candidate set corresponds to the availability of one
    # previously unrepresented genus. Sharing identical sets is exact.
    out=[]
    for r in rows:
        z=dict(r);sides=[]
        for side in (("focal","donor") if both else ("focal",)):
            roster=r[side];present=measured_genera(roster,old)
            deficit=max(0,n-len(present))
            g=env.groups(roster&missing)
            options=sorted({tuple(sorted(v)) for k,v in g.items() if k not in present}) if deficit else []
            sides.append((deficit,options))
        z["sides"]=sides;out.append(z)
    return out

class Model:
    def __init__(self):
        self.n=0;self.i=[];self.j=[];self.v=[];self.lo=[];self.hi=[]
    def var(self):
        self.n+=1;return self.n-1
    def row(self,d,lo=-np.inf,hi=np.inf):
        for k,v in d.items():
            if v:self.i.append(len(self.lo));self.j.append(k);self.v.append(v)
        self.lo.append(lo);self.hi.append(hi)
    def fit(self,obj,limit=35):
        a=coo_matrix((self.v,(self.i,self.j)),shape=(len(self.lo),self.n)).tocsc()
        c=np.zeros(self.n)
        for j,v in obj.items():c[j]=v
        return milp(c,integrality=np.ones(self.n),bounds=Bounds(np.zeros(self.n),np.ones(self.n)),
                    constraints=LinearConstraint(a,np.array(self.lo),np.array(self.hi)),
                    options=dict(mip_rel_gap=0.,time_limit=limit))

def solve(rows,old,missing,n,both,rare_sets=None,gate=GATE,limit=35):
    current=qualifying(rows,old,n,both)
    maximum=qualifying(rows,old|missing,n,both)
    result=dict(n=n,frame="both_SC" if both else "focal_SC_original_donor",
                original=support(rows),current=support(current),
                all_missing_hypothetical=support(maximum))
    if not passes(support(maximum),gate):
        result.update(status="infeasible_even_if_all_missing_measured",minimum_certified=False)
        return result,None
    opt=opportunity(maximum,old,missing,n,both)
    sets=sorted({g for r in opt for _,options in r["sides"] for g in options})
    candidates=sorted({s for g in sets for s in g})
    m=Model();x={s:m.var() for s in candidates}
    y={g:m.var() for g in sets}
    z=[m.var() for r in opt]
    blocks={b:m.var() for b in sorted({r["block"] for r in opt})}
    sources={b:m.var() for b in sorted({r["source"] for r in opt})}
    for g,j in y.items():
        m.row({j:1,**{x[s]:-1 for s in g}},hi=0)
    for r,j in zip(opt,z):
        for deficit,options in r["sides"]:
            if deficit:m.row({**{y[g]:1 for g in options},j:-deficit},lo=0)
    m.row({j:1 for j in z},lo=gate[0])
    for key,groups,gmin in (("block",blocks,gate[1]),("source",sources,gate[2])):
        for g,j in groups.items():
            m.row({j:1,**{k:-1 for k,r in zip(z,opt) if r[key]==g}},hi=0)
        m.row({j:1 for j in groups.values()},lo=gmin)
    costs={j:1 for j in x.values()}
    fit=m.fit(costs,limit)
    result.update(optimization_candidates=len(candidates),genus_availability_sets=len(sets),
                  optimization_variables=m.n,optimization_constraints=len(m.lo),
                  solver_status=int(fit.status))
    if fit.x is None:
        result.update(status="no_solver_plan",minimum_certified=False)
        return result,None
    def selected(f):
        assert np.max(np.abs(f.x-np.round(f.x)))<1e-5
        names={s for s,j in x.items() if f.x[j]>.5}
        q=qualifying(rows,old|names,n,both)
        assert passes(support(q),gate)
        assert names<=missing
        for r,j in zip(opt,z):
            if f.x[j]>.5:assert any(a["key"]==r["key"] for a in q)
        return names,q
    names,q=selected(fit);upper=len(names)
    dual=getattr(fit,"mip_dual_bound",None)
    certified=fit.status==0
    lower=upper if certified else (max(0,int(math.ceil(float(dual)-1e-7))) if dual is not None and np.isfinite(dual) else None)
    assert lower is None or lower<=upper
    if certified:assert abs(fit.fun-upper)<1e-5
    result.update(status="minimum_certified" if certified else "feasible_plan_not_certified",
        minimum_certified=certified,minimum_successful_species=upper if certified else None,
        lower_bound=lower,verified_feasible_upper_bound=upper)
    if rare_sets is not None and certified:
        # Secondary objective: number of additional species-defined rare centers
        # with a measured carrier, without spending another species.
        m.row(costs,lo=upper,hi=upper)
        rr=[]
        for g in rare_sets:
            valid=sorted(g&set(x))
            if valid:
                j=m.var();rr.append(j)
                m.row({j:1,**{x[s]:-1 for s in valid}},hi=0)
        if rr:
            rfit=m.fit({j:-1 for j in rr},limit)
            if rfit.x is not None:
                new,q2=selected(rfit);assert len(new)==upper
                if sum(bool(g&new) for g in rare_sets)>=sum(bool(g&names) for g in rare_sets):
                    names,q=new,q2
            result["secondary_rare_center_optimum_certified"]=rfit.status==0
            result["secondary_new_species_rare_centers"]=sum(bool(g&names) for g in rare_sets)
    result["plan_support"]=support(q)
    result["newly_qualified_islands"]=len({r["key"] for r in q}-{r["key"] for r in current})
    result["plan_species"]=len(names)
    result["plan_distinct_genera"]=len(env.groups(names))
    result["plan_focal_new_genus_opportunities"]=sum(
        len(measured_genera(r["focal"],old|names)-measured_genera(r["focal"],old)) for r in q)
    result["plan_donor_new_genus_opportunities"]=sum(
        len(measured_genera(r["donor"],old|names)-measured_genera(r["donor"],old)) for r in q)
    # Aggregate multiplicity only; no keys, names or per-species rows.
    mult=[]
    for s in names:
        g=env.genus(s)
        mult.append(sum(s in r["focal"] and g not in measured_genera(r["focal"],old) for r in q))
    result["plan_species_useful_on_multiple_focal_islands"]=sum(v>=2 for v in mult)
    result["max_focal_islands_one_selected_species"]=max(mult,default=0)
    return result,(names,q)

def private_queue(path,plans,ref,old,missing):
    if os.environ.get("CI") or os.environ.get("GITHUB_ACTIONS"):
        raise ValueError("private output forbidden in CI")
    path=path.resolve()
    # Require an existing owner-only parent; never use a tracked checkout.
    if not path.parent.is_dir() or path.exists() or (path.parent.stat().st_mode&0o077):
        raise ValueError("private parent must exist, mode 0700, new destination only")
    if any((p/".git").exists() for p in (path.parent,*path.parents)):
        raise ValueError("private queue must be outside git worktrees")
    path.mkdir(mode=0o700)
    manifest=[]
    for tag,(names,q) in plans.items():
        rows=[]
        for s in sorted(names):
            g=env.genus(s)
            rows.append(dict(species=s,genus=g,selected_focal_islands_helped=sum(
                  s in r["focal"] and g not in measured_genera(r["focal"],old) for r in q),
                selected_donor_islands_helped=sum(s in r["donor"] and g not in measured_genera(r["donor"],old) for r in q),
                species_defined_rare_profile=bool(ref.rare["species"][ref.ids[s]]),
                genus_defined_rare_profile=bool(ref.rare["genera"][ref.ids[s]]),
                state="",original_reference="",method="",opposing_evidence="",decision="unreviewed"))
        rows.sort(key=lambda r:(-r["selected_focal_islands_helped"],-r["selected_donor_islands_helped"],r["species"]))
        filename=tag+".csv";p=path/filename
        with os.fdopen(os.open(p,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600),"w",encoding="utf8") as f:
            pd.DataFrame(rows).to_csv(f,index=False)
        manifest.append(dict(file=filename,rows=len(rows),sha256=audit.digest(p)))
    with os.fdopen(os.open(path/"MANIFEST.json",os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600),"w",encoding="utf8") as f:
        json.dump(dict(status="private_hypothetical_target_queue_not_adjudicated",files=manifest),f,indent=2)

def run(a):
    for p,h in INPUTS.items():assert audit.digest(a.root/p)==h
    for p,h in ((a.geo,GEO_SHA),(a.prior_bridge,audit.BRIDGE_SHA),(a.prior_atomic,ATOMIC_SHA),(a.prior_primary,PRIMARY_SHA)):
        assert audit.digest(p)==h
    prior=json.loads(a.prior_bridge.read_text())
    atomic=json.loads(a.prior_atomic.read_text());primary=json.loads(a.prior_primary.read_text())
    assert atomic["adopted_traits"]==primary["adopted_traits"]==0 and atomic["conservative_single_state_review_leads"]==23
    d,f=load(a.root);assert len(d)==928 and len(f)==81635
    led=pd.read_csv(a.root/next(iter(INPUTS)),dtype=str)
    strict=led[led.evidence_scope.eq("species_direct")&led.evidence_quality.isin(["high","medium"])&led.normalized_value.notna()&~led.normalized_value.astype(str).str.contains("|",regex=False)]
    t=strict[strict.trait_name.isin(TRAITS)]
    assert not t.duplicated(["accepted_species","trait_name"]).any()
    tr=t.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    ref=env.Ref(tr);universe=set(tr.index)
    sc=strict[strict.accepted_species.isin(universe)&strict.trait_name.eq("self_incompatibility")&strict.normalized_value.isin(audit.STATES)]
    assert not sc.duplicated("accepted_species").any()
    old=set(sc.accepted_species);assert len(old)==759
    raw=led[led.accepted_species.isin(universe)&led.trait_name.eq("self_incompatibility")]
    other=set(raw.loc[audit.nonempty(raw.normalized_value),"accepted_species"])-old
    missing=universe-old-other
    assert len(other)==12 and len(missing)==1463
    base=audit.coverage_frames(a,f,ref,old,old|missing,prior)
    pmap={(r["region"],r["scope"],r["n"],r["frame"]):r for r in base}
    geo=pd.read_csv(a.geo,usecols=["island_id","analysis_regime","spatial_block",*COV]).set_index("island_id")
    s=pd.read_csv(a.root/list(INPUTS)[3],usecols=["island_id","source_mode","source_rank","entity_ID"])
    s=s[s.island_id.isin(f.island_id)&s.source_mode.eq("geo_k5")&s.source_rank.between(1,5)]
    donors=s.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    m=pd.read_csv(a.root/list(INPUTS)[4],usecols=["entity_ID","work_species"])
    gift=m[m.work_species.isin(universe)].groupby("entity_ID").work_species.agg(set).to_dict()
    all_rows=[]
    for i,q in f.groupby("island_id",sort=True):
        if i not in geo.index or geo.at[i,"analysis_regime"]!="tropical" or not np.isfinite(geo.loc[i,COV].to_numpy(float)).all():continue
        names=set(q.accepted_species);nat=set(q.loc[q.origin_status.eq("native"),"accepted_species"])
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        dn=set().union(*(gift.get(k,set()) for k in ds))-names
        all_rows.append(dict(key=i,focal=nat,donor=dn,block=str(geo.at[i,"spatial_block"]),source=int(ds[0])))
    oldcent=audit.center_count(ref,old)
    rare_sets=[{s for s in missing if ref.ids[s]==i} for i in np.flatnonzero(ref.rare["species"])
               if not any(ref.ids[s]==i for s in old)]
    assert len(rare_sets)==21
    panels=[];plans={}
    for n in (10,15):
        rows=[r for r in all_rows if min(len(env.groups(r["focal"])),len(env.groups(r["donor"])))>=n]
        for both in (False,True):
            z,plan=solve(rows,old,missing,n,both,rare_sets if n==15 and not both else None)
            prior_panel=pmap[("tropical","N",n,z["frame"])]
            # Original support includes any geographical exclusions; current
            # and all-missing supports must be exact on the corrected frame.
            z["original_before_geography_gate"]=prior_panel["original"]
            assert z["current"]==prior_panel["current"] and z["all_missing_hypothetical"]==prior_panel["hypothetical"]
            if plan is not None:
                names,q=plan
                z["plan_rare_centers"]=audit.center_count(ref,old|names)
                tag=str(n)+("_both" if both else "_focal")
                plans[tag]=plan
            panels.append(z)
    if a.private_dir is not None:private_queue(a.private_dir,plans,ref,old,missing)
    out=dict(status="target_led_acquisition_feasibility_no_labels_adopted",reference_species=2234,measured=759,
        excluded_nonblank=12,missing=1463,prior_support_panels_replayed=32,prior_review_leads_not_rejoined=23,
        current_rare_centers=oldcent,panels=panels,adopted_traits=0,origin_changes=0,new_effect_fits=0,
        private_queue_generated_locally=a.private_dir is not None,protected_identifiers_exported=False,
        limits="Successful species determinations assumed possible; not evidence they can be found. Objective counts unique global species, not papers, observations or island records. Fixed documented-native labels, not true native flora. Prior 23 unadopted leads not subtracted. Support thresholds only, no statistical power or mechanistic claim.")
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("Target-led unique-species support planning complete; no identities or trait labels exported.")

def fixture():
    # Shared species A a qualifies both islands; individual acquisition
    # counts must not be added. Force independent block/source coverage.
    rows=[dict(key=1,focal={"A a","B a"},donor={"X a"},block="b1",source=1),
          dict(key=2,focal={"A a","C a"},donor={"X a"},block="b2",source=2)]
    old={"B a","C a","X a"};missing={"A a"}
    z,p=solve(rows,old,missing,2,False,gate=(2,2,2),limit=5)
    assert z["minimum_certified"] and z["minimum_successful_species"]==1 and p[0]==missing
    z,p=solve(rows,old,missing,2,True,gate=(2,2,2),limit=5)
    assert z["status"]=="infeasible_even_if_all_missing_measured" and p is None
    # Secondary rare objective chooses a rare alternative at fixed cost.
    rows=[dict(key=1,focal={"A a","A b","B a"},donor={"X a"},block="b",source=1)]
    z,p=solve(rows,old,{"A a","A b"},2,False,rare_sets=[{"A b"}],gate=(1,1,1),limit=5)
    assert z["minimum_successful_species"]==1 and p[0]=={"A b"}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","geo","prior-bridge","prior-atomic","prior-primary","output","private-dir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if a.test_only:print("Shared-species, support-group and secondary objective fixtures passed")
        else:
            if a.private_dir is not None and (os.environ.get("CI") or os.environ.get("GITHUB_ACTIONS")):raise ValueError("private output forbidden in CI")
            run(a)
    except Exception as e:
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Target acquisition stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
