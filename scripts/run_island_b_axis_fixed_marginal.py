"""Post-result fixed-marginal and paired specificity diagnostic.
Same protected carrier rosters and fixed observed reference; aggregate only."""
from __future__ import annotations
import argparse, hashlib, json, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_axis_neighborhood import (
    AxisGeometry, allocate, AXES, MASKS, expected_coverage, test as axis_test,
    support, enough, stats, _complete_direct, _by_genus, strict_direct_928_flora, TRAITS,
)
from run_island_b_alternative_donor import regional_difference
PRIOR_SHA="4aa0f7069809f49286bc182d80971cbd012a8ab729759d46cfd3feb9ea67d22b"
TERMS=("neighbor_increment",)+tuple("shapley_"+a for a in AXES)


def product_subset_probabilities(match):
    """match[g,r,a] gives empirical genus marginal P(axis a equals ref r).
    Factorization permits synthetic centers but reference points remain fixed."""
    m=np.asarray(match,float)
    if m.ndim!=3 or m.shape[-1]!=3 or np.min(m)<-1e-12 or np.max(m)>1+1e-12:
        raise ValueError("marginal match probability out of bounds")
    m=np.clip(m,0.,1.)
    exact=m.prod(axis=2)
    diff=[(1-m[:,:,i])*m[:,:,[(i+1)%3,(i+2)%3]].prod(axis=2) for i in range(3)]
    p=np.stack([exact+sum((diff[i] for i in range(3) if mask&(1<<i)),start=np.zeros_like(exact))
                for mask in MASKS],axis=1)
    if np.min(p)<-1e-12 or np.max(p)>1+1e-12:
        raise ValueError("independent subset probability out of bounds")
    return np.clip(p,0.,1.)


class FixedMarginalGeometry(AxisGeometry):
    def __init__(self,triple):
        super().__init__(triple)
        profiles=np.array(list(self.ref.volume.profiles))
        self.match=np.stack([(profiles[:,None,i]==profiles[None,:,i]).astype(float) for i in range(3)],axis=2)
        self.full_adj=np.concatenate(list(self.mats),axis=1)

    def both_rosters(self,groups):
        ids=[np.array([self.ids[s] for s in groups[g]],int) for g in sorted(groups)]
        freq=np.stack([np.bincount(x,minlength=100)/len(x) for x in ids])
        np.testing.assert_allclose(freq.sum(axis=1),1.,atol=1e-12,rtol=0)
        obs=np.clip(1-freq@self.full_adj,0.,1.)
        marg=np.stack([freq@self.match[:,:,i] for i in range(3)],axis=2)
        p=product_subset_probabilities(marg)
        # Every reference center is distinct, so exact-match events are disjoint.
        off=1-p[:,0,:].sum(axis=1)
        if np.min(off)<-1e-12 or np.max(off)>1+1e-12:
            raise ValueError("off-reference mass outside probability bounds")
        ind=np.clip(1-p.reshape(len(groups),800),0.,1.)
        # A genus with one observed profile has a point-mass product.
        mono=(freq>0).sum(axis=1)==1
        np.testing.assert_allclose(obs[mono],ind[mono],atol=1e-12,rtol=0)
        return obs,ind,float(np.clip(off,0.,1.).mean())


def test():
    axis_test()
    # Three binary axes, a perfectly coupled genus; product preserves
    # marginals but produces all eight centers equally.
    centers=np.array(list(itertools.product((0,1),repeat=3)))
    observed=np.array([[0,0,0],[1,1,1]])
    m=(observed[:,None,:]==centers[None,:,:]).mean(axis=0)[None,:,:]
    p=product_subset_probabilities(m)
    np.testing.assert_allclose(p[0,0],1/8,atol=1e-14)
    for i in range(3):
        np.testing.assert_allclose(p[0,0,centers[:,i]==1].sum(),.5)
    for mask in MASKS:
        expected=[]
        for r in centers:
            mismatch=centers!=r
            hit=(mismatch.sum(axis=1)==0)
            for i in range(3):
                if mask&(1<<i):hit|=(mismatch.sum(axis=1)==1)&mismatch[:,i]
            expected.append(hit.mean())
        np.testing.assert_allclose(p[0,mask],expected,atol=1e-14)
    # Only the two original profiles are reference centers: product mass outside = .75.
    np.testing.assert_allclose(1-p[0,0,[0,7]].sum(),.75)
    print("Product marginals, subset probabilities, and off-reference mass checked")


def run(root,prior_path,out):
    raw=prior_path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=PRIOR_SHA:raise ValueError("prior axis digest drift")
    prior=json.loads(raw)
    if not prior["baseline_replayed"] or prior["baseline_point_estimates_checked"]!=480:
        raise ValueError("prior axis replay missing")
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
    ref=FixedMarginalGeometry(triple)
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
        lo,li,lmass=ref.both_rosters(left)
        ro,ri,rmass=ref.both_rosters(right)
        for n in (15,10):
            if min(len(left),len(right))<n:continue
            ao=ref.score(lo,n);bo=ref.score(ro,n)
            ai=ref.score(li,n);bi=ref.score(ri,n)
            row={k:f[k] for k in ("key","region","scope","block","source")}
            row.update(n=n,local_off_reference=lmass,donor_off_reference=rmass,
                       delta_off_reference=lmass-rmass)
            for (definition,rarity),x in ao.items():
                y=bo[(definition,rarity)]
                z=ai[(definition,rarity)]
                w=bi[(definition,rarity)]
                pre=f"{definition}_{rarity}_"
                # Preserve full observed replay; report observed/product/residual on
                # the four focal terms plus exact and radius1.
                for term in x:
                    row[pre+"local_"+term]=x[term]
                    row[pre+"donor_"+term]=y[term]
                    row[pre+"delta_"+term]=x[term]-y[term]
                    if term in TERMS or term in ("exact","radius1"):
                        row[pre+"ind_local_"+term]=z[term]
                        row[pre+"ind_donor_"+term]=w[term]
                        row[pre+"ind_delta_"+term]=z[term]-w[term]
                        row[pre+"res_delta_"+term]=(x[term]-y[term])-(z[term]-w[term])
                for mode in ("delta_","ind_delta_","res_delta_"):
                    p=pre+mode
                    if abs(sum(row[p+"shapley_"+a] for a in AXES)-row[p+"neighbor_increment"])>1e-12:
                        raise AssertionError("axis additivity failure")
            for definition in ("species","genera"):
                for term in TERMS:
                    for mode in ("delta_","ind_delta_","res_delta_"):
                        row[f"{definition}_rare_minus_common_{mode}{term}"]=(
                            row[f"{definition}_rare_{mode}{term}"]-
                            row[f"{definition}_common_{mode}{term}"])
                for mode in ("delta_","ind_delta_","res_delta_"):
                    row[f"{definition}_rare_{mode}form_minus_colour"]=(
                        row[f"{definition}_rare_{mode}shapley_form"]-
                        row[f"{definition}_rare_{mode}shapley_colour"])
            rows.append(row)
    data=pd.DataFrame(rows)
    checked=0
    for p in prior["panels"]:
        q=data.loc[(data.region==p["region"])&(data.scope==p["scope"])&(data.n==p["n"])]
        if support(q)!=p["support"] or enough(support(q))!=p["estimable"]:
            raise ValueError("axis cohort replay failed")
        for d in p["definitions"]:
            if not d["estimable"]:continue
            pre=f"{d['rarity_definition']}_{d['reference_bin']}_"
            for key,e in d["estimates"].items():
                for g in ("block","source"):
                    val=float(q.groupby(g)[pre+key].mean().mean())
                    if not np.isclose(val,e[g]["estimate"],atol=1e-10,rtol=0):
                        raise ValueError("observed axis replay failed")
                    checked+=1
    if checked!=2880:raise ValueError("incomplete observed replay")
    print("All 2880 prior axis estimates and original support replayed")
    panels=[]
    for p in prior["panels"]:
        region=p["region"];scope=p["scope"];n=p["n"]
        q=data.loc[(data.region==region)&(data.scope==scope)&(data.n==n)]
        entry={k:p[k] for k in ("region","scope","n","support","estimable","stricter_support")}
        entry["definitions"]=[]
        label=("fixed_marginal",region,scope,n)
        def summarize(cols):
            return {c:{g:stats(q,c,g,label) for g in ("block","source")} for c in cols}
        if p["estimable"]:
            entry["off_reference"]=summarize(("local_off_reference","donor_off_reference","delta_off_reference"))
        for b in ("species","genera"):
            for rarity in ("rare","common","rare_minus_common"):
                d=dict(rarity_definition=b,reference_bin=rarity,estimable=p["estimable"])
                if p["estimable"]:
                    pre=f"{b}_{rarity}_"
                    cols=[pre+mode+term for term in TERMS for mode in ("delta_","ind_delta_","res_delta_")]
                    if rarity!="rare_minus_common":
                        cols += [pre+mode+term for term in ("exact","radius1") for mode in ("delta_","ind_delta_","res_delta_")]
                        cols += [pre+mode+term for term in TERMS for mode in ("local_","donor_","ind_local_","ind_donor_")]
                    d["estimates"]={c[len(pre):]:v for c,v in summarize(cols).items()}
                entry["definitions"].append(d)
        panels.append(entry)
    regional=[]
    for n in (15,10):
        q=data.loc[(data.n==n)&(data.scope=="all_recorded")&data.region.isin(("tropical","northern_midlatitude"))]
        for b in ("species","genera"):
            cols=[f"{b}_rare_{mode}{term}" for term in (*TERMS,"form_minus_colour")
                  for mode in ("delta_","ind_delta_","res_delta_")]
            cols += [f"{b}_rare_minus_common_{mode}{term}" for term in TERMS
                     for mode in ("delta_","ind_delta_","res_delta_")]
            regional.append(dict(n=n,rarity_definition=b,
                estimates={c[len(b)+1:]:{g:regional_difference(q,c,g,("fixed_marginal",n,b))
                                         for g in ("block","source")} for c in cols}))
    result=dict(status="post_result_paired_axis_fixed_marginal_not_primary",
                baseline_replayed=True,baseline_point_estimates_checked=checked,baseline_sha256=PRIOR_SHA,
                source_artifact_id=10058653212,baseline_aggregate_id=15575882646,
                original_island_eligible=928,original_species=2234,original_profiles=100,
                exact_raw_coverage=True,all_subsets=8,axis_names=list(AXES),
                within_genus_marginal_product=True,synthetic_centers_null_only=True,
                no_causal_or_evolutionary_inference=True,primary_gate_unchanged=True,
                wcvp_unavailable=True,panels=panels,regional=regional)
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","work_species","genus","family","spatial_block","source_signature","longitude","latitude")):
        raise ValueError("protected key exported")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(txt+"\n")
    print("Paired axis specificity and exact marginal-product diagnostics completed")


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
        raise SystemExit("Protected fixed-marginal diagnostic stopped: "+type(exc).__name__) from None
