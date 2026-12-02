"""Post-result diagnostic, not a replacement for the frozen Island-B primary.
Separate shared-genus sampling-frame changes on each roster and isolate
five-versus-eight draw size from selection of common-support islands.
Run only against the original source artifact in island.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from fd.discrete_functional_volume import TRAITS
from fd.genus_richness_rare_volume import _by_genus, _one_score, OUTCOMES
from fd.rare_profile_decomposition import RarityReference, _seedstr
from island_v2.fd_globi_macro_928_locality_v09 import strict_direct_928_flora
from run_fd_genus_richness_rare_volume import _complete_direct
from run_island_b_same_k_identity import counts, sufficient, PRIMARY, REGIONS, BOOT

SEED=2026120202
DRAWS=1000
OLD_HASH="d030ef6bfcb3a59cf8ea9965138803a01eb2dd4abe6626a90eb289a3956b0f06"
METRICS=(PRIMARY,"rare_minus_common","speciesfreq_k_residual_rare_minus_common")
SCOPES=("all_recorded","source_native")
# columns for the four marginal expected scores:
# [island full, donor full, island intersection, donor intersection]


def select(frame, keys, n, rng):
    idx=rng.choice(len(keys),size=n,replace=False)
    return [frame[keys[int(j)]][int(rng.integers(len(frame[keys[int(j)]])))] for j in idx]


def sample_scores(left,right,score,label,draws=DRAWS):
    shared=tuple(sorted(set(left)&set(right)))
    if len(shared)<5 or set(x for v in left.values() for x in v)&set(x for v in right.values() for x in v):
        raise ValueError("invalid source-disjoint matched cohort")
    size=8 if len(shared)>=8 else 5
    sizes=(5,8) if size==8 else (5,)
    la,lb=tuple(sorted(left)),tuple(sorted(right))
    rng=np.random.default_rng(_seedstr(SEED,*label))
    totals={n:np.zeros((2,4,len(METRICS))) for n in sizes}
    for j in range(draws):
        # Ordered sample of up to eight: first five is a uniform nested draw.
        a=select(left,la,size,rng)
        b=select(right,lb,size,rng)
        chosen=[shared[int(i)] for i in rng.choice(len(shared),size=size,replace=False)]
        c=[left[g][int(rng.integers(len(left[g])))] for g in chosen]
        d=[right[g][int(rng.integers(len(right[g])))] for g in chosen]
        for n in sizes:
            for k,ls in enumerate((a,b,c,d)):
                totals[n][int(j>=draws//2),k]+=score(ls[:n])
    return {n:arr/(draws//2) for n,arr in totals.items()}


def components(x):
    # Signed donor component subtracts the change in mainland score.
    u=x[0]-x[1]
    m=x[2]-x[3]
    target=x[2]-x[0]
    donor=x[1]-x[3]
    if not np.allclose(m-u,target+donor,atol=1e-12):
        raise AssertionError("side accounting failed")
    return {"U":u,"M":m,"change":m-u,"island_component":target,"donor_component":donor}


def paired_group_summary(q, group, cols, seed):
    """Joint cluster resampling of all columns on the same roster."""
    a=q.groupby(group,sort=True)[cols].mean().to_numpy(float)
    if len(a)<10 or not np.isfinite(a).all():
        raise ValueError("insufficient cluster support")
    rng=np.random.default_rng(seed)
    boot=a[rng.integers(0,len(a),(BOOT,len(a)))].mean(axis=1)
    obs=a.mean(axis=0)
    return {c:{"estimate":float(obs[j]),"interval":np.quantile(boot[:,j],[.025,.975]).tolist()} for j,c in enumerate(cols)}


def split_group_summary(q,group,seed):
    # q is the C5 parent. Use the same resampled clusters for C5 and C8.
    # Cluster means of the selected subset are conditional on having C8 islands.
    full=q.groupby(group,sort=True)["d5"].mean()
    subset=q.loc[q.c8].groupby(group,sort=True)[["d5","d8"]].mean().reindex(full.index)
    if len(full)<10 or subset.d8.notna().sum()<10:
        raise ValueError("insufficient nested cluster support")
    a=np.column_stack((full.to_numpy(),subset.d5.to_numpy(),subset.d8.to_numpy()))
    def partition(x):
        selection=x[...,1]-x[...,0]
        size=x[...,2]-x[...,1]
        total=x[...,2]-x[...,0]
        if not np.allclose(selection+size,total,atol=1e-12):
            raise AssertionError("nested decomposition failed")
        return np.stack((x[...,0],x[...,1],x[...,2],selection,size,total),axis=-1)
    obs=partition(np.nanmean(a,axis=0))
    rng=np.random.default_rng(seed)
    sample=a[rng.integers(0,len(a),(BOOT,len(a)))]
    valid=np.isfinite(sample[:,:,2]).any(axis=1)
    if valid.sum()!=BOOT:
        raise ValueError("empty selected cohort in a bootstrap draw")
    boot=partition(np.nanmean(sample,axis=1))
    labels=("d5_c5","d5_c8","d8_c8","selection_component","draw_size_component","total_change")
    return {k:{"estimate":float(obs[j]),"interval":np.quantile(boot[:,j],[.025,.975]).tolist()} for j,k in enumerate(labels)}


def self_test():
    left={f"G{i}":(f"G{i} a",) for i in range(8)}
    right={f"G{i}":(f"G{i} b",) for i in range(8)}
    right["X"]=("X b",)
    s=lambda x:np.repeat(sum(n.startswith("X ") for n in x),len(METRICS)).astype(float)
    a=sample_scores(left,right,s,("toy",),draws=100)
    assert set(a)=={5,8}
    for x in a.values():
        d=components(x.mean(axis=0))
        assert np.allclose(d["island_component"],0)
        assert np.all(d["donor_component"]>0)
        assert np.allclose(d["donor_component"],d["change"])
    q=pd.DataFrame({"block":[str(j) for j in range(20)],"c8":[j<15 for j in range(20)],
                    "d5":[1.]*20,"d8":[3.]*15+[np.nan]*5})
    p=split_group_summary(q,"block",SEED)
    assert p["selection_component"]["estimate"]==0
    assert p["draw_size_component"]["estimate"]==2
    print("Synthetic nested sampling, source-side accounting and bootstrap checks passed")


def run(root,old,out):
    raw=old.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=OLD_HASH:
        raise ValueError("previous verified aggregate drift")
    archived=json.loads(raw)
    if archived["replay_verified"] is not True or archived["original_source_artifact_id"]!=10058653212:
        raise ValueError("previous source replay not verified")
    ledger = pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                         usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora = pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
                        usecols=["island_id","accepted_species","origin_status"])
    original, gate = strict_direct_928_flora(ledger, flora)
    if gate["n_original_eligible_islands"] != 928:
        raise ValueError("original population drift")
    triple = _complete_direct(ledger)
    geo = pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
                      usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates()
    src = pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
                      usecols=["island_id","source_mode","source_rank","entity_ID"])
    mainland = pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",
                           usecols=["entity_ID","work_species"])
    ref = RarityReference.from_original(triple, null_draws=399, seed=20261113)
    if ref.n_bins != {"rare":29,"middle":46,"common":25}:
        raise ValueError("reference profile bins drift")
    original = original.loc[original.accepted_species.isin(triple.index)]
    eligible = set(original.groupby("island_id").accepted_species.nunique().loc[lambda s:s>=30].index)
    if len(eligible) != 928 or geo.island_id.duplicated().any() or not eligible.issubset(set(geo.island_id)):
        raise ValueError("original island/geography drift")
    if original.duplicated(["island_id","accepted_species"]).any():
        raise ValueError("duplicate island/name")
    location = geo.set_index("island_id")
    assignment = src.loc[src.island_id.isin(eligible) & src.source_mode.eq("geo_k5") &
                         src.source_rank.between(1,5)]
    if assignment.duplicated(["island_id","source_rank"]).any():
        raise ValueError("duplicate donor assignment")
    donors = assignment.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    if any(len(donors.get(i,()))!=5 or len(set(donors[i]))!=5 for i in eligible):
        raise ValueError("donor assignment drift")
    gift = mainland.loc[mainland.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    bitmap = {str(name):(tuple(row),ref.volume.masks[tuple(row)][1])
              for name,row in zip(triple.index,triple[list(TRAITS)].to_numpy(dtype=str))}
    score = lambda names: _one_score(ref,triple,names,source_profile_bitmap=bitmap)
    index=[OUTCOMES.index(m) for m in METRICS]
    score=lambda names:np.asarray(_one_score(ref,triple,names,source_profile_bitmap=bitmap))[index]
    rows=[]
    # Fix taxonomic support before evaluation.
    frames=[]
    for i,group in original.loc[original.island_id.isin(eligible)].groupby("island_id"):
        region=str(location.at[i,"analysis_regime"])
        if region not in REGIONS: continue
        all_names=set(group.accepted_species)
        donor=set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        if len(donor)<30: continue
        right=_by_genus(donor)
        for scope,names in (("all_recorded",all_names),("source_native",set(group.loc[group.origin_status.eq("native"),"accepted_species"]))):
            if len(names)<30: continue
            left=_by_genus(names)
            shared=set(left)&set(right)
            if len(shared)<5: continue
            frames.append((region,scope,str(location.at[i,"spatial_block"]),donors[i][0],len(shared),left,right,(i,scope)))
    support=pd.DataFrame([dict(region=x[0],scope=x[1],block=x[2],source=x[3],shared=x[4]) for x in frames])
    for p in archived["panels"]:
        q=support.loc[support.region.eq(p["region"])&support.scope.eq(p["scope"])&
                      support.shared.ge(p["distinct_genera_per_side"])]
        if counts(q)!=p["common_support"]:
            raise ValueError("nested diagnostic cohort differs from original")
    allowed={(p["region"],p["scope"]) for p in archived["panels"]
             if p["distinct_genera_per_side"]==5 and p["estimable"]}
    for region,scope,block,source,shared,left,right,label in frames:
        if (region,scope) not in allowed: continue
        result=sample_scores(left,right,score,label)
        for n,halves in result.items():
            rec=dict(region=region,scope=scope,block=block,source=source,shared=shared,n=n)
            # Private join key never included in aggregate output.
            rec["private_key"]=label
            comp=components(halves.mean(axis=0))
            h1=components(halves[0])["change"]
            h2=components(halves[1])["change"]
            for j,m in enumerate(METRICS):
                for k,v in comp.items(): rec[m+"_"+k]=float(v[j])
                rec[m+"_half1"]=float(h1[j]);rec[m+"_half2"]=float(h2[j])
            rows.append(rec)
    table=pd.DataFrame(rows)
    panels=[]
    nested=[]
    for old_p in archived["panels"]:
        region,scope,n=old_p["region"],old_p["scope"],old_p["distinct_genera_per_side"]
        p=dict(region=region,scope=scope,n=n,support=old_p["common_support"],estimable=old_p["estimable"])
        if p["estimable"]:
            q=table.loc[table.region.eq(region)&table.scope.eq(scope)&table.n.eq(n)]
            if counts(q)!=p["support"]: raise ValueError("scored cohort mismatch")
            cols=[m+"_"+c for m in METRICS for c in ("U","M","change","island_component","donor_component","half1","half2")]
            p["groups"]={g:paired_group_summary(q,g,cols,_seedstr(SEED,region,scope,n,g)) for g in ("block","source")}
        panels.append(p)
    for scope in SCOPES:
        for region in REGIONS:
            p5,p8=[p for p in panels if p["scope"]==scope and p["region"]==region]
            out_p=dict(scope=scope,region=region,c5=p5["support"],c8=p8["support"],
                       estimable=p5["estimable"] and p8["estimable"])
            if out_p["estimable"]:
                a=table.loc[table.region.eq(region)&table.scope.eq(scope)&table.n.eq(5)].copy()
                b=table.loc[table.region.eq(region)&table.scope.eq(scope)&table.n.eq(8)].copy()
                out_p["metrics"]={}
                for m in METRICS:
                    col=m+"_change"
                    q=a[["private_key","block","source","shared",col]].rename(columns={col:"d5"})
                    q=q.merge(b[["private_key",col]].rename(columns={col:"d8"}),on="private_key",how="left",validate="one_to_one")
                    q["c8"]=q.shared.ge(8)
                    if not q.c8.eq(q.d8.notna()).all(): raise ValueError("n8 subset mismatch")
                    out_p["metrics"][m]={g:split_group_summary(q,g,_seedstr(SEED,scope,region,m,g)) for g in ("block","source")}
            nested.append(out_p)
    d=dict(status="post_result_descriptive_diagnostic_not_primary",previous_aggregate_sha256=OLD_HASH,
           original_source_artifact_id=10058653212,original_island_eligible=928,original_reference_species=2234,
           draw_count=DRAWS,seed=SEED,reference_null_draws=399,reference_seed=20261113,
           bootstrap_draws=BOOT,minimum_support=[30,10,10],panels=panels,nested=nested,
           no_confirmatory_promotion=True,wcvp_or_alternative_donors_run=False)
    raw=json.dumps(d,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in raw for k in ("island_id","accepted_species","work_species","entity_ID","genus","family","source_signature","spatial_block","longitude","latitude","private_key")):
        raise ValueError("protected keys in export")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(raw+"\n")
    print("Completed post-result nested-frame diagnostic; aggregate only")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path)
    p.add_argument("--previous",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        if a.self_test: self_test()
        else: run(a.root,a.previous,a.output)
    except Exception as exc:
        raise SystemExit("Protected diagnostic stopped: "+type(exc).__name__) from None
