"""Post-primary Article B diagnostic. Exact raw coverage and high-precision
profile-count adjustment; compare n5/n8 on common n8 islands and separate
island/donor frame shifts. WCVP scope is regional compatibility only.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd

from fd.regional_native_provenance_volume import regional_native_candidates
from run_island_b_same_k_identity import (
    TRAITS, RarityReference, _by_genus, _seedstr, _complete_direct,
    strict_direct_928_flora, counts, sufficient, grouped_stats, REGIONS
)

SEEDS = (20261203, 20261204)
DRAWS = 1000
METRICS = ("rare", "common", "raw_gap", "adjusted_gap")
SCOPES = ("all_recorded", "source_native", "regional_WCVP_compatible")


def expected_coverage(q, n):
    """q[g,c] is probability a uniformly chosen species of genus g
    does NOT cover reference c. Normalized elementary symmetric DP."""
    q = np.asarray(q, float)
    if q.ndim != 2 or len(q) < n or n < 1 or not np.all((q >= 0) & (q <= 1)):
        raise ValueError("invalid genus noncoverage probabilities")
    dp = np.zeros((n+1, q.shape[1]), float)
    dp[0] = 1.
    for m, row in enumerate(q, 1):
        for j in range(min(n, m), 0, -1):
            dp[j] = (1-j/m)*dp[j] + (j/m)*row*dp[j-1]
    return np.clip(1-dp[n], 0., 1.)


def test():
    q = np.array([[.1,.2],[.3,.8],[.9,.4],[.7,.5]])
    for n in range(1,5):
        exact = 1-np.mean([q[list(i)].prod(axis=0)
                            for i in itertools.combinations(range(4),n)],axis=0)
        np.testing.assert_allclose(expected_coverage(q,n),exact,atol=1e-14)
    np.testing.assert_allclose(expected_coverage(np.ones((8,2)),5),0.)
    np.testing.assert_allclose(expected_coverage(np.zeros((8,2)),5),1.)
    print("Exact genus sampling expectation matches exhaustive enumeration")


class Reference:
    def __init__(self, triple):
        ref = RarityReference.from_original(triple, null_draws=399, seed=20261113)
        if ref.n_bins != {"rare":29,"middle":46,"common":25}:
            raise ValueError("historical profile bins drift")
        profiles = list(ref.volume.profiles)
        idx = {p:i for i,p in enumerate(profiles)}
        self.ids = {str(name):idx[tuple(row)] for name,row in
                    zip(triple.index,triple[list(TRAITS)].to_numpy(dtype=str))}
        a = np.asarray(profiles)
        self.adj = ((a[:,None,:]!=a[None,:,:]).sum(axis=2)<=1).astype(float)
        self.rare = np.array([(ref.bins["rare"] >> i)&1 for i in range(100)],bool)
        self.common = np.array([(ref.bins["common"] >> i)&1 for i in range(100)],bool)
        self.null = np.array([0.]+[ref.expected_uniform[k][0]-ref.expected_uniform[k][2]
                                   for k in range(1,31)])

    def roster(self, groups):
        ids = [np.asarray([self.ids[s] for s in groups[g]],int) for g in sorted(groups)]
        lengths = np.array([len(x) for x in ids])
        offsets = np.r_[0,np.cumsum(lengths)[:-1]]
        freq = np.stack([np.bincount(x,minlength=100)/len(x) for x in ids])
        q = np.clip(1-freq@self.adj,0.,1.)
        return q,lengths,offsets,np.concatenate(ids)

    def score(self, roster, n, label):
        q,lengths,offsets,flat = roster
        cov = expected_coverage(q,n)
        rare,common = float(cov[self.rare].mean()),float(cov[self.common].mean())
        raw = rare-common
        adjusted = []
        for seed in SEEDS:
            rng = np.random.default_rng(_seedstr(seed,*label,n))
            # Continuous iid keys select a uniform n-subset per draw.
            g = np.argpartition(rng.random((DRAWS,len(q))),n-1,axis=1)[:,:n]
            within = (rng.random(g.shape)*lengths[g]).astype(int)
            p = np.sort(flat[offsets[g]+within],axis=1)
            k = 1+(p[:,1:]!=p[:,:-1]).sum(axis=1)
            adjusted.append(raw-float(self.null[k].mean()))
        return dict(rare=rare,common=common,raw_gap=raw,
                    adjusted_gap=float(np.mean(adjusted)),
                    adjusted_seed1=adjusted[0],adjusted_seed2=adjusted[1])


def summarize(q, cols, label):
    out = {"support":counts(q),"estimable":sufficient(counts(q))}
    if not out["estimable"]:
        return out
    out["estimates"] = {}
    for c in cols:
        out["estimates"][c] = {}
        for g in ("block","source"):
            s = grouped_stats(q,c,g,_seedstr(20261203,*label,c,g))
            s.pop("p_directional")
            out["estimates"][c][g] = s
    return out


def run(root, status, tdwg, output):
    ledger = pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                         dtype=str,usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora = pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
                        dtype=str,usecols=["island_id","accepted_species","origin_status"])
    original,gate = strict_direct_928_flora(ledger,flora)
    if gate["n_original_eligible_islands"]!=928:
        raise ValueError("historical cohort drift")
    triple = _complete_direct(ledger)
    original = original.loc[original.accepted_species.isin(triple.index)]
    wcvp_available = status is not None and tdwg is not None
    if wcvp_available:
        ranges = pd.read_csv(status,dtype=str,usecols=["accepted_species","native_l3_codes"]).drop_duplicates()
        mapping = pd.read_csv(tdwg,dtype=str,usecols=["island_id","tdwg_l3_code","tdwg_match_status"])
        if len(mapping)!=8265 or ranges.accepted_species.nunique()!=55137:
            raise ValueError("WCVP source drift")
        classified = regional_native_candidates(original,mapping,ranges)
    else:
        classified = original.assign(strict_source_native=original.origin_status.eq("native"))
    support = classified.groupby("island_id").strict_source_native.sum()
    if len(support)!=928 or int((support>=30).sum())!=87:
        raise ValueError("historical native support drift")
    if wcvp_available and int((classified.groupby("island_id").regional_native_compatible.sum()>=30).sum())!=357:
        raise ValueError("historical WCVP support drift")
    geo = pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",
                      usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates()
    if geo.island_id.duplicated().any() or not set(support.index).issubset(set(geo.island_id)):
        raise ValueError("geography drift")
    loc = geo.set_index("island_id")
    src = pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",
                      usecols=["island_id","source_mode","source_rank","entity_ID"])
    src = src.loc[src.island_id.isin(support.index)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    if src.duplicated(["island_id","source_rank"]).any():
        raise ValueError("source rank drift")
    donors = src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    if any(len(donors.get(i,()))!=5 or len(set(donors[i]))!=5 for i in support.index):
        raise ValueError("donor count drift")
    mainland = pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",
                           usecols=["entity_ID","work_species"])
    gift = mainland.loc[mainland.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    ref = Reference(triple)
    # Fix eligibility before trait scoring.
    frames = []
    for i,g in classified.groupby("island_id"):
        region = str(loc.at[i,"analysis_regime"])
        if region not in REGIONS:
            continue
        all_names = set(g.accepted_species)
        donor = set().union(*(gift.get(j,set()) for j in donors[i]))-all_names
        if len(donor)<30:
            continue
        right = _by_genus(donor)
        tiers=[("all_recorded",all_names),
               ("source_native",set(g.loc[g.strict_source_native,"accepted_species"]))]
        if wcvp_available:
            tiers.append(("regional_WCVP_compatible",set(g.loc[g.regional_native_compatible,"accepted_species"])))
        for scope,names in tiers:
            if len(names)<30:
                continue
            left = _by_genus(names)
            shared = sorted(set(left)&set(right))
            frames.append(dict(key=i,region=region,scope=scope,block=str(loc.at[i,"spatial_block"]),
                               source=donors[i][0],n_shared=len(shared),left=left,right=right,shared=shared))
    # Only private rows are ever retained here.
    rows=[]
    for f in frames:
        if f["n_shared"]<5:
            continue
        left,right,shared=f["left"],f["right"],f["shared"]
        rosters = [ref.roster(g) for g in (left,right,
                    {g:left[g] for g in shared},{g:right[g] for g in shared})]
        for n in (5,8):
            if f["n_shared"]<n:
                continue
            u_i,u_s,m_i,m_s = [ref.score(x,n,(f["key"],f["scope"],j)) for j,x in enumerate(rosters)]
            row={k:f[k] for k in ("key","region","scope","block","source","n_shared")}
            row["n"]=n
            for metric in (*METRICS,"adjusted_seed1","adjusted_seed2"):
                u=u_i[metric]-u_s[metric]
                m=m_i[metric]-m_s[metric]
                di=m_i[metric]-u_i[metric]
                ds=m_s[metric]-u_s[metric]
                if abs((m-u)-(di-ds))>1e-12:
                    raise AssertionError("side decomposition failed")
                for label,v in (("U",u),("M",m),("island_shift",di),("donor_shift",ds),("paired_change",m-u)):
                    row[label+"_"+metric]=v
            if abs(row["paired_change_raw_gap"]-(row["paired_change_rare"]-row["paired_change_common"]))>1e-12:
                raise AssertionError("raw gap decomposition failed")
            rows.append(row)
    data=pd.DataFrame(rows)
    cols=[a+"_"+m for a in ("U","M","island_shift","donor_shift","paired_change") for m in METRICS]
    cols+=["paired_change_adjusted_seed1","paired_change_adjusted_seed2"]
    panels=[]
    for region in REGIONS:
        for scope in SCOPES:
            if scope=="regional_WCVP_compatible" and not wcvp_available:
                panels.append(dict(region=region,scope=scope,estimable=False,
                                   reason="original_WCVP_snapshot_unavailable"))
                continue
            q=data.loc[(data.region==region)&(data.scope==scope)]
            n5=q.loc[q.n==5].copy()
            n8=q.loc[q.n==8].copy()
            common5=n5.loc[n5.n_shared>=8].copy()
            if set(common5.key)!=set(n8.key):
                raise AssertionError("same-n8 cohort mismatch")
            delta=n8.set_index("key").copy()
            for c in cols:
                delta[c]=delta[c]-common5.set_index("key")[c]
            delta=delta.reset_index()
            parent=[f for f in frames if f["region"]==region and f["scope"]==scope]
            panel=dict(region=region,scope=scope,parent_islands=len(parent),
                       parent_blocks=len({f["block"] for f in parent}),parent_sources=len({f["source"] for f in parent}),
                       median_shared_genera=float(np.median([f["n_shared"] for f in parent])) if parent else None)
            for label,t in (("n5_full",n5),("n5_on_n8_cohort",common5),("n8",n8),("n8_minus_n5_same_cohort",delta)):
                panel[label]=summarize(t,cols,(region,scope,label))
            panels.append(panel)
    result=dict(status="post_primary_diagnostic_not_rescue",original_eligible=928,reference_species=2234,
                wcvp_candidate_eligible=357 if wcvp_available else None,
                wcvp_snapshot_available=wcvp_available,original_literal_native_eligible=87,
                primary_gate_unchanged=True,raw_expected_coverage_exact=True,
                adjusted_reference_draws=399,adjusted_mc_draws_per_seed=DRAWS,seeds=list(SEEDS),
                no_causal_or_native_generalization=True,alternative_donors_not_run=True,panels=panels)
    s=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in s for k in ("key","island_id","accepted_species","work_species","entity_ID","genus","family","source_signature","spatial_block","longitude","latitude","native_l3_codes","tdwg_l3_code")):
        raise ValueError("protected keys in export")
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(s+"\n")
    print("Exact raw and two-seed adjusted common-cohort diagnostic completed")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path)
    p.add_argument("--status",type=Path)
    p.add_argument("--tdwg",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        if a.self_test:
            test()
        else:
            run(a.root,a.status,a.tdwg,a.output)
    except Exception as exc:
        raise SystemExit("Protected diagnostic stopped: "+type(exc).__name__) from None
