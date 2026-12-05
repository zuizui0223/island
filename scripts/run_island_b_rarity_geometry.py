"""Post-result diagnostic of recorded rarity and Hamming geometry.
Run solely in original source custody; export anonymous aggregates."""
from __future__ import annotations
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from fd.rare_profile_decomposition import RarityReference, genus, _seedstr
from run_island_b_same_k_identity import _complete_direct, _by_genus, strict_direct_928_flora, TRAITS, compare_archive
from run_island_b_rare_common_diagnostic import expected_coverage, test as dp_test

OLD_SHA="ab2826627e34dc26c58fdd3a85555ecb72547032d58fb8f8327c85a7b5fa59a4"
SEEDS=(20261206,20261207)
DRAWS=1000
DEFS=tuple((b,r) for b in ("species","genera") for r in (0,1))
METRICS=("rare","common","raw_gap","adjusted_gap","adjusted_seed1","adjusted_seed2")


def uniform_center_coverage(adj,k):
    total=len(adj)
    den=math.comb(total,k)
    return np.array([1-math.comb(total-int(deg),k)/den
                     for deg in adj.sum(axis=0)],float)


class Geometry:
    def __init__(self,triple):
        self.ref=RarityReference.from_original(triple,null_draws=399,seed=20261113)
        profiles=list(self.ref.volume.profiles)
        if len(profiles)!=100 or self.ref.n_bins!={"rare":29,"middle":46,"common":25}:
            raise ValueError("original reference drift")
        idx={p:i for i,p in enumerate(profiles)}
        self.ids={str(name):idx[tuple(row)] for name,row in
                  zip(triple.index,triple[list(TRAITS)].to_numpy(dtype=str))}
        a=np.asarray(profiles)
        dist=(a[:,None,:]!=a[None,:,:]).sum(axis=2)
        self.adj={r:(dist<=r).astype(float) for r in (0,1)}
        n_species=np.bincount(list(self.ids.values()),minlength=100)
        per_profile=[set() for _ in profiles]
        for name,i in self.ids.items():
            g=genus(name)
            if not g: raise ValueError("missing genus in original reference")
            per_profile[i].add(g)
        n_genera=np.array([len(x) for x in per_profile])
        self.bins={b:(v<=2,v>=26) for b,v in (("species",n_species),("genera",n_genera))}
        for bin_name,mask in zip(("rare","common"),self.bins["species"]):
            exact=np.array([(self.ref.bins[bin_name]>>i)&1 for i in range(100)],bool)
            np.testing.assert_array_equal(mask,exact)
        self.null={}
        for b,r in DEFS:
            rare,common=self.bins[b]
            if not rare.any() or not common.any():continue
            self.null[(b,r)]=np.array([0.]+[float(c[rare].mean()-c[common].mean())
                for c in (uniform_center_coverage(self.adj[r],k) for k in range(1,16))])
        self.old_null=np.array([0.]+[self.ref.expected_uniform[k][0]-self.ref.expected_uniform[k][2]
                                    for k in range(1,16)])

    def roster(self,groups):
        ids=[np.array([self.ids[s] for s in groups[g]],int) for g in sorted(groups)]
        lengths=np.array([len(x) for x in ids])
        offsets=np.r_[0,np.cumsum(lengths)[:-1]]
        freq=np.stack([np.bincount(x,minlength=100)/len(x) for x in ids])
        q={r:np.clip(1-freq@self.adj[r],0.,1.) for r in (0,1)}
        return q,lengths,offsets,np.concatenate(ids)

    def score(self,roster,n,label):
        q,lengths,offsets,flat=roster
        cov={r:expected_coverage(q[r],n) for r in (0,1)}
        kd=[]
        for seed in SEEDS:
            rng=np.random.default_rng(_seedstr(seed,*label,n))
            g=np.argpartition(rng.random((DRAWS,len(lengths))),n-1,axis=1)[:,:n]
            within=(rng.random(g.shape)*lengths[g]).astype(int)
            p=np.sort(flat[offsets[g]+within],axis=1)
            k=1+(p[:,1:]!=p[:,:-1]).sum(axis=1)
            kd.append(k)
        out={}
        for b,r in DEFS:
            if (b,r) not in self.null:continue
            rare,common=self.bins[b]
            a=float(cov[r][rare].mean());c=float(cov[r][common].mean())
            v=a-c
            adjusted=[v-float(self.null[(b,r)][k].mean()) for k in kd]
            out[(b,r)]=dict(rare=a,common=c,raw_gap=v,adjusted_gap=float(np.mean(adjusted)),
                              adjusted_seed1=adjusted[0],adjusted_seed2=adjusted[1])
        out[("species",1)]["historical_null_adjusted_gap"]=float(np.mean([
             out[("species",1)]["raw_gap"]-float(self.old_null[k].mean()) for k in kd]))
        return out


def test():
    dp_test()
    adj=np.array([[1,1,0,0],[1,1,1,0],[0,1,1,0],[0,0,0,1]],float)
    import itertools
    for k in range(1,5):
        exhaustive=np.mean([adj[list(x)].max(axis=0) for x in itertools.combinations(range(4),k)],axis=0)
        np.testing.assert_allclose(uniform_center_coverage(adj,k),exhaustive,atol=1e-14)
    print("Uniform reference hypergeometric and raw DP checks passed")


def support(q):
    return dict(islands=int(len(q)),blocks=int(q.block.nunique()),sources=int(q.source.nunique()))


def enough(c):
    return c["islands"]>=10 and c["blocks"]>=5 and c["sources"]>=5


def stats(q,c,g,label):
    a=q.groupby(g,sort=True)[c].mean().to_numpy(float)
    if len(a)<5 or not np.isfinite(a).all():raise ValueError("invalid summary")
    rng=np.random.default_rng(_seedstr(20261206,*label,c,g))
    v=a[rng.integers(len(a),size=(1999,len(a)))].mean(axis=1)
    return dict(estimate=float(a.mean()),interval=np.quantile(v,[.025,.975]).tolist())


def run(root,old_path,replay_path,out):
    b=old_path.read_bytes()
    if hashlib.sha256(b).hexdigest()!=OLD_SHA:raise ValueError("historical archive digest drift")
    old=json.loads(b)
    compare_archive(old,json.loads(replay_path.read_text()))
    print("Complete historical richness aggregate replayed")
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
    ref=Geometry(triple)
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
        l=ref.roster(left);r=ref.roster(right)
        for n in (15,10):
            if min(len(left),len(right))<n:continue
            a=ref.score(l,n,(f["key"],f["scope"],"local"))
            b=ref.score(r,n,(f["key"],f["scope"],"donor"))
            row={k:f[k] for k in ("key","region","scope","block","source")}
            row["n"]=n
            for (bin_name,rad),x in a.items():
                y=b[(bin_name,rad)]
                pre=f"{bin_name}_r{rad}_"
                for m in x:
                    row[pre+"local_"+m]=x[m]
                    row[pre+"donor_"+m]=y[m]
                    row[pre+"delta_"+m]=x[m]-y[m]
                if abs(row[pre+"delta_raw_gap"]-row[pre+"delta_rare"]+row[pre+"delta_common"])>1e-12:
                    raise ValueError("raw contrast algebra drift")
            base="species_r1_"
            for bin_name,rad in DEFS:
                if (bin_name,rad) not in a:continue
                pre=f"{bin_name}_r{rad}_"
                for m in ("rare","common","raw_gap","adjusted_gap"):
                    row[pre+"versus_baseline_"+m]=row[pre+"delta_"+m]-row[base+"delta_"+m]
            rows.append(row)
    data=pd.DataFrame(rows)
    panels=[]
    for p in old["equal_genus_richness_panels"]:
        region=p["regime"];scope=p["scope"];n=p["n_distinct_genera_per_side"]
        q=data.loc[(data.region==region)&(data.scope==scope)&(data.n==n)]
        c=support(q)
        if c!={"islands":p["n_supported_islands"],"blocks":p["n_spatial_blocks"],"sources":p["n_first_nearest_GIFT_source_signatures"]}:
            raise ValueError("historical richness support mismatch")
        if bool(p["regional_comparison_reportable"])!=enough(c):
            raise ValueError("historical reporting gate mismatch")
        entry=dict(region=region,scope=scope,n=n,support=c,estimable=enough(c),
                   stricter_support=c["islands"]>=30 and c["blocks"]>=10 and c["sources"]>=10,definitions=[])
        for bin_name,rad in DEFS:
            pre=f"{bin_name}_r{rad}_"
            d=dict(rarity=bin_name,radius=rad,estimable=enough(c) and (bin_name,rad) in ref.null)
            if d["estimable"]:
                cols=[x for x in q.columns if x.startswith(pre)]
                d["estimates"]={x[len(pre):]:{g:stats(q,x,g,(region,scope,n)) for g in ("block","source")} for x in cols}
            elif (bin_name,rad) not in ref.null:
                d["reason"]="empty_reference_bin"
            entry["definitions"].append(d)
        panels.append(entry)
    result=dict(status="post_result_rarity_geometry_sensitivity_not_primary",historical_archive_replayed=True,
                historical_archive_sha256=OLD_SHA,source_artifact_id=10058653212,
                original_species=2234,original_profiles=100,original_island_eligible=928,
                exact_raw_coverage=True,exact_uniform_k_reference=True,
                numerical_draws_per_seed=DRAWS,seeds=list(SEEDS),
                rarity_bin_counts={b:dict(rare=int(a.sum()),common=int(c.sum()),middle=int(100-a.sum()-c.sum()))
                                  for b,(a,c) in ref.bins.items()},
                primary_gate_unchanged=True,wcvp_unavailable=True,panels=panels)
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    if any('"'+k+'"' in txt for k in ("key","island_id","accepted_species","entity_ID","work_species","genus","family","spatial_block","source_signature","longitude","latitude")):
        raise ValueError("protected key exported")
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(txt+"\n")
    print("All fixed geometry slots and original support verified")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    p.add_argument("--root",type=Path)
    p.add_argument("--old",type=Path)
    p.add_argument("--replay",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    try:
        if a.self_test:test()
        else:run(a.root,a.old,a.replay,a.output)
    except Exception as exc:
        raise SystemExit("Protected geometry diagnostic stopped: "+type(exc).__name__) from None
