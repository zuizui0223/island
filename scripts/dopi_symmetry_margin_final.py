"""Final DoPI symmetry-only fixed-margin sensitivity on frozen observed carriers.
No new depth or island inference; all output aggregate."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from dopi_fixed_margin_opportunity import simulate,SEED,CHAINS,DRAWS,BURN_PER_ROW,THIN_PER_ROW,METRICS,GROUPS
from dopi_symmetry_only_portfolio import make_port,fit,deletion,local_congeneric,OUTCOMES,RARE
from dopi_published_morphology_support import keasar,flores,known_strict,merge,A
from dopi_floral_visitor_breadth import screen,taxonomy,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump

EXPECTED={
    ("site_year","all"):(7906,1008,79,865,.22143964412000464,.058430795707468286,-.1524633887495128),
    ("site_year","rare3"):(2702,611,71,471,.26050701209688265,.07112949484252079,-.11632480862278935),
    ("study_year_pooled","all"):(4527,1046,79,175,.03068755657455131,.060201137072261324,-.07673067624151303),
    ("study_year_pooled","rare3"):(2383,682,73,146,.5083987732401157,.07088105174634252,-.15277234477083868)}
def full_inc(d,tax,design):
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    x=d[d.pollination_num.isin([1,2,3])][keys+["plant","visitor"]].drop_duplicates()
    meta=x[keys].drop_duplicates().sort_values(keys).reset_index(drop=True);meta["network"]=meta.index.astype(str)
    inc=x.merge(meta,on=keys,validate="many_to_one")[["network","plant","visitor"]].drop_duplicates()
    m=inc.merge(tax,on="visitor",validate="many_to_one")
    assert len(m)==len(inc) and m.guild.notna().all() and m.order.notna().all()
    return m
def simulate_frame(d,tax,src,design):
    # Same positive-incidence roster and nominal network definitions as
    # the verified observed-only fit. Null pools include untyped plants.
    f=make_port(d,tax,[1,2,3],design)
    f["A"]=f.plant.map(lambda p:src.get((p,A),np.nan))
    f=f[f.A.isin([0,1])].copy()
    f=f[f.groupby("network").A.transform("nunique").eq(2)]
    m=full_inc(d,tax,design);cs={n:z for n,z in f.groupby("network",sort=False)}
    rng=np.random.default_rng(SEED);out=[];rates=[]
    for net,z in m[m.network.isin(cs)].groupby("network",sort=True):
        plants=sorted(z.plant.unique());vis=sorted(z.visitor.unique())
        ix={p:i for i,p in enumerate(plants)};jx={v:j for j,v in enumerate(vis)}
        t=z[["visitor","guild","order"]].drop_duplicates().set_index("visitor").loc[vis]
        g=np.array([GROUPS.index(x) for x in t.guild]);o=pd.factorize(t.order,sort=True)[0]
        b=np.array([v.startswith("bombus ") and t.guild.loc[v]=="bee" for v in vis],int)
        rows=[set() for _ in plants]
        for p,v in z[["plant","visitor"]].itertuples(index=False,name=None):rows[ix[p]].add(jx[v])
        q=cs[net].sort_values("plant").copy();focal=[ix[p] for p in q.plant]
        assert np.array_equal(q.degree.to_numpy(),[len(rows[i]) for i in focal])
        obs,ex,c1,c2,moved,rate=simulate(rows,focal,g,o,b,rng)
        q["moved"]=moved;q["stratum_moved"]=bool(moved.any());rates.extend(rate)
        for j,k in enumerate(METRICS):
            eligible=q.degree.ge(3).to_numpy() if k in RARE else np.ones(len(q),bool)
            assert np.allclose(q.loc[eligible,k].to_numpy(float),obs[eligible,j],atol=1e-10,rtol=0),k
            q["obs_"+k]=obs[:,j];q["null_"+k]=ex[:,j];q["resid_"+k]=obs[:,j]-ex[:,j]
            q["chain_delta_"+k]=c1[:,j]-c2[:,j]
        out.append(q)
    z=pd.concat(out,ignore_index=True);assert len(z)==len(f)
    return z,{"full_named_incidences":len(m),"full_plants":int(m.plant.nunique()),"full_strata":int(m.network.nunique()),
        "simulated_strata":len(out),"focal_units":len(z),"moved_focal_units":int(z.moved.sum()),
        "movable_strata":int(z.loc[z.stratum_moved,"network"].nunique()),"mean_trade_change_rate":float(np.mean(rates))}
def analyze(z,design,cohort):
    f=z if cohort=="all" else z[z.degree.ge(3)]
    ms=OUTCOMES[1:]+(RARE if cohort=="rare3" else [])
    fields=["log_degree"]+[pre+k for pre in ("obs_","null_","resid_","chain_delta_") for k in ms]
    ans,mixed,refs=fit(f,fields,True)
    n,s,r,t,degree,bomb,fly=EXPECTED[(design,cohort)]
    assert (ans["units"],ans["species"],ans["references"],ans["strata"])==(n,s,r,t),(design,cohort,ans)
    assert ans["status"]=="descriptive_support_pass"
    for k,v in [("log_degree",degree),("obs_share_bombus",bomb),("obs_share_fly",fly)]:
        assert abs(ans["effects"][k]["stratum_genus"]-v)<1e-7,(k,ans["effects"][k],v)
    for k in ms:
        for typ in ("stratum_only","stratum_genus"):
            b=ans["effects"]
            assert abs(b["obs_"+k][typ]-b["null_"+k][typ]-b["resid_"+k][typ])<1e-9
    ans["strict_local_congeneric"]=local_congeneric(f,fields)
    # Same deletion gate as observed-only analysis. No coefficients for
    # deletions failing support. Chain contrast is diagnostic, not CI.
    ans["delete_mixed_genus"]=deletion(f,fields,"genus",mixed)
    ans["delete_reference"]=deletion(f,fields,"ref",refs)
    ans["movable_strata_sensitivity"]=fit(f[f.stratum_moved],fields)[0]
    return ans
def test():
    from dopi_fixed_margin_opportunity import test as margin_test
    from dopi_symmetry_only_portfolio import test as fit_test
    margin_test();fit_test()
    print("SYMMETRY_MARGIN_SELFTEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    kv,ks,_,_=keasar();fv,_=flores()
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);tax,ta=taxonomy(d)
    assert flow["eligible_named_rows"]==147313 and ta["known_group"]==ta["known_order"]==ta["visitor_labels"]==2799
    plants=set(d.plant);base=known_strict(pd.read_csv(a.ledger,dtype=str));ext,_=merge(base,[kv,fv,ks],plants)
    assert sum(ext.get((p,A)) in (0,1) for p in plants)==1056
    out={"source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
      "design":{"seed":SEED,"chains":CHAINS,"draws_per_chain":DRAWS,"burn_per_row":BURN_PER_ROW,"thin_per_row":THIN_PER_ROW},
      "warning":"Posthoc sensitivity restricted to the four previously supported published cited-row symmetry evidence123 panels, not new evidence or independent replication. Same positive incidence carriers, fixed margins of full observed networks, additive network/genus FE, finite Curveball expectations; no calibrated null p-values or mixing guarantee, no actual abundance, floral depth, causal or tropical inference. Degree is fixed by null. All exports aggregate.","panels":{}}
    for design in ("site_year","study_year_pooled"):
        z,flow=simulate_frame(d,tax,ext,design)
        print("SYMMETRY_MARGIN_FLOW",json.dumps({"design":design,**flow}),flush=True)
        for cohort in ("all","rare3"):
            q=analyze(z,design,cohort);key=design+"__"+cohort;out["panels"][key]={"flow":flow,**q}
            print("SYMMETRY_MARGIN_RESULT",json.dumps({"panel":key,**q},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",out)
if __name__=="__main__":main()
