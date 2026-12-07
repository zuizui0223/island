"""Fixed-margin opportunity diagnostic on full DoPI recorded networks.
Not a test of actual visitor availability, effectiveness or island causation.
"""
import argparse,json,math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from dopi_floral_visitor_breadth import screen,taxonomy,traits,evaluate,CONTRASTS,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump,support
from wol_floral_visitor_breadth import GUILDS

SEED=20261203
CHAINS=2
DRAWS=99
BURN_PER_ROW=20
THIN_PER_ROW=3
METRICS=["guild_rare3","order_rare3","share_bee","share_bombus","share_fly","share_lepidoptera","share_bird"]
GROUPS=list(GUILDS)
def margins(rows,n):
    return np.bincount([v for row in rows for v in row],minlength=n)
def trade(rows,rng):
    n=len(rows)
    if n<2:return False
    i=int(rng.integers(n));j=int(rng.integers(n-1));j+=j>=i
    A,B=rows[i],rows[j]
    a=A-B;b=B-A
    if not a or not b:return False
    u=sorted(a|b);rng.shuffle(u)
    x=set(u[:len(a)])
    if x==a:return False
    c=A&B
    rows[i]=c|x;rows[j]=c|(set(u)-x)
    return True
def rare3(c):
    n=int(c.sum())
    if n<3:return 0.0
    r=n-c
    return float(np.sum(1-r*(r-1)*(r-2)/(n*(n-1)*(n-2))))
def vector(row,g,o,bomb,ng,no):
    idx=np.fromiter(sorted(row),int)
    k=len(idx);assert k>0
    c=np.bincount(g[idx],minlength=ng);q=np.bincount(o[idx],minlength=no)
    return np.array([rare3(c),rare3(q),c[GROUPS.index("bee")]/k,bomb[idx].sum()/k,
        c[GROUPS.index("fly")]/k,(c[GROUPS.index("butterfly")]+c[GROUPS.index("moth")])/k,c[GROUPS.index("bird")]/k])
def simulate(rows,focal,g,o,bomb,rng):
    n=len(rows);nv=len(g);k=[len(x) for x in rows];cols=margins(rows,nv)
    assert sum(k)==int(cols.sum())
    def read(z):
        return np.array([vector(z[i],g,o,bomb,len(GROUPS),int(o.max())+1) for i in focal])
    observed=read(rows)
    means=[];rate=[];changed=[]
    for _ in range(CHAINS):
        z=[set(x) for x in rows];changes=attempts=0
        for __ in range(BURN_PER_ROW*n):changes+=trade(z,rng);attempts+=1
        draws=[];moved=np.zeros(len(focal),bool)
        for __ in range(DRAWS):
            for ___ in range(THIN_PER_ROW*n):changes+=trade(z,rng);attempts+=1
            assert [len(x) for x in z]==k and np.array_equal(margins(z,nv),cols)
            moved|=np.array([z[i]!=rows[i] for i in focal])
            draws.append(read(z))
        means.append(np.mean(draws,axis=0));rate.append(changes/attempts);changed.append(moved)
    a,b=means
    # Distinct chains, independent random seeds from same RNG, original start.
    # Differences between expectations diagnose Monte Carlo instability only.
    return observed,(a+b)/2,a,b,np.logical_or(*changed),rate
def comparable(f):
    c=set(zip(f.A,f.O))
    return any({(1,o),(0,o)}.issubset(c) for o in (0,1))
def design_data(d,tax,tr,es,design):
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    x=d[d.pollination_num.isin(es)].copy()
    meta=x[keys].drop_duplicates().sort_values(keys).reset_index(drop=True)
    meta["network"]=np.arange(len(meta)).astype(str)
    x=x.merge(meta,on=keys,validate="many_to_one")
    inc=x[["network","plant","visitor"]].drop_duplicates()
    # Full observed eligible network: no trait-based filter for margins.
    m=inc.merge(tax,on="visitor",validate="many_to_one")
    assert len(m)==len(inc) and m.guild.notna().all() and m.order.notna().all()
    carrier=m[["network","plant"]].drop_duplicates().merge(tr,on="plant",validate="many_to_one").merge(meta[["network","ref"]],on="network",validate="many_to_one")
    valid=[net for net,z in carrier.groupby("network") if comparable(z)]
    return m,carrier,valid,{"full_named_incidences":len(inc),"full_plants":int(inc.plant.nunique()),"full_strata":len(meta),"carrier_units":len(carrier),"comparable_carrier_strata":len(valid)}
def evaluate_panel(f,contrast,mincell,metrics):
    # Use existing equal-stratum, equal-reference estimator with joint
    # genus/reference sensitivity. Two deterministic chain estimates retained.
    fields=["obs_"+k for k in metrics]+["null_"+k for k in metrics]+["resid_"+k for k in metrics]+["chain_delta_"+k for k in metrics]+["uniform_resid_"+k for k in metrics]
    return evaluate(f.reset_index(drop=True),fields,contrast,mincell)
def run_scope(d,tax,tr,es,design):
    m,carrier,valid,flow=design_data(d,tax,tr,es,design)
    out=[];rates=[];nrows=[];nspecies=[];rng=np.random.default_rng(SEED)
    cs={k:v for k,v in carrier.groupby("network",sort=False)}
    for net,z in m[m.network.isin(valid)].groupby("network",sort=True):
        plants=sorted(z.plant.unique());vis=sorted(z.visitor.unique())
        ix={p:i for i,p in enumerate(plants)};jx={v:j for j,v in enumerate(vis)}
        t=z[["visitor","guild","order"]].drop_duplicates().set_index("visitor").loc[vis]
        g=np.array([GROUPS.index(x) for x in t.guild])
        o=pd.factorize(t.order,sort=True)[0];bomb=np.array([v.startswith("bombus ") and t.guild.loc[v]=="bee" for v in vis],int)
        rows=[set() for _ in plants]
        for p,v in z[["plant","visitor"]].itertuples(index=False,name=None):rows[ix[p]].add(jx[v])
        f=cs[net].sort_values("plant").copy();focal=[ix[p] for p in f.plant]
        obs,ex,a,b,moved,rate=simulate(rows,focal,g,o,bomb,rng)
        rates.extend(rate);nrows.append(len(rows));nspecies.append(len(vis))
        # Uniform observed-pool comparator, not prevalence weighted; expected
        # 3-species breadth is identical for any focal degree >=3.
        unif=vector(set(range(len(vis))),g,o,bomb,len(GROUPS),int(o.max())+1)
        f["degree"]=[len(rows[i]) for i in focal];f["moved"]=moved
        f["stratum_moved"]=bool(moved.any())
        for j,k in enumerate(METRICS):
            f["obs_"+k]=obs[:,j];f["null_"+k]=ex[:,j]
            f["resid_"+k]=obs[:,j]-ex[:,j];f["chain_delta_"+k]=a[:,j]-b[:,j]
            f["uniform_resid_"+k]=obs[:,j]-unif[j]
        out.append(f)
    flow.update(simulated_strata=len(out),mean_trade_change_rate=float(np.mean(rates)) if rates else None,
                full_stratum_plant_count_range=[min(nrows),max(nrows)] if nrows else None,
                full_stratum_visitor_count_range=[min(nspecies),max(nspecies)] if nspecies else None)
    if not out:return {"flow":flow,"panels":{}}
    f=pd.concat(out,ignore_index=True)
    flow.update(simulated_carrier_units=len(f),moved_carrier_units=int(f.moved.sum()),
        carrier_degree_ge3=int(f.degree.ge(3).sum()),focal_movable_strata=int(f.loc[f.stratum_moved,"network"].nunique()))
    panels={}
    # Primary shares at >=1, rarefied breadth on >=3. Keep original roster,
    # and separately show only strata with recorded focal moves in >=1 chain.
    for label,q,metrics in [("all_shares",f.degree.ge(1),METRICS[2:]),("rare3",f.degree.ge(3),METRICS)]:
        for moving in (False,True):
            zz=f[q&(f.stratum_moved if moving else True)]
            p={}
            for contrast in CONTRASTS:
                for mincell in (1,2):
                    p[contrast+"__min"+str(mincell)]=evaluate_panel(zz,contrast,mincell,metrics)
            panels[label+("__movable_strata" if moving else "__all_strata")]={"roster":support(zz),"contrasts":p}
    return {"flow":flow,"panels":panels}
def test():
    rows=[{0,1},{1,2},{0,2},{3}]
    rng=np.random.default_rng(11);old=[len(x) for x in rows];c=margins(rows,4)
    for _ in range(200):trade(rows,rng)
    assert old==[len(x) for x in rows] and np.array_equal(c,margins(rows,4))
    assert abs(rare3(np.array([2,1]))-2)<1e-12
    assert abs(rare3(np.array([4,1]))-1.6)<1e-12
    g=np.array([0,1,2,3]);o=np.array([0,1,2,3]);b=np.zeros(4,int)
    x,y,a,b,m,r=simulate([{0,1},{0,1}], [0,1],g,o,b,np.random.default_rng(1))
    assert np.allclose(x,y) and not m.any()
    print("DOPI_MARGIN_NULL_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);tax,ta=taxonomy(d)
    assert flow["eligible_named_rows"]==147313 and ta["known_group"]==ta["known_order"]==ta["visitor_labels"]==2799
    ledger=pd.read_csv(a.ledger,dtype=str);tt={k:traits(ledger,k=="high_only")[0] for k in ("direct_high_medium","high_only")}
    report={"status":"exploratory_fixed_margin_opportunity","source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
        "flow":flow,"taxonomy":ta,"design":{"chains":CHAINS,"draws_per_chain":DRAWS,"burn_attempts_per_row":BURN_PER_ROW,"thin_attempts_per_row":THIN_PER_ROW,"seed":SEED},
        "warning":"Observed opportunity proxy only; fixed row and column incidence margins; candidate pool includes unmatched trait plants. Curveball chain expectations, no calibrated randomization p-values, no proven mixing. Coarse taxonomic groups not measured functional traits. No actual local absence, equal effort, effective pollination, trait causation or tropical isolation inference. Joint sensitivity ranges descriptive. Study-year pooling changes grain. No Article A change.","scopes":{}}
    for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
        for design in ("site_year","study_year_pooled"):
            for k,tr in tt.items():
                panel=f"{ev}__{design}__{k}"
                q=run_scope(d,tax,tr,es,design);report["scopes"][panel]=q
                print("MARGIN_NULL_PANEL",json.dumps({"panel":panel,"flow":q["flow"],"panels":q["panels"]},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",report)
if __name__=="__main__":main()
