"""Own direct floral traits x external recorded visitor portfolios.
Exploratory functional calibration, not an isolation or causal test.
Anonymous aggregate receipts only; protected inputs remain in runner.
"""
import argparse,hashlib,json,math,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from wol_same_plant_network_contrast import META,BULK,read_csv,name,prepare_edges,geoassign
from hawkmoth_global_gbif_collect import get,polygons,dump
from hawkmoth_historical_doi_regional_pool import continents
from chapter1_flower_axis_decoupling import LOCK,digest,trait_pairs

META_SHA="f0109a68510bf347006aa97582dd448d94daf29b91b9061e7d1c2a88850856f3"
EDGE_SHA="1cf75c52a7d9a1475ebf9fdd76e6a14b537edea4badb45bc81a225c7c50d442b"
ARCHIVE_PREVIOUS="0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6"
BEES=set("apidae andrenidae colletidae halictidae megachilidae melittidae stenotritidae".split())
BUTTERFLIES=set("papilionidae pieridae nymphalidae lycaenidae riodinidae hesperiidae hedylidae".split())
BIRD_ORDERS=set("passeriformes apodiformes psittaciformes columbiformes piciformes cuculiformes".split())
GUILDS=("bee","butterfly","moth","fly","beetle","bird","other_hymenoptera","other_order")
MISSING={"","na","n/a","unknown","none","unidentified","nan","ni","not identified"}
SEED=20261203
DRAWS=499
def guild(order,family):
    if order in MISSING:return None
    if order=="hymenoptera":return "bee" if family in BEES else (None if family in MISSING else "other_hymenoptera")
    if order=="lepidoptera":return "butterfly" if family in BUTTERFLIES else (None if family in MISSING else "moth")
    if order=="diptera":return "fly"
    if order=="coleoptera":return "beetle"
    if order in BIRD_ORDERS:return "bird"
    return "other_order"
def taxonomy(t):
    assert {"species","kingdom","order","family","rank","networks"}.issubset(t.columns)
    x=t.copy()
    x["visitor"]=x.species.map(name)
    x=x[x.visitor.notna()].copy()
    for k in ("kingdom","order","family","rank"):x[k]=x[k].str.strip().str.casefold()
    # Exact source names; conflicting taxonomy is never forced to a guild.
    x=x[["visitor","kingdom","order","family","rank"]].drop_duplicates()
    bad=x.visitor.duplicated(keep=False)
    audit={"binomial_taxonomy_rows":len(x),"conflicting_labels":int(x.loc[bad,"visitor"].nunique()),
           "rank_labels":x["rank"].value_counts().to_dict(),"kingdom_labels":x.kingdom.value_counts().to_dict()}
    x=x[~bad&x.kingdom.eq("animals")].copy()  # exact Web of Life source kingdom label
    x["guild"]=[guild(o,f) for o,f in zip(x.order,x.family)]
    x.loc[x.order.isin(MISSING),"order"]=None
    audit["known_order_labels"]=int(x.order.notna().sum())
    audit["known_guild_labels"]=int(x.guild.notna().sum())
    return x[["visitor","order","guild"]],audit
def rare(counts,k=3):
    n=int(sum(counts))
    if n<k:return np.nan
    d=math.comb(n,k)
    return float(sum(1-(math.comb(n-int(c),k)/d if n-int(c)>=k else 0) for c in counts))
def portfolios(inc,tax):
    j=inc.merge(tax,on="visitor",how="left",validate="many_to_one")
    rows=[]
    for (net,p),z in j.groupby(["network","plant"],sort=True):
        n=z.visitor.nunique()
        a=z.order.value_counts();b=z.guild.value_counts()
        row={"network":net,"plant":p,"degree":n,"log_degree":math.log1p(n),
             "order_coverage":int(a.sum())/n,"guild_coverage":int(b.sum())/n,
             "known_order_partners":int(a.sum()),"known_guild_partners":int(b.sum()),
             "order_breadth":len(a),"guild_breadth":len(b),
             "order_rare3":rare(a),"guild_rare3":rare(b)}
        for g in GUILDS:row["share_"+g]=float(b.get(g,0)/b.sum()) if b.sum() else np.nan
        rows.append(row)
    return pd.DataFrame(rows)
def traits(ledger,high):
    v=trait_pairs(ledger,high).reset_index()
    v["plant"]=v.accepted_species.map(name)
    v=v[v.plant.notna()].copy()
    bad=v.plant.duplicated(keep=False)
    audit={"valid_binomial_trait_rows":len(v),"ambiguous_normalized_labels":int(v.loc[bad,"plant"].nunique())}
    return v.loc[~bad,["plant","genus","A","O"]],audit

def support(z):
    return {"units":len(z),"species":int(z.plant.nunique()),"genera":int(z.genus.nunique()),
            "networks":int(z.network.nunique()),"references":int(z.ref.nunique())}
def evaluate(z,endpoint,contrast,mincell,within_genus=False,draws=DRAWS):
    # Contrasts fixed before data: within depth radial-bilateral; four-cell
    # interaction compares deep-minus-shallow symmetry effects in same network.
    cells={"deep_radial_minus_bilateral":[(1,0,1),(0,0,-1)],
           "shallow_radial_minus_bilateral":[(1,1,1),(0,1,-1)],
           "deep_minus_shallow_symmetry":[(1,0,1),(0,0,-1),(1,1,-1),(0,1,1)]}[contrast]
    group=["network","genus"] if within_genus else ["network"]
    blocks=[];parts=[]
    for key,g in z.groupby(group,sort=True):
        ix=[g.index[(g.A==a)&(g.O==o)].to_numpy() for a,o,_ in cells]
        if min(map(len,ix))<mincell:continue
        blocks.append((str(g.network.iloc[0]),str(g.ref.iloc[0]),ix));parts.extend(np.concatenate(ix))
    if not parts:return {"status":"no_comparable_strata","units":0,"species":0,"genera":0,"networks":0,"references":0}
    keep=z.loc[sorted(set(parts))];rep=support(keep)
    rep.update(strata=len(blocks),minimum_per_cell=mincell,contrast=contrast)
    # Each stratum equal within network, each network equal within reference,
    # each reference equal. Genus-weight sensitivity keeps carriers fixed.
    ref=sorted({b[1] for b in blocks})
    net=sorted({b[0] for b in blocks})
    ri={r:i for i,r in enumerate(ref)};ni={n:i for i,n in enumerate(net)}
    bnet=np.array([ni[b[0]] for b in blocks])
    nref=np.array([ri[next(b[1] for b in blocks if b[0]==n)] for n in net])
    nb=np.bincount(bnet);nn=np.bincount(nref)
    y=z[endpoint].to_numpy(float)
    gcode=pd.factorize(z.genus,sort=True)[0]
    def run(w):
        v=np.array([sum(s*np.average(y[i],weights=w[i]) for i,(_,_,s) in zip(b[2],cells)) for b in blocks])
        nmean=np.bincount(bnet,weights=v)/nb
        return np.bincount(nref,weights=nmean)/nn
    a=run(np.ones(len(z)))
    rep.update(estimate=float(a.mean()),positive_references=int((a>0).sum()),negative_references=int((a<0).sum()),
               status="descriptive_support_pass" if len(ref)>=10 and rep["species"]>=20 else "insufficient_support_descriptive_only")
    if len(ref)>1:rep["delete_reference_range"]=[float((a.sum()-a.max())/(len(a)-1)),float((a.sum()-a.min())/(len(a)-1))]
    if rep["status"]=="descriptive_support_pass" and draws:
        rng=np.random.default_rng(SEED);d=[];rg=[]
        for _ in range(draws):
            w=rng.exponential(1,int(gcode.max()+1))[gcode]
            sample=rng.integers(len(ref),size=len(ref))
            d.append(float(run(w)[sample].mean()));rg.append(float(a[sample].mean()))
        rep["joint_genus_reference_sensitivity_range"]=np.quantile(d,[.025,.975]).tolist()
        rep["reference_resample_range"]=np.quantile(rg,[.025,.975]).tolist()
    return rep
def analyse(frame):
    out={}
    for scope,ff in [("all",frame),("tropical_latitude",frame[frame.lat.abs().le(23.5)]),
                     ("nominal_tropical_island",frame[frame.side.eq("island")&frame.lat.abs().le(23.5)])]:
        # Degree on all matched named-partner units; common cohort for degree
        # and guild/order breadth at fixed 3 known visitors.
        sets={"all_degree":(ff,["log_degree"]),
              "known80_rare3":(ff[ff.guild_coverage.ge(.8)&ff.order_coverage.ge(.8)&ff.known_order_partners.ge(3)&ff.known_guild_partners.ge(3)],["log_degree","guild_rare3","order_rare3"]),
              "complete_rare3":(ff[ff.guild_coverage.eq(1)&ff.order_coverage.eq(1)&ff.known_order_partners.ge(3)&ff.known_guild_partners.ge(3)],["log_degree","guild_rare3","order_rare3"])}
        for label,(z,ys) in sets.items():
            z=z.reset_index(drop=True)
            x={"roster":support(z),"cells":{f"radial{a}_shallow{o}":support(g) for (a,o),g in z.groupby(["A","O"])},"contrasts":{}}
            for endpoint in ys:
                for contrast in ("deep_radial_minus_bilateral","shallow_radial_minus_bilateral","deep_minus_shallow_symmetry"):
                    for mincell,within in ((1,False),(2,False),(1,True)):
                        key=f"{endpoint}__{contrast}__min{mincell}"+("__within_genus" if within else "")
                        # Fast fixed design; bootstrap only primary and min2 if supported.
                        x["contrasts"][key]=evaluate(z,endpoint,contrast,mincell,within)
            out[scope+"__"+label]=x
    return out
def test():
    t=pd.DataFrame({"species":["Apis mellifera","Rosa canina"],"kingdom":["Animals","Plants"],"order":["Hymenoptera","Rosales"],"family":["Apidae","Rosaceae"],"rank":["species","species"],"networks":["x","x"]})
    tx,au=taxonomy(t);assert len(tx)==1 and tx.guild.iloc[0]=="bee" and au["known_order_labels"]==1
    assert abs(rare([2,1],3)-2)<1e-12 and abs(rare([4,1],3)-1.6)<1e-12
    assert guild("hymenoptera","apidae")=="bee" and guild("lepidoptera","") is None
    d=pd.DataFrame({"network":["n"]*4,"ref":["r"]*4,"plant":["a a","b b","c c","d d"],"genus":["a","b","c","d"],"A":[1,0,1,0],"O":[0,0,1,1],"y":[4,1,3,2]})
    assert evaluate(d,"y","deep_minus_shallow_symmetry",1)["estimate"]==2
    print("WOL_FLORAL_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","geography","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"] and digest(a.geography)==LOCK["geography"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    get(META,a.work/"networks.csv",30_000_000);assert digest(a.work/"networks.csv")==META_SHA
    m=read_csv((a.work/"networks.csv").read_bytes())
    m=m[m.interaction_type.str.strip().str.casefold().eq("pollination")].rename(columns={"reference":"ref","latitude":"lat","longitude":"lon"})
    for k in ("lat","lon"):m[k]=pd.to_numeric(m[k],errors="coerce")
    m=m[m.lat.between(-90,90)&m.lon.between(-180,180)&~(m.lat.eq(0)&m.lon.eq(0))&~m.ref.str.strip().str.casefold().isin(MISSING)][["network","ref","lat","lon"]].copy()
    assert len(m)==175 and m.network.is_unique
    get(BULK,a.work/"wol.zip",350_000_000)
    arch=digest(a.work/"wol.zip")
    with zipfile.ZipFile(a.work/"wol.zip") as z:
        assert z.testzip() is None
        eb=z.read("interactions.csv");assert hashlib.sha256(eb).hexdigest()==EDGE_SHA
        tb=z.read("species.csv");assert hashlib.sha256(tb).hexdigest()=="77cd3b16a224ddfca3af2fb80a89bb322f7e8a57778e63487e0ce67751195a2d"
        e=read_csv(eb);t=read_csv(tb)
    inc,screen=prepare_edges(e,set(m.network));assert len(inc)==33412
    tax,ta=taxonomy(t);assert ta["known_order_labels"]>0 and ta["known_guild_labels"]>0
    port=portfolios(inc,tax)
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    isl,gr=polygons(geo,a.work);assert gr["exact_polygon_ids"]==8264
    assigned=geoassign(m,geo,isl,continents(a.work))
    assert len(assigned)==149
    m=m.merge(assigned[["network","side"]],on="network",how="left",validate="one_to_one")
    port=port.merge(m,on="network",validate="many_to_one")
    ledger=pd.read_csv(a.ledger,dtype=str)
    report={"scope":"exploratory WOL visitor breadth calibration of frozen own-flora species traits",
      "source_hashes":{"metadata":META_SHA,"edges":EDGE_SHA,"archive":arch,"archive_matches_previous_bytes":arch==ARCHIVE_PREVIOUS,"taxonomy":hashlib.sha256(tb).hexdigest(),"ledger":LOCK["ledger"],"geography":LOCK["geography"]},
      "edge_screen":screen,"taxonomy_audit":ta,"portfolio_support":{"units":len(port),"plants":int(port.plant.nunique()),"networks":int(port.network.nunique()),"references":int(port.ref.nunique()),"median_guild_coverage":float(port.guild_coverage.median())},
      "scopes":{},"warning":"Recorded named visitor richness and coarse taxonomic group richness, conditional on exact syntactic names; no effective pollination, detectability correction, causal isolation, local phenotype or dispersal inference. Reference/genus multiplier ranges are sensitivity distributions, not calibrated CIs. No p-values. No manuscript change."}
    for high in (False,True):
        tr,au=traits(ledger,high)
        f=port.merge(tr,on="plant",validate="many_to_one")
        key="high_only" if high else "direct_high_medium"
        report["scopes"][key]={"trait_audit":au,"joined":support(f),"matched_named_edges":int(f.degree.sum()),"panels":analyse(f)}
        print("FLORAL_WOL_SUPPORT",json.dumps({"scope":key,"joined":support(f),"matched_named_edges":int(f.degree.sum())}),flush=True)
    dump(a.out/"receipt.json",report)
    for key,q in report["scopes"].items():
        for label,x in q["panels"].items():
            print("FLORAL_WOL_PANEL",json.dumps({"scope":key,"panel":label,**x},allow_nan=False),flush=True)
if __name__=="__main__":main()
