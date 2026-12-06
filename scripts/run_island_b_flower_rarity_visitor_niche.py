"""Plant-level floral rarity and recorded visitor-niche distinctiveness.

Different estimand from pairwise Hamming distance. Reuse original pinned
EuPPollNet intake and B roster; all other plants in a local web define the
observed visitor background, whether or not their floral traits are known.
Never export protected species, profiles, web keys or source identifiers.
"""
import argparse,collections,hashlib,json,traceback
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_flower_visitor_overlap import traits,load_public,prepare,components,sorensen

SEED=20261206
DRAWS=1999
ENDPOINTS=("nearest_other_genus_dissimilarity","private_visitor_fraction")
BINS=("species","genera")
PREDICTORS=("rare_binary","log2_inverse_count")

def rarity(tab):
    sc=collections.Counter(z["profile"] for z in tab.values())
    gc=collections.defaultdict(set)
    for s,z in tab.items():gc[z["profile"]].add(s.split()[0])
    assert len(tab)==2234 and len(sc)==100
    assert sum(n<=2 for n in sc.values())==29 and sum(len(v)<=2 for v in gc.values())==37
    return {s:{"species":sc[z["profile"]],"genera":len(gc[z["profile"]])}
            for s,z in tab.items()}

def metrics(anchor,roster):
    # A recorded partner exclusive to one plant genus may still visit
    # unobserved hosts. No ecological absence or realized niche assumed.
    a=roster[anchor]
    other=[v for s,v in roster.items() if s.split()[0]!=anchor.split()[0]]
    if not other or not a:raise ValueError("empty observed background")
    shared=set().union(*other)
    nearest=1-max(sorensen(a,b) for b in other)
    private=len(a-shared)/len(a)
    return nearest,private

def make_rows(net,tab,mp):
    count=rarity(tab);rows=[];flow=collections.Counter()
    for key,h in net.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        study,year,*_=key
        edges=h[["plant","visitor"]].drop_duplicates()
        if min(edges.plant.nunique(),edges.visitor.nunique())<5:continue
        flow["full_eligible_webs"]+=1
        a=edges.groupby("plant").visitor.agg(frozenset).to_dict()
        if len({s.split()[0] for s in a})<2:continue
        names=sorted(set(a)&set(tab))
        if names:flow["webs_with_trait_anchors"]+=1
        for s in names:
            u,v=metrics(s,a)
            z=tab[s]
            rows.append((key,study,int(year),mp[study],bool(h.broad.iloc[0]),
                         s,s.split()[0],z["profile"],len(a[s]),z["retained"],
                         count[s]["species"],count[s]["genera"],u,v))
    fields=["web","study","year","component","broad","plant","genus","profile",
            "degree","retained","count_species","count_genera",*ENDPOINTS]
    return pd.DataFrame(rows,columns=fields),dict(flow)

def support(q):
    return {"webs":int(q.web.nunique()),"components":int(q.component.nunique()),
            "studies":int(q.study.nunique()),"species":int(q.plant.nunique()),
            "genera":int(q.genus.nunique()),"plant_web_rows":len(q),
            "profiles":int(q.profile.nunique())}

def enough(s):
    return all(s[k]>=v for k,v in (("webs",30),("components",10),("species",50),
                                   ("genera",20),("plant_web_rows",100)))

def panel(q,b,predictor,weight,genus_fixed):
    x=q.copy()
    col="count_"+b
    x["rare"]=x[col].le(2)
    x["x"]=x.rare.astype(float) if predictor=="rare_binary" else -np.log2(x[col].astype(float))
    keys=["web","degree"]+(["genus"] if genus_fixed else [])
    # Exact within-web focal recorded degree and optional within-genus
    # variation. Only strata with at least two distinct predictor values.
    x=x[x.groupby(keys).x.transform("nunique").ge(2)].copy()
    s=support(x);rs=support(x[x.rare])
    out={"status":"insufficient_support","support":s,"rare_support":rs,
         "matched_strata":int(x[keys].drop_duplicates().shape[0])}
    if not enough(s):return out
    if predictor=="rare_binary" and (rs["species"]<10 or rs["profiles"]<5 or rs["components"]<10 or rs["webs"]<30):
        return out
    # Coherent plant identity recurring in many webs receives inverse
    # recurrence weight in a fixed sensitivity, never a new trait value.
    x["w"]=1./x.plant.map(x.plant.value_counts()).astype(float) if weight=="inverse_plant_recurrence" else 1.
    # Within-stratum weighted means. Then equal stratum within web, equal
    # web within study-year, equal year/study within provenance component.
    # Slopes are pooled cross-products under that hierarchy, not the mean
    # of unstable per-stratum slopes.
    x["wx"]=x.w*x.x
    for t in ENDPOINTS:x["w_"+t]=x.w*x[t]
    den=x.groupby(keys).w.transform("sum")
    x["dx"]=x.x-x.groupby(keys).wx.transform("sum")/den
    x["xx"]=x.w*x.dx*x.dx
    for t in ENDPOINTS:
        dy=x[t]-x.groupby(keys)["w_"+t].transform("sum")/den
        x["xy_"+t]=x.w*x.dx*dy
    x["w0"]=x.w
    c=["xx"]+["xy_"+t for t in ENDPOINTS]
    h=x.groupby(["component","study","year",*keys],sort=True,as_index=False)[c+["w0"]].sum()
    h[c]=h[c].div(h.w0,axis=0)
    for k in (["component","study","year","web"],["component","study","year"],["component","study"],["component"]):
        h=h.groupby(k,sort=True,as_index=False)[c].mean()
    v=h[c].to_numpy(float);n=len(v)
    assert n==s["components"] and (v[:,0]>0).all()
    est=v[:,1:].sum(0)/v[:,0].sum()
    rng=np.random.default_rng(SEED)
    w=rng.multinomial(n,np.full(n,1/n),size=DRAWS)
    boot=(w@v[:,1:])/(w@v[:,0])[:,None]
    loo=(v[:,1:].sum(0)-v[:,1:])/(v[:,0].sum()-v[:,0])[:,None]
    out.update(status="descriptive_estimable",predictor_units="rare minus nonrare" if predictor=="rare_binary" else "one halving of reference profile count",
       estimates={t:{"estimate":float(est[j]),"interval":np.quantile(boot[:,j],[.025,.975]).tolist(),
          "leave_component_range":[float(loo[:,j].min()),float(loo[:,j].max())]} for j,t in enumerate(ENDPOINTS)})
    return out

def fixture():
    a={"a a":{"u","v"},"a b":{"u"},"b b":{"v","w"},"c c":{"w"}}
    assert np.allclose(metrics("a a",a),(.5,.5))
    # Other genus only; all background plants need not have trait data.
    assert np.allclose(metrics("b b",a),(1-2/3,0.))
    rows=[]
    for i in range(30):
        for j in range(2):
            rows.append(dict(web=i,study=i,year=2020,component=i,plant=f"g{i*2+j} a",genus=f"g{i*2+j}",
             profile=(str(j),),degree=2,count_species=2 if j else 8,count_genera=2 if j else 8,
             nearest_other_genus_dissimilarity=.5+.1*j,private_visitor_fraction=.2+.2*j))
    q=pd.DataFrame(rows)
    # Fixed primary row count remains a gate. Extend fixture to 120.
    q=pd.concat([q,q.assign(web=q.web+30)],ignore_index=True)
    a=panel(q,"species","log2_inverse_count","equal_plant_web",False)
    assert a["status"]=="descriptive_estimable"
    assert np.allclose([a["estimates"][k]["estimate"] for k in ENDPOINTS],[.05,.1])
    assert panel(q,"species","rare_binary","equal_plant_web",False)["status"]=="insufficient_support"
    assert panel(q,"species","log2_inverse_count","equal_plant_web",True)["status"]=="insufficient_support"
    print("Other-genus background, exact matching and fixed support fixtures passed")

def run(root,v1,work):
    tab,ts=traits(root,v1);pins=load_public(work)
    raw=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
    meta=pd.read_csv(work/"Metadata.csv",dtype=str).fillna("")
    mp=components(meta);net,flow=prepare(raw,meta)
    r,rf=make_rows(net,tab,mp)
    out={"status":"plant_rarity_recorded_visitor_distinctiveness_not_function",
         "source_pins":pins,"trait_support":ts,"network_intake":flow,"plant_intake":rf,
         "candidate_support":support(r),"candidate_rare_support":{b:support(r[r["count_"+b].le(2)]) for b in BINS},
         "gates":{"webs":30,"components":10,"species":50,"genera":20,"plant_web_rows":100,
                  "binary_rare_species":10,"binary_rare_profiles":5,"binary_rare_components":10,"binary_rare_webs":30},
         "bootstrap_draws":DRAWS,"new_trait_or_origin_labels":0,"protected_identifiers_exported":False,
         "panels":[],"limits":"Observed European visitor sets, not ecological absence or functional service. Full recorded local background includes plants without floral traits; nearest and private endpoints exclude congeners. Exact web-degree matching controls recorded visitor richness, not detection, plant abundance, phenology or evolutionary history. Continuous scarcity is a separate graded estimand, not rescue of the previous rare-pair or binary support gate. Nested panels are not independent."}
    for protocol in ("broad","inclusive"):
        base=r[r.broad] if protocol=="broad" else r
        for roster in ("original","concordant"):
            q=base[base.retained] if roster=="concordant" else base
            for b in BINS:
                for predictor in PREDICTORS:
                    for weight in ("equal_plant_web","inverse_plant_recurrence"):
                        for gf in (False,True):
                            y=panel(q,b,predictor,weight,gf)
                            out["panels"].append(dict(protocol=protocol,roster=roster,rarity=b,
                                predictor=predictor,weight=weight,within_genus=gf,**y))
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","work","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.work)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            assert q["protected_identifiers_exported"] is False and len(q["panels"])==64
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__)
        last=next((x for x in reversed(fs) if Path(x.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Plant rarity bridge stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
