"""Targeted, outcome-selected follow-up of the northern tube-depth signal.
Replay the parent primary coefficients before fitting any new model.
Cross-fitted genus reference decomposition, plant-richness confounding and
a direct North–Tropical contrast; no evolutionary or causal interpretation.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
import requests
import marshall_bee_richness_bridge as b

PARENT_SHA="d3a525d3734eb688faf5774c4fb297fcd30b8e0c552e241dae9311a0ff040b69"
END="shallow_open_tube"
REGIONS=b.REGIONS
N_EXPECT={"northern_midlatitude":88,"tropical":115}

def load(a):
    for k,h in b.LOCK.items():
        if b.digest(getattr(a,k))!=h:raise ValueError("protected source hash mismatch "+k)
    a.work.mkdir(parents=True,exist_ok=True)
    r=requests.get(b.URL,timeout=(30,60));r.raise_for_status();j=r.json()
    assert j["doi"]==b.DOI and str(j["id"])=="23222636"
    z=a.work/"Data.zip"
    b.get({x["key"]:x for x in j["files"]}["Data.zip"]["links"]["self"],z,300_000_000)
    assert b.digest(z)==b.DATA_SHA
    b.extract(z,a.work/"data")
    root=a.work/"data"/"Data"
    g=gpd.read_file(root/"islands.shp")
    c,_=b.read_public_csv(root/"islandspecieslist.csv")
    m,_=b.read_public_csv(root/"model_table.csv")
    assert len(g)==309 and len(c)==11424 and len(m)==305
    m,tab=b.audit_tables(g,c,m);assert tab["model_eligible"]==289
    geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
    flora=pd.read_csv(a.flora,dtype=str,usecols=["island_id","accepted_species","origin_status"])
    ledger=pd.read_csv(a.ledger,dtype=str)
    assert len(geo)==8264 and geo.island_id.is_unique and len(flora)==1039757 and flora.island_id.nunique()==4505
    assert not flora.duplicated(["island_id","accepted_species"]).any()
    gd=a.work/"gshhg";gd.mkdir(exist_ok=True)
    target,ta=b.polygons(geo,gd);assert ta["exact_polygon_ids"]==8264
    q=b.pairs(g,target);assert len(q)==468
    for t in b.THRESHOLDS:
        assert len(b.unique(q,t))==b.EXPECTED[t]
    z=b.strict_unique(q,.9,g).merge(m[m.model_eligible][["sid","FinalRichNat","n_records","Cov","coverage_adj","Archipelago","Angi.Isl.Nat"]],on="sid",validate="one_to_one")
    assert len(z)==225
    return z.merge(geo,on="island_id",validate="one_to_one"),flora,ledger,geo

def replay(d,parent):
    rows=[x for x in parent["panels"] if x["panel"]=="primary"]
    assert len(rows)==22
    for p in rows:
        z=d[d.analysis_regime.eq(p["region"])]
        r=b.estimate(z,p["endpoint"],"primary",10,"published",False,False,p["sc_conditioned"])
        for k in ("n","blocks","status"):assert r[k]==p[k],(p["endpoint"],k)
        for k in ("beta","se","p"):
            assert np.isclose(r[k],p[k],atol=1e-10,rtol=1e-8),(p["endpoint"],k)
    return len(rows)

def depth_rows(flora,ledger,geo,scope):
    f=flora if scope!="literal_native" else flora[flora.origin_status.eq("native")]
    trait,states=b.ATOMIC[END]
    v=ledger[ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high"] if scope=="high_only" else ["high","medium"])&ledger.trait_name.eq(trait)].copy()
    v["normalized_value"]=v.normalized_value.str.strip()
    v=v[v.normalized_value.isin(states)][["accepted_species","normalized_value"]].copy()
    assert v.accepted_species.is_unique
    v["y"]=v.normalized_value.isin(b.POS[END]).astype(float)
    v["genus"]=v.accepted_species.str.split().str[0]
    j=f[["island_id","accepted_species"]].merge(v[["accepted_species","genus","y"]],on="accepted_species",validate="many_to_one")
    j=j.merge(geo[["island_id","analysis_regime","spatial_block"]],on="island_id",validate="many_to_one").dropna(subset=["spatial_block","analysis_regime"])
    return j

def reference_components(j,targets,embargo=False):
    # Donor pool: unique scored species on OTHER spatial blocks in the same
    # region, including own-flora islands not in the bee match.
    # Embargo additionally excludes every species recorded in the target block.
    # For an unseen genus, use the donor-wide species mean; report fallback.
    out=[]
    for region,z in targets.groupby("analysis_regime"):
        pool=j[j.analysis_regime.eq(region)]
        for block,u in z.groupby("spatial_block"):
            test=pool[pool.island_id.isin(u.island_id)].copy()
            donor=pool[~pool.spatial_block.eq(block)].drop_duplicates("accepted_species")
            if embargo:
                excluded=pool.loc[pool.spatial_block.eq(block),"accepted_species"]
                donor=donor[~donor.accepted_species.isin(excluded)]
            if donor.empty:raise ValueError("no independent donor pool")
            ref=donor.groupby("genus").y.mean()
            test["known"]=test.genus.isin(ref.index)
            test["r"]=test.genus.map(ref).fillna(donor.y.mean())
            test["res"]=test.y-test.r
            c=test.groupby("island_id").agg(observed=("y","mean"),weighted_ref=("r","mean"),residual=("res","mean"),reference_coverage=("known","mean"),carrier_n=("y","size"))
            c["entry"]=test.drop_duplicates(["island_id","genus"]).groupby("island_id").r.mean()
            c["loading"]=c.weighted_ref-c.entry
            assert np.max(np.abs(c.observed-c.entry-c.loading-c.residual))<1e-12
            out.append(c.reset_index())
    ans=pd.concat(out,ignore_index=True)
    assert ans.island_id.is_unique
    return ans

def prepare(d,minimum=10,conditional=False):
    d=d[d[END+"_n"].ge(minimum)].copy()
    if conditional:d=d[d.self_compatibility_n.ge(minimum)].copy()
    d["bee"]=np.log10(d.FinalRichNat+1)
    d["effort"]=np.log10(d.coverage_adj.where(d.coverage_adj.ge(0))+.01)
    d["raw_effort"]=np.log10(d.n_records.where(d.n_records.ge(0))+1)
    d["sc"]=d.self_compatibility_y
    d["own_richness"]=np.log10(d.flora_n+1)
    n=pd.to_numeric(d["Angi.Isl.Nat"],errors="coerce")
    d["published_plant_richness"]=np.log10(n.where(n.ge(0))+1)
    d["plant_n"]=np.log(d[END+"_n"])
    d["plant_coverage"]=d[END+"_n"]/d.flora_n
    return d

def cols_for(conditional):
    return [b.DIST,*b.COV,"effort"]+(["sc"] if conditional else [])+["bee"]

def model(d,y,cols):
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,y,"spatial_block"])
    x=b.design(d,cols) if len(d) else None
    if x is None:return {"status":"constant_or_empty","n":len(d),"blocks":int(d.spatial_block.nunique())}
    return b.fit(x,d[y].to_numpy(float),d.spatial_block.to_numpy(str),x.shape[1]-1)

def decomposition(d,component,conditional):
    d=prepare(d,conditional=conditional).merge(component,on="island_id",validate="one_to_one")
    assert np.allclose(d.observed,d[END+"_y"],atol=1e-12)
    assert np.array_equal(d.carrier_n,d[END+"_n"])
    cols=cols_for(conditional)
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=cols+["observed","entry","loading","residual","spatial_block"])
    coverage={"mean":float(d.reference_coverage.mean()) if len(d) else None,
              "min":float(d.reference_coverage.min()) if len(d) else None,
              "n_ge80":int(d.reference_coverage.ge(.8).sum())}
    fits={k:model(d,k,cols) for k in ("observed","entry","loading","residual")}
    if all(x["status"]=="fit" for x in fits.values()):
        assert abs(fits["observed"]["beta"]-sum(fits[k]["beta"] for k in ("entry","loading","residual")))<1e-10
    # Inadequate donor overlap is reported, not silently dropped to improve a result.
    return {"n":len(d),"blocks":int(d.spatial_block.nunique()),"reference_coverage":coverage,
            "adequate_reference":bool(len(d) and coverage["mean"]>=.8 and coverage["min"]>=.5),"components":fits}

def richness_sensitivity(d,conditional):
    d=prepare(d,conditional=conditional);cols=cols_for(conditional)
    y=END+"_y"
    results=[]
    for label,extras in [("own_flora",["own_richness"]),("published_native_angiosperms",["published_plant_richness"]),
                         ("own_flora_plus_coverage",["own_richness","plant_coverage"]),
                         ("published_plus_raw_effort",["published_plant_richness","raw_effort"])]:
        use=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,*extras,y,"spatial_block"])
        base=model(use,y,cols)
        adj=model(use,y,cols[:-1]+extras+["bee"])
        results.append({"label":label,"matched_base":base,"adjusted":adj})
    return results

def regional_contrast(d,conditional,common):
    d=prepare(d,conditional=conditional);cols=cols_for(conditional);y=END+"_y"
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,y,"spatial_block"])
    d=d[d.analysis_regime.isin(REGIONS)]
    bounds={}
    for c in (["bee",b.DIST] if common else []):
        q=[d.loc[d.analysis_regime.eq(r),c].quantile([.05,.95]).to_numpy() for r in REGIONS]
        lo=max(x[0] for x in q);hi=min(x[1] for x in q)
        bounds[c]=[float(lo),float(hi)]
    for c,(lo,hi) in bounds.items():d=d[d[c].between(lo,hi)]
    ns={r:{"n":int(d.analysis_regime.eq(r).sum()),"blocks":int(d.loc[d.analysis_regime.eq(r),"spatial_block"].nunique())} for r in REGIONS}
    out={"common_support":common,"bounds":bounds,"regional_support":ns}
    if any(x["n"]<50 or x["blocks"]<10 for x in ns.values()):return out|{"status":"insufficient_support"}
    x=b.design(d,cols)
    if x is None:return out|{"status":"constant_predictor"}
    t=d.analysis_regime.eq("tropical").to_numpy(float)
    x=np.column_stack([x,x*t[:,None]])
    return out|b.fit(x,d[y].to_numpy(float),d.spatial_block.to_numpy(str),x.shape[1]-1)

def self_test():
    # Reference training must exclude every island in the target block.
    j=pd.DataFrame({"island_id":["i","i","j","j","k","k"],"accepted_species":["A a","B b","A c","B d","A a","B e"],
        "genus":["A","B","A","B","A","B"],"y":[1.,0.,0.,1.,1.,1.],
        "analysis_regime":["tropical"]*6,"spatial_block":["1","1","2","2","3","3"]})
    t=j.iloc[[0]][["island_id","analysis_regime","spatial_block"]]
    a=reference_components(j,t).iloc[0]
    assert a.observed==.5 and a.weighted_ref==.75 and a.residual==-.25
    e=reference_components(j,t,True).iloc[0]
    assert e.weighted_ref==.5 and e.residual==0
    assert np.isclose(a.observed,a.entry+a.loading+a.residual)
    print("MARSHALL_TUBE_DECOMPOSITION_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test();return
    assert b.digest(a.parent)==PARENT_SHA
    parent=json.loads(a.parent.read_text())
    matches,flora,ledger,geo=load(a)
    frames={s:b.counts(flora,ledger,s) for s in ("all_recorded","high_only","literal_native")}
    d=matches.merge(frames["all_recorded"],on="island_id",validate="one_to_one")
    n_replayed=replay(d,parent)
    rows=[];rich=[];contrasts=[]
    for scope,f in frames.items():
        z=matches.merge(f,on="island_id",validate="one_to_one")
        z=z[z.analysis_regime.isin(REGIONS)]
        eligible=z[z[END+"_n"].ge(10)][["island_id","analysis_regime","spatial_block"]]
        j=depth_rows(flora,ledger,geo,scope)
        for embargo in (False,True):
            c=reference_components(j,eligible,embargo)
            for region in REGIONS:
                for conditional in (False,True):
                    r=decomposition(z[z.analysis_regime.eq(region)],c,conditional)
                    rows.append({"scope":scope,"region":region,"sc_conditioned":conditional,"species_embargo":embargo}|r)
        for region in REGIONS:
            for conditional in (False,True):
                rich.append({"scope":scope,"region":region,"sc_conditioned":conditional,
                             "models":richness_sensitivity(z[z.analysis_regime.eq(region)],conditional)})
        for conditional in (False,True):
            for common in (False,True):
                contrasts.append({"scope":scope,"sc_conditioned":conditional}|regional_contrast(z,conditional,common))
    # Two selected northern residual tests form the primary post-hoc family.
    primary=[r for r in rows if r["scope"]=="all_recorded" and not r["species_embargo"] and r["region"]=="northern_midlatitude"]
    tests=[]
    for r in primary:
        x=r["components"]["residual"].copy()
        if not r["adequate_reference"]:x["status"]="inadequate_reference"
        tests.append(x)
    b.holm(tests)
    for r,x in zip(primary,tests):r["residual_holm2"]=x["holm_p"]
    primary_contrast=[r for r in contrasts if r["scope"]=="all_recorded" and r["common_support"]]
    b.holm(primary_contrast)
    result={"parent_sha256":PARENT_SHA,"primary_replayed":n_replayed,
       "source_doi":b.DOI,"source_hash":b.DATA_SHA,"protected_parent_hashes":b.LOCK,
       "decomposition":rows,"richness_sensitivity":rich,"regional_contrast":contrasts,
       "warning":"Outcome-selected exploratory follow-up. Genus entry+loading+residual is an exact descriptive accounting of assemblage slopes; donors are other spatial blocks, not historical mainland source pools. Species embargo is a fallback-sensitive test, not independent validation. Genus is a taxonomic proxy, not phylogeny. Residual can reflect within-genus sorting, not within-species evolution. Richness conditioning may control a mediator. No causal claims, manuscript promotion, or gate relaxation."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("MARSHALL_TUBE_REPLAY "+str(n_replayed),flush=True)
    for k in ("decomposition","richness_sensitivity","regional_contrast"):
        for r in result[k]:print("MARSHALL_TUBE_"+k.upper()+" "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
