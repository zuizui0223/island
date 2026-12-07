"""DoPI direct floral traits x observed visitor breadth, aggregate-only.
Independent question from island isolation. European archive, not tropical validation.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from hawkmoth_global_gbif_collect import get,dump
from chapter1_flower_axis_decoupling import LOCK,digest
from dopi_same_study_island_guild_support import URL,MD5,COLS,file_md5
from wol_floral_visitor_breadth import name,traits,guild,portfolios,support,GUILDS,SEED,DRAWS,MISSING

SOURCE_SHA="b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
MISS=MISSING|{"not reported","not available"}
CONTRASTS={
 "deep_radial_minus_bilateral":[(1,0,1),(0,0,-1)],
 "shallow_radial_minus_bilateral":[(1,1,1),(0,1,-1)],
 "deep_minus_shallow_symmetry":[(1,0,1),(0,0,-1),(1,1,-1),(0,1,1)]}
def taxonomy(d):
    # Unique positive-record taxon metadata across the eligible source; no
    # external name resolution or missing values treated as biological zeros.
    x=d[["visitor","pollinator_order","pollinator_family"]].drop_duplicates().copy()
    for c in ("pollinator_order","pollinator_family"):
        x[c]=x[c].str.strip().str.casefold()
    x.loc[x.pollinator_order.isin(MISS|{"arachnida","aves","insecta","mammalia","reptilia","collembola"}),"pollinator_order"]=""
    x.loc[x.pollinator_family.isin(MISS),"pollinator_family"]=""
    rows=[];order_conf=family_conf=0
    for v,g in x.groupby("visitor",sort=True):
        oo=sorted(set(g.pollinator_order)-{""})
        ff=sorted(set(g.pollinator_family)-{""})
        if len(oo)>1:order_conf+=1
        if len(ff)>1:family_conf+=1
        o=oo[0] if len(oo)==1 else None
        f=ff[0] if len(ff)==1 else ""
        k=guild(o,f) if o else None
        rows.append((v,o,k))
    a=pd.DataFrame(rows,columns=["visitor","order","guild"])
    return a,{"visitor_labels":len(a),"order_conflicts":order_conf,"family_conflicts":family_conf,
              "known_order":int(a.order.notna().sum()),"known_group":int(a.guild.notna().sum())}
def screen(raw):
    h=pd.read_csv(raw,nrows=0,encoding="utf-8-sig")
    assert set(COLS).issubset(h.columns)
    d=pd.read_csv(raw,usecols=COLS,dtype=str,encoding="utf-8-sig",keep_default_na=False,low_memory=False)
    for c in COLS:d[c]=d[c].str.strip()
    out={"raw_rows":len(d)};assert len(d)==676900
    d=d.drop_duplicates(subset=COLS).copy();out["exact_duplicates_removed"]=out["raw_rows"]-len(d)
    dup=d.record.ne("")&d.record.duplicated(keep=False)
    out["conflicting_id_rows_excluded"]=int(dup.sum())
    d=d[~dup].copy()
    for c in ("latitude","longitude","year","pollination","interactions"):
        d[c+"_num"]=pd.to_numeric(d[c],errors="coerce")
    d["ref"]=d.publication
    d["doi_norm"]=d.doi.str.casefold().str.replace(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)","",regex=True)
    good_doi=~d.doi_norm.isin(MISS)
    conflicts=set(d.loc[good_doi].groupby("ref").doi_norm.nunique().loc[lambda s:s>1].index)
    out["publication_labels_multiple_dois"]=len(conflicts)
    d=d[~d.ref.isin(conflicts)].copy()
    # All/All and direct observation primary; distinguish positive visitor
    # record evidence classes. Unknown numeric count remains a positive
    # documented relation; explicit nonpositive counts are excluded.
    mask=(d.pollinator_survey.str.casefold().eq("all")&d.plant_survey.str.casefold().eq("all")&
          d.methodology.eq("DO")&d.pollination_num.isin([1,2,3])&
          ~d.ref.str.casefold().isin(MISS)&~d.habitat.str.casefold().isin(MISS)&
          d.year_num.between(1800,2026)&d.year_num.mod(1).eq(0)&
          d.latitude_num.between(-90,90)&d.longitude_num.between(-180,180)&
          ~(d.latitude_num.eq(0)&d.longitude_num.eq(0))&
          (d.interactions_num.isna()|d.interactions_num.gt(0)))
    d=d[mask].copy()
    out["eligible_positive_records_before_binomial"]=len(d)
    # Keep the same exact binomial syntax as the WOL calibration.
    d["plant"]=d.plant_species.map(name);d["visitor"]=d.pollinator_species.map(name)
    # Named-only richness; missing or higher-rank names explicitly audited.
    out["unnamed_plant_or_visitor_rows"]=int((d.plant.isna()|d.visitor.isna()).sum())
    d=d.dropna(subset=["plant","visitor"]).copy()
    out["eligible_named_rows"]=len(d);out["eligible_named_plants"]=int(d.plant.nunique())
    out["eligible_named_visitors"]=int(d.visitor.nunique());out["eligible_ref_labels"]=int(d.ref.nunique())
    return d,out
def make_port(d,tax,ev,design):
    x=d[d.pollination_num.isin(ev)].copy()
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    elif design!="study_year_pooled":raise ValueError("unknown design")
    # All/All already restricted. Exact nominal coordinates not true replicate sites.
    meta=x[keys].drop_duplicates().sort_values(keys).reset_index(drop=True)
    meta["network"]=np.arange(len(meta)).astype(str)
    x=x.merge(meta,on=keys,validate="many_to_one")
    inc=x[["network","plant","visitor"]].drop_duplicates()
    p=portfolios(inc,tax)
    # Exact recorded Bombus share among taxonomically classified visitors.
    a=inc.merge(tax,on="visitor",how="left",validate="many_to_one")
    a["bombus"]=a.visitor.str.startswith("bombus ")&a.guild.eq("bee")
    a["known"]=a.guild.notna()
    b=a.groupby(["network","plant"]).agg(bombus=("bombus","sum"),known=("known","sum")).reset_index()
    b["share_bombus"]=b.bombus/b.known.replace(0,np.nan)
    p=p.merge(b[["network","plant","share_bombus"]],on=["network","plant"],validate="one_to_one")
    p["share_lepidoptera"]=p.share_butterfly+p.share_moth
    p=p.merge(meta[["network","ref"]],on="network",validate="many_to_one")
    return p,{"rows":len(x),"unique_named_incidence":len(inc),"portfolios":len(p),
              "plants":int(p.plant.nunique()),"strata":int(p.network.nunique()),"references":int(p.ref.nunique())}
def evaluate(z,metrics,contrast,mincell,within_genus=False):
    # Compute all endpoints on the same selected roster and shared resamples.
    # Sparse cell aggregation implements equal strata/network/reference means.
    cells=CONTRASTS[contrast];k=len(cells)
    parts=[];blocks=[]
    for _,g in z.groupby(["network","genus"] if within_genus else "network",sort=True):
        ix=[g.index[(g.A==a)&(g.O==o)].to_numpy() for a,o,s in cells]
        if min(map(len,ix))<mincell:continue
        blocks.append((str(g.network.iloc[0]),str(g.ref.iloc[0]),ix))
        parts.extend(np.concatenate(ix).tolist())
    if not blocks:return {"status":"no_comparable_strata","units":0,"species":0,"genera":0,"networks":0,"references":0}
    rep=support(z.loc[sorted(set(parts))])
    rep["strata"]=len(blocks)
    refs=sorted({b[1] for b in blocks});nets=sorted({b[0] for b in blocks})
    ri={r:i for i,r in enumerate(refs)};ni={n:i for i,n in enumerate(nets)}
    bnet=np.array([ni[b[0]] for b in blocks])
    nref=np.array([ri[next(b[1] for b in blocks if b[0]==n)] for n in nets])
    nb=np.bincount(bnet);nn=np.bincount(nref)
    # One cell membership per included observation; cells never overlap in a contrast.
    row=[];col=[]
    for j,b in enumerate(blocks):
        for q,ix in enumerate(b[2]):row.extend([j*k+q]*len(ix));col.extend(ix.tolist())
    C=csr_matrix((np.ones(len(row)),(row,col)),shape=(len(blocks)*k,len(z)))
    S=csr_matrix((np.ones(len(blocks))/nb[bnet],(bnet,np.arange(len(blocks)))),shape=(len(nets),len(blocks)))
    R=csr_matrix((np.ones(len(nets))/nn[nref],(nref,np.arange(len(nets)))),shape=(len(refs),len(nets)))
    y=z[metrics].to_numpy(float);assert np.isfinite(y).all()
    sign=np.array([s for a,o,s in cells])
    gcode=pd.factorize(z.genus,sort=True)[0]
    def run(w):
        val=(C@(y*w[:,None]))/(C@w)[:,None]
        contrasts=(val.reshape(len(blocks),k,len(metrics))*sign[None,:,None]).sum(axis=1)
        return R@(S@contrasts)
    a=run(np.ones(len(z)));est=a.mean(axis=0)
    passed=len(refs)>=10 and rep["species"]>=20
    rep["status"]="descriptive_support_pass" if passed else "insufficient_support_descriptive_only"
    rep["metrics"]={}
    if passed:
        rng=np.random.default_rng(SEED);joint=[];only=[]
        for _ in range(DRAWS):
            w=rng.exponential(1,int(gcode.max()+1))[gcode]
            sample=rng.integers(len(refs),size=len(refs))
            joint.append(run(w)[sample].mean(0));only.append(a[sample].mean(0))
        jrange=np.quantile(joint,[.025,.975],axis=0);rrange=np.quantile(only,[.025,.975],axis=0)
    for j,key in enumerate(metrics):
        m={"estimate":float(est[j]),"positive_references":int((a[:,j]>0).sum()),"negative_references":int((a[:,j]<0).sum())}
        if len(refs)>1:m["delete_reference_range"]=[float((a[:,j].sum()-a[:,j].max())/(len(refs)-1)),float((a[:,j].sum()-a[:,j].min())/(len(refs)-1))]
        if passed:m.update(joint_genus_reference_sensitivity_range=jrange[:,j].tolist(),reference_resample_range=rrange[:,j].tolist())
        rep["metrics"][key]=m
    return rep
def analyse(f):
    m=["log_degree","guild_rare3","order_rare3","share_bee","share_bombus","share_fly","share_lepidoptera","share_bird"]
    q=f.guild_coverage.ge(.8)&f.order_coverage.ge(.8)&f.known_order_partners.ge(3)&f.known_guild_partners.ge(3)
    complete=q&f.guild_coverage.eq(1)&f.order_coverage.eq(1)
    out={}
    for label,z,ys in [("all_degree",f,["log_degree"]),("known80_rare3",f[q],m),("complete_rare3",f[complete],m)]:
        z=z.reset_index(drop=True)
        out[label]={"roster":support(z),"cells":{f"radial{a}_shallow{o}":support(g) for (a,o),g in z.groupby(["A","O"])},
                    "contrasts":{}}
        for contrast in CONTRASTS:
            for mn,within in ((1,False),(2,False),(1,True)):
                key=contrast+"__min"+str(mn)+("__within_genus" if within else "")
                out[label]["contrasts"][key]=evaluate(z,ys,contrast,mn,within)
    return out
def test():
    d=pd.DataFrame({"network":["n"]*4,"ref":["r"]*4,"plant":["a a","b b","c c","d d"],"genus":["a","b","c","d"],"A":[1,0,1,0],"O":[0,0,1,1],"y":[4,1,3,2]})
    assert evaluate(d,["y"],"deep_minus_shallow_symmetry",1)["metrics"]["y"]["estimate"]==2
    t=pd.DataFrame({"visitor":["apis mellifera","apis mellifera","bombus terrestris"],"pollinator_order":["Hymenoptera","Hymenoptera","Hymenoptera"],"pollinator_family":["Apidae","","Apidae"]})
    a,q=taxonomy(t);assert len(a)==2 and a.guild.eq("bee").all()
    print("DOPI_FLORAL_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw)
    tax,ta=taxonomy(d);assert ta["known_group"]>0 and ta["known_order"]>0
    ledger=pd.read_csv(a.ledger,dtype=str)
    tt={k:traits(ledger,k=="high_only") for k in ("direct_high_medium","high_only")}
    # Only portfolios for carrier plant names required after source-level audit.
    d=d[d.plant.isin(set(tt["direct_high_medium"][0].plant)|set(tt["high_only"][0].plant))].copy()
    report={"status":"descriptive_calibration","source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
      "flow":flow,"taxonomy":ta,"trait_audit":{k:v[1] for k,v in tt.items()},"panels":{},
      "warning":"DoPI European source. Observed named visitor incidences; no true absence, standardized effort or pollination effectiveness. Coarse groups, not measured function. Same nominal site/year within publication, direct observation, all plant and visitor survey scope. Pooled-site sensitivity changes observation grain. Reference labels may overlap, species repeated; bootstrap ranges are sensitivity distributions, not confidence intervals. All contrasts exploratory, no p-values or island-isolation claim."}
    for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
        for design in ("site_year","study_year_pooled"):
            port,su=make_port(d,tax,es,design)
            for key,(tr,au) in tt.items():
                f=port.merge(tr,on="plant",validate="many_to_one")
                panel=f"{ev}__{design}__{key}"
                report["panels"][panel]={"source_carrier_portfolios":su,"joined":support(f),"matched_named_incidences":int(f.degree.sum()),"results":analyse(f)}
                print("DOPI_FLORAL_PANEL",json.dumps({"panel":panel,"joined":support(f),"results":report["panels"][panel]["results"]},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",report)
    print("DOPI_FLORAL_COMPLETE",json.dumps({"flow":flow,"taxonomy":ta,"panels":len(report["panels"])}),flush=True)
if __name__=="__main__":main()
