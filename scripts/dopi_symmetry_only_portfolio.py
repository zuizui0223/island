"""Observed visitor portfolio contrast for symmetry only; no depth adjustment.
Pre-outcome design gate, genus and reference deletion, aggregate receipts."""
import argparse,json
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix,hstack
from scipy.sparse.linalg import lsqr
from dopi_published_morphology_support import keasar,flores,known_strict,merge,A,O
from dopi_floral_visitor_breadth import screen,taxonomy,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
from dopi_genus_identification import weights,design_matrix,adjust
from wol_floral_visitor_breadth import portfolios

OUTCOMES=["log_degree","share_bee","share_bombus","share_fly","share_lepidoptera","share_bird"]
RARE=["guild_rare3","order_rare3"]
def dummy(s):
    c,u=pd.factorize(s,sort=True)
    assert (c>=0).all()
    return csr_matrix((np.ones(len(c)),(np.arange(len(c)),c)),shape=(len(c),len(u)))
def residual(z,fields,w,genus):
    X=dummy(z.network)
    if genus:X=hstack([X,dummy(z.genus)],format="csr")
    W=np.sqrt(w);Z=X.multiply(W[:,None]).tocsr()
    y=z[fields].to_numpy(float);r=[]
    assert np.isfinite(y).all()
    for a in y.T:
        b=W*a
        sol=lsqr(Z,b,atol=1e-11,btol=1e-11,iter_lim=10000)
        v=b-Z@sol[0]
        assert np.max(np.abs(Z.T@v))<1e-8, (sol[1],sol[2],np.max(np.abs(Z.T@v)))
        r.append(v/W)
    return np.column_stack(r)
def fit(f,fields,check=False):
    z=f[f.groupby("network").A.transform("nunique").eq(2)].reset_index(drop=True)
    out={"units":len(z),"species":int(z.plant.nunique()),"genera":int(z.genus.nunique()),
         "references":int(z.ref.nunique()),"strata":int(z.network.nunique())}
    if z.empty:return out|{"status":"no_comparison"},[],[]
    s=z[["plant","genus","A"]].drop_duplicates()
    assert s.plant.is_unique
    mixed=s.groupby("genus").A.nunique().loc[lambda x:x.eq(2)].index.tolist()
    out["mixed_genera"]=len(mixed)
    out["same_stratum_genus_mixed"]=int(z.groupby(["network","genus"]).A.nunique().eq(2).sum())
    w=weights(z);r0=residual(z,["A"],w,False);r=residual(z,["A"],w,True)
    d0=float(np.sum(w*r0[:,0]**2));d=float(np.sum(w*r[:,0]**2));assert d0>0 and d<=d0+1e-9
    out["residual_information_fraction"]=d/d0
    if d<max(1e-12,d0*1e-9):return out|{"status":"not_identified"},mixed,z.ref.unique().tolist()
    z["info"]=w*r[:,0]**2/d;gi=z.groupby("genus").info.sum();ri=z.groupby("ref").info.sum();si=z.groupby("plant").info.sum()
    out.update(info_species=int((si>1e-8).sum()),info_references=int((ri>1e-8).sum()),effective_genus_information=1/float((gi**2).sum()),largest_genus_information=float(gi.max()))
    ok=len(mixed)>=5 and out["info_references"]>=10 and out["info_species"]>=20 and out["effective_genus_information"]>=3 and out["largest_genus_information"]<=.5
    out["status"]="descriptive_support_pass" if ok else "identified_insufficient_support"
    if not ok:return out,mixed,z.ref.unique().tolist()
    # FWL: nuisance residual of A is orthogonal to nuisance design, so
    # numerator can use original outcome without additional projections.
    y=z[fields].to_numpy(float);assert np.isfinite(y).all()
    b0=(w*r0[:,0])@y/d0;b=(w*r[:,0])@y/d
    if check:
        sr0,_=adjust(design_matrix(z,["network"]),z[["A"]].to_numpy(float),w)
        sr,_=adjust(design_matrix(z,["network","genus"]),z[["A"]].to_numpy(float),w)
        assert np.max(np.abs(sr-r))<1e-6 and np.max(np.abs(sr0-r0))<1e-6
    out["effects"]={k:{"stratum_only":float(x),"stratum_genus":float(t)} for k,x,t in zip(fields,b0,b)}
    return out,mixed,z.ref.unique().tolist()
def local_congeneric(f,fields):
    # Strict within network x genus comparison; different estimand from
    # additive fixed effects that borrow cross-network bridges.
    z=f[f.groupby(["network","genus"]).A.transform("nunique").eq(2)].copy()
    q={"units":len(z),"species":int(z.plant.nunique()),"genera":int(z.genus.nunique()),
       "references":int(z.ref.nunique()),"network_genus_cells":int(z.groupby(["network","genus"]).ngroups)}
    if z.empty:return q|{"status":"no_comparison"}
    v=[]
    for (r,n,g),h in z.groupby(["ref","network","genus"]):
        y=h.groupby("A")[fields].mean()
        v.append([r,n,g,*((y.loc[1]-y.loc[0]).tolist())])
    v=pd.DataFrame(v,columns=["ref","network","genus",*fields])
    by=v.groupby(["ref","network"])[fields].mean().groupby("ref").mean()
    q["status"]="descriptive_only_below_gate" if q["genera"]<5 or q["species"]<20 or q["references"]<10 else "descriptive_count_gate_pass"
    q["observed_equal_reference_difference"]={k:float(by[k].mean()) for k in fields}
    return q
def deletion(f,fields,group,labels):
    # Reapply same design gate after deletion. Distinguish loss of
    # identification/support from reversal; never force a coefficient.
    counts=Counter();vals=[]
    for label in sorted(labels):
        q,_,_=fit(f[f[group].ne(label)],fields)
        counts[q["status"]]+=1
        if "effects" in q:vals.append([q["effects"][k]["stratum_genus"] for k in fields])
    a=np.asarray(vals)
    return {"attempted":len(labels),"status_counts":dict(counts),"ranges":{k:{"min":float(a[:,i].min()),"max":float(a[:,i].max()),"positive":int((a[:,i]>0).sum()),"negative":int((a[:,i]<0).sum())} for i,k in enumerate(fields)} if len(vals) else {}}
def make_port(d,tax,ev,design):
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    x=d[d.pollination_num.isin(ev)][keys+["plant","visitor"]].drop_duplicates()
    meta=x[keys].drop_duplicates().sort_values(keys).reset_index(drop=True);meta["network"]=meta.index.astype(str)
    inc=x.merge(meta,on=keys,validate="many_to_one")[["network","plant","visitor"]].drop_duplicates()
    f=portfolios(inc,tax).merge(meta[["network","ref"]],on="network",validate="many_to_one")
    b=inc.merge(tax,on="visitor",validate="many_to_one")
    assert b.guild.notna().all() and b.order.notna().all()
    b["bombus"]=b.visitor.str.startswith("bombus ")&b.guild.eq("bee")
    f=f.merge(b.groupby(["network","plant"]).bombus.mean().reset_index(name="share_bombus"),on=["network","plant"],validate="one_to_one")
    f["share_lepidoptera"]=f.share_butterfly+f.share_moth;f["genus"]=f.plant.str.split().str[0]
    return f
def test():
    z=pd.DataFrame({"network":["n1","n1","n2","n2"],"ref":["r1","r1","r2","r2"],"plant":["a a","b b","a a","b b"],"genus":["a","b","a","b"],"A":[1,0,1,0]})
    q,_,_=fit(z,["y"]);assert q["status"]=="not_identified"
    z["genus"]="a";z["plant"]=["a a","a b","a a","a b"];q,_,_=fit(z,["y"]);assert q["status"]=="identified_insufficient_support"
    # known nonconfounded toy with six mixed genera and 12 refs, 24 plants
    rows=[]
    for i in range(6):
        for j in range(2):
            for a in (0,1):
                for k in range(2):
                    rows.append((f"g{i} {a}{k}",f"g{i}",f"n{i}-{j}",f"r{i}-{j}",a,2*a+i+j))
    q=pd.DataFrame(rows,columns=["plant","genus","network","ref","A","y"])
    ans,_,_=fit(q,["y"],True);assert ans["status"]=="descriptive_support_pass" and abs(ans["effects"]["y"]["stratum_genus"]-2)<1e-9
    assert abs(local_congeneric(q,["y"])["observed_equal_reference_difference"]["y"]-2)<1e-9
    print("SYMMETRY_PORTFOLIO_SELFTEST_PASS")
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
    d,flow=screen(raw);tax,ta=taxonomy(d);assert flow["eligible_named_rows"]==147313 and ta["known_group"]==ta["known_order"]==ta["visitor_labels"]==2799
    plants=set(d.plant);ledger=pd.read_csv(a.ledger,dtype=str);base=known_strict(ledger)
    ext,_=merge(base,[kv,fv,ks],plants)
    assert sum(ext.get((p,A)) in (0,1) for p in plants)==1056
    sources={"frozen_direct_HM":base,"frozen_direct_high":known_strict(ledger[ledger.evidence_quality.eq("high")]),"published_cited_symmetry":ext}
    out={"source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],"warning":"Posthoc symmetry-only observed portfolio calibration; omits tube depth; no fixed-margin adjustment, causal inference, pollination effectiveness, island response or calibrated p-values. Source extensions are compiled values, not primary validated observations. Deletion ranges conditional on unchanged descriptive support gate, count failed deletions separately.","panels":{}}
    for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
        for design in ("site_year","study_year_pooled"):
            f=make_port(d,tax,es,design)
            for label,src in sources.items():
                g=f.copy();g["A"]=g.plant.map(lambda p:src.get((p,A),np.nan));g=g[g.A.isin([0,1])]
                for cohort in ("all","rare3"):
                    z=g if cohort=="all" else g[g.degree.ge(3)]
                    fields=OUTCOMES+(RARE if cohort=="rare3" else [])
                    q,mixed,refs=fit(z,fields,True)
                    q["strict_local_congeneric"]=local_congeneric(z,fields)
                    if "effects" in q:
                        q["delete_mixed_genus"]=deletion(z,fields,"genus",mixed)
                        q["delete_reference"]=deletion(z,fields,"ref",refs)
                    key="__".join([ev,design,label,cohort]);out["panels"][key]=q
                    print("SYMMETRY_PORTFOLIO",json.dumps({"panel":key,**q},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",out)
if __name__=="__main__":main()
