"""Audit identification of symmetry beyond genus and observation stratum.
No inference if trait variation is absent; do not confuse genus resampling with adjustment.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from dopi_fixed_margin_opportunity import design_data,screen,taxonomy,traits,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
from wol_floral_visitor_breadth import portfolios

SHARES=["share_bee","share_bombus","share_fly","share_lepidoptera","share_bird"]
MIN_REFS,MIN_SPECIES,MIN_MIXED_GENERA=10,20,5
def roster(f):
    return dict(units=len(f),species=int(f.plant.nunique()),genera=int(f.genus.nunique()),
                networks=int(f.network.nunique()),references=int(f.ref.nunique()))
def weights(f):
    # equal reference; equal network within reference; equal carrier within network
    n=f.groupby("network").plant.transform("size").to_numpy(float)
    nr=f[["ref","network"]].drop_duplicates().groupby("ref").network.count()
    w=1/(n*f.ref.map(nr).to_numpy(float))
    return w/w.sum()
def design_matrix(f,cols):
    return np.column_stack([pd.get_dummies(f[k].astype(str),dtype=float).to_numpy() for k in cols])
def adjust(X,y,w):
    W=np.sqrt(w)
    Z=X*W[:,None]
    U,S,V=np.linalg.svd(Z,full_matrices=False)
    tol=max(Z.shape)*np.finfo(float).eps*(S[0] if len(S) else 1)
    rank=int((S>tol).sum());Q=U[:,:rank]
    yw=y*W[:,None]
    return (yw-Q@(Q.T@yw))/W[:,None],rank
def audit(f,depth,cohort):
    z=f[f.O.eq(depth)].copy()
    if cohort=="rare3":z=z[z.degree.ge(3)].copy()
    # Same network and depth must contain both symmetries, as prior contrast.
    z=z[z.groupby("network").A.transform("nunique").eq(2)].reset_index(drop=True)
    if z.empty:return {"status":"no_same_network_comparison",**roster(z)}
    assert z.groupby("plant").A.nunique().max()==1 and z.groupby("plant").genus.nunique().max()==1
    s=z[["plant","genus","A"]].drop_duplicates()
    gm=s.groupby("genus").A.nunique()
    mixed=gm[gm.eq(2)].index
    q=z[z.genus.isin(mixed)]
    local=z.groupby(["network","genus"]).A.nunique()
    both=local[local.eq(2)]
    ans={**roster(z),"mixed_genus_count":len(mixed),"mixed_genus_carriers":roster(q),
         "same_network_genus_mixed_cells":len(both),"same_network_genus_mixed_networks":int(both.index.get_level_values(0).nunique())}
    w=weights(z);x=z.A.to_numpy(float);y=z[["log_degree"]+SHARES].to_numpy(float)
    X=design_matrix(z,["network"]);r0,rank0=adjust(X,np.column_stack([x,y]),w)
    X=design_matrix(z,["network","genus"]);r,rank=adjust(X,np.column_stack([x,y]),w)
    d0=float(np.sum(w*r0[:,0]**2));d=float(np.sum(w*r[:,0]**2))
    assert d<=d0+1e-9 and d0>0
    ans.update(rank_stratum=rank0,rank_stratum_genus=rank,trait_variance_after_stratum=d0,
               trait_variance_after_stratum_genus=d,residual_information_fraction=d/d0)
    if d<max(1e-12,d0*1e-9):
        return ans|{"status":"not_identified_after_genus_fixed_effect"}
    # Weighted FWL on fixed roster. Information contributions, not independent
    # effective sample sizes; no p-values. No fitted effect on insufficient support.
    info=w*r[:,0]**2/d
    z["information"]=info
    by=z.groupby("genus").information.sum();br=z.groupby("ref").information.sum()
    sp=z.groupby("plant").information.sum()
    ans.update(info_genera=int((by>1e-8).sum()),info_references=int((br>1e-8).sum()),
               info_species=int((sp>1e-8).sum()),effective_genus_information=1/float((by**2).sum()),
               largest_genus_information=float(by.max()),largest_reference_information=float(br.max()),
               mixed_genus_information=float(z.loc[z.genus.isin(mixed),"information"].sum()))
    ok=len(mixed)>=MIN_MIXED_GENERA and ans["info_references"]>=MIN_REFS and ans["info_species"]>=MIN_SPECIES and ans["effective_genus_information"]>=3 and ans["largest_genus_information"]<=.5
    ans["status"]="descriptive_support_pass" if ok else "identified_but_insufficient_independent_support"
    if ok:
        # Observed composition only, not a fixed-margin adjusted outcome.
        # Different estimand from equal-cell contrast; compare like-for-like FWL.
        ans["observed_FWL"]={k:{"stratum_only":float(np.sum(w*r0[:,0]*r0[:,j+1])/d0),
            "stratum_and_genus":float(np.sum(w*r[:,0]*r[:,j+1])/d)} for j,k in enumerate(["log_degree"]+SHARES)}
    return ans
def test():
    # Different genus labels fully determine trait: exact non-identification.
    x=pd.DataFrame({"plant":["a a","b b","a a","b b"],"genus":["a","b","a","b"],
      "network":["1","1","2","2"],"ref":["r","r","s","s"],"A":[1,0,1,0],"O":[0]*4,"degree":[3]*4,"log_degree":[1.]*4})
    for k in SHARES:x[k]=.5
    assert audit(x,0,"all")["status"]=="not_identified_after_genus_fixed_effect"
    x["genus"]="a";x["plant"]=["a a","a b","a a","a b"]
    a=audit(x,0,"all")
    assert a["status"]=="identified_but_insufficient_independent_support" and abs(a["residual_information_fraction"]-1)<1e-9
    print("GENUS_IDENTIFICATION_SELF_TEST_PASS")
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
    ledger=pd.read_csv(a.ledger,dtype=str)
    tt={k:traits(ledger,k=="high_only")[0] for k in ("direct_high_medium","high_only")}
    out={"status":"genus_identification_audit","source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
         "gate":{"references":MIN_REFS,"species":MIN_SPECIES,"mixed_genera":MIN_MIXED_GENERA,"effective_genus_information":3,"largest_genus_information":.5},
         "warning":"Within-network/depth supported roster, equal reference/network/carrier weights. Genus fixed effects test estimable variation, not a phylogenetic model; repeated species are not independent. No effect reported unless descriptive gate passes. Observed FWL if eligible, not opportunity-adjusted FWL; no p-values, no causal or tropical inference. Information shares are design diagnostics.","panels":{}}
    for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
        for design in ("site_year","study_year_pooled"):
            for k,tr in tt.items():
                m,c,valid,fl=design_data(d,tax,tr,es,design)
                # Use only trait carriers, but keep exact named incidences for them.
                inc=m[["network","plant","visitor"]].merge(c[["network","plant"]],on=["network","plant"],validate="many_to_one")
                if len(inc):
                    f=portfolios(inc,tax).merge(c,on=["network","plant"],validate="one_to_one")
                    b=inc.merge(tax,on="visitor",validate="many_to_one")
                    b["bombus"]=b.visitor.str.startswith("bombus ")&b.guild.eq("bee")
                    b=b.groupby(["network","plant"]).bombus.mean().reset_index(name="share_bombus")
                    f=f.merge(b,on=["network","plant"],validate="one_to_one")
                    f["share_lepidoptera"]=f.share_butterfly+f.share_moth
                    f["log_degree"]=np.log1p(f.degree)
                else:
                    f=c.copy();f["degree"]=0;f["log_degree"]=0.
                    for key in SHARES:f[key]=0.
                key=f"{ev}__{design}__{k}"
                out["panels"][key]={"carrier_flow":fl,"comparisons":{depthname+"__"+cohort:audit(f,depth,cohort) for depthname,depth in [("deep",0),("shallow",1)] for cohort in ("all","rare3")}}
                print("GENUS_AUDIT",json.dumps({"panel":key,**out["panels"][key]},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",out)
if __name__=="__main__":main()
