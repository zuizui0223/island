"""Matched-roster origin/reference audit of the selected northern tube signal.
Aggregate-only output; no causal introduction effect or evolutionary inference.
Coherent genus-restricted trait permutations preserve all island occurrences.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b

PARENT="fcc178dd9c46567810efe184bb2e4392dd1726968d157be6b10f8a8dffd508f2"
REGION="northern_midlatitude"
DRAW=1999
SEED=20261205
END=a.END

def check_parent(j,frame,parent,scope):
    z=frame[frame.analysis_regime.eq(REGION)]
    targets=z[z[END+"_n"].ge(10)][["island_id","analysis_regime","spatial_block"]]
    c=a.reference_components(j,targets,False)
    for sc in (False,True):
        old=next(x for x in parent["decomposition"] if x["scope"]==scope and x["region"]==REGION and not x["species_embargo"] and x["sc_conditioned"]==sc)
        new=a.decomposition(z,c,sc)
        assert new["n"]==old["n"] and new["blocks"]==old["blocks"]
        for key in old["components"]:
            for k in ("beta","se","p"):
                assert np.isclose(new["components"][key][k],old["components"][key][k],atol=1e-10,rtol=1e-8),(scope,sc,key,k)

def indices(j):
    v=j[["accepted_species","genus","y"]].drop_duplicates().sort_values("accepted_species").reset_index(drop=True)
    assert v.accepted_species.is_unique
    v["ix"]=np.arange(len(v))
    return v,j.merge(v[["accepted_species","ix"]],on="accepted_species",validate="many_to_one")

def matrix_rows(j,v,roster,donor_scope):
    # Exact linear map from coherent species labels to each island's observed
    # share and cross-block genus expectation. Donors use the same rule for
    # BOTH target origin scopes. Fallback for unseen genus is donor mean.
    n=len(roster);p=len(v)
    matrices={k:np.zeros((n,p)) for k in (
      "all_observed","all_entry","all_loading","all_residual",
      "native_observed","native_entry","native_loading","native_residual",
      "introduced_contribution","other_origin_contribution")}
    support=[]
    for block,part in roster.groupby("spatial_block"):
        donor=j[~j.spatial_block.eq(block)]
        if donor_scope=="literal_native":donor=donor[donor.origin_status.eq("native")]
        donor=donor.drop_duplicates("ix")
        if donor.empty:raise ValueError("empty donor")
        lookup={g:z.ix.to_numpy(int) for g,z in donor.groupby("genus")}
        fallback=donor.ix.to_numpy(int)
        def reference(z,entry=False):
            r=np.zeros(p)
            w=z.genus.value_counts(normalize=True)
            if entry:w=pd.Series(1/len(w),index=w.index)
            for g,wt in w.items():
                ix=lookup.get(g,fallback)
                r[ix]+=wt/len(ix)
            return r
        def component(z):
            obs=np.zeros(p);obs[z.ix.to_numpy(int)]=1/len(z)
            expected=reference(z);entry=reference(z,True)
            return obs,entry,expected-entry,obs-expected
        for row in part.itertuples():
            i=row.ri
            z=j[j.island_id.eq(row.island_id)]
            nat=z[z.origin_status.eq("native")]
            assert len(nat)>=10
            ca=component(z);cn=component(nat)
            for label,values in (("all",ca),("native",cn)):
                for k,val in zip(("observed","entry","loading","residual"),values):
                    matrices[label+"_"+k][i]=val
            intro=z[z.origin_status.eq("introduced")]
            other=z[~z.origin_status.isin(["native","introduced"])]
            for key,u in (("introduced_contribution",intro),("other_origin_contribution",other)):
                if len(u):
                    matrices[key][i]=len(u)/len(z)*(component(u)[-1]-cn[-1])
            assert np.allclose(ca[-1]-cn[-1],matrices["introduced_contribution"][i]+matrices["other_origin_contribution"][i],atol=1e-12)
            support.append({"all":float(z.genus.isin(lookup).mean()),"native":float(nat.genus.isin(lookup).mean()),
                            "native_share":len(nat)/len(z),"introduced_share":len(intro)/len(z),"other_share":len(other)/len(z)})
    for k in ("observed","entry","loading","residual"):matrices["difference_"+k]=matrices["all_"+k]-matrices["native_"+k]
    return matrices,pd.DataFrame(support)

def permute(v,w,seed=SEED,draws=DRAW):
    # Each column of w is a precomputed linear regression contrast over species.
    # Shuffle one state per species within genus, shared across every occurrence
    # and donor. Center around the exact conditional randomization expectation.
    rng=np.random.default_rng(seed)
    labels=v.y.to_numpy(float);obs=labels@w
    center=np.zeros(w.shape[1]);sim=np.zeros((draws,w.shape[1]));mixed=0;movable=0
    for _,idx in v.groupby("genus",sort=True).indices.items():
        i=np.asarray(idx);x=w[i];y=labels[i];k=int(y.sum())
        assert np.all(np.isin(y,[0.,1.]))
        mean=x.sum(0)*(k/len(i));center+=mean
        if k==0 or k==len(i):sim+=mean;continue
        mixed+=1;movable+=len(i)
        # Uniform subset of positive labels, independently per genus and draw.
        order=np.argpartition(rng.random((draws,len(i))),k-1,axis=1)[:,:k]
        sim+=x[order].sum(axis=1)
    p=(1+(np.abs(sim-center)>=np.abs(obs-center)-1e-14).sum(0))/(draws+1)
    return {"observed":obs.tolist(),"center":center.tolist(),"p":p.tolist(),"mixed_genera":mixed,"movable_species":movable,
            "draws":draws,"seed":seed}

def regression(roster,v,mat,support,sc_kind,donor_scope):
    z=roster.copy()
    cols=[b.DIST,*b.COV,"effort"]
    if sc_kind!="none":
        z["shared_sc"]=z[sc_kind+"_sc"]
        cols+=["shared_sc"]
    cols+=["bee"]
    # All outcomes on identical complete rows; no outcome-specific deletion.
    keep=np.isfinite(z[cols].to_numpy(float)).all(1)
    z=z.loc[keep].copy();x=b.design(z,cols) if len(z) else None
    out={"sc_kind":sc_kind,"donor_scope":donor_scope,"n":len(z),"blocks":int(z.spatial_block.nunique())}
    if x is None or len(z)<50 or z.spatial_block.nunique()<10 or np.linalg.matrix_rank(x)!=x.shape[1]:
        return out|{"status":"insufficient_support"}
    labs=v.y.to_numpy(float);blocks=z.spatial_block.to_numpy(str)
    weight=np.linalg.pinv(x)[-1]
    fits={}
    for k,m in mat.items():
        y=m[keep]@labs
        fits[k]=b.fit(x,y,blocks,x.shape[1]-1)
    for k in ("observed","entry","loading","residual"):
        if all(fits[x]["status"]=="fit" for x in ("all_"+k,"native_"+k,"difference_"+k)):
            assert abs(fits["difference_"+k]["beta"]-fits["all_"+k]["beta"]+fits["native_"+k]["beta"])<1e-10
    keys=["all_residual","native_residual","difference_residual"]
    w=np.column_stack([weight@mat[k][keep] for k in keys])
    r=permute(v,w)
    for k,ob in zip(keys,r["observed"]):
        if fits[k]["status"]=="fit":assert abs(ob-fits[k]["beta"])<1e-10
    pinfo={k:{"p":p,"null_center":mu,"observed":ob} for k,p,mu,ob in zip(keys,r["p"],r["center"],r["observed"])}
    return out|{"status":"fit","fits":fits,"permutation":pinfo,"permutation_design":{k:v for k,v in r.items() if k not in ("p","center","observed")}}

def self_test():
    # Two target islands, one donor-only island; common reference and
    # exact decomposition of broad-minus-native residual, including fallback.
    j=pd.DataFrame({"island_id":["i"]*12+["d"]*2,
        "accepted_species":["A s"+str(i) for i in range(12)]+["A s12","B s13"],
        "genus":["A"]*13+["B"],"y":[1.]*10+[0.,0.,0.,1.],
        "origin_status":["native"]*10+["introduced","unresolved","native","native"],
        "spatial_block":["1"]*12+["2"]*2})
    v,j=indices(j)
    r=pd.DataFrame({"island_id":["i"],"spatial_block":["1"],"ri":[0]})
    m,s=matrix_rows(j,v,r,"all_recorded")
    assert np.isclose((m["difference_residual"]@v.y)[0],-1/6)
    assert np.isclose((m["introduced_contribution"]@v.y)[0],-1/12)
    assert np.isclose((m["other_origin_contribution"]@v.y)[0],-1/12)
    assert np.isclose((m["all_observed"]@v.y)[0],10/12)
    p=permute(v,np.zeros((len(v),1)),draws=99)
    assert p["p"]==[1.]
    print("MARSHALL_ORIGIN_REFERENCE_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==PARENT
    parent=json.loads(arg.parent.read_text())
    matches,flora,ledger,geo=a.load(arg)
    matches=matches[matches.analysis_regime.eq(REGION)].copy()
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","literal_native")}
    for scope,f in frames.items():
        check_parent(a.depth_rows(flora,ledger,geo,scope),f,parent,scope)
    # Fix the literal-native parent roster before inspecting new contrasts.
    native=frames["literal_native"]
    native=native[native[END+"_n"].ge(10)&native.self_compatibility_n.ge(10)]
    broad=frames["all_recorded"]
    broad=broad[broad[END+"_n"].ge(10)&broad.self_compatibility_n.ge(10)]
    assert len(native)==58 and len(broad)==88
    roster=a.prepare(broad,conditional=True)
    roster=roster.merge(native[["island_id","self_compatibility_y"]].rename(columns={"self_compatibility_y":"native_sc"}),on="island_id",validate="one_to_one")
    roster=roster.rename(columns={"self_compatibility_y":"all_sc"}).sort_values("island_id").reset_index(drop=True)
    roster["ri"]=np.arange(len(roster))
    assert len(roster)==58
    j=a.depth_rows(flora,ledger,geo,"all_recorded")
    j=j[j.analysis_regime.eq(REGION)].merge(flora[["island_id","accepted_species","origin_status"]],on=["island_id","accepted_species"],validate="one_to_one")
    j["origin_status"]=j.origin_status.fillna("missing")
    v,j=indices(j)
    rows=[];supports=[]
    for donor in ("all_recorded","literal_native"):
        m,s=matrix_rows(j,v,roster,donor)
        coverage={k:{"mean":float(s[k].mean()),"min":float(s[k].min())} for k in s}
        supports.append({"donor_scope":donor,"coverage":coverage,
                         "adequate_reference":bool(all(coverage[k]["mean"]>=.8 and coverage[k]["min"]>=.5 for k in ("all","native")))})
        for sc in ("none","all","native"):
            rows.append(regression(roster,v,m,s,sc,donor))
    # Correct the paired residual differences with/without a common broad SC
    # (Holm2). Coherent permutation family of all/native/difference across
    # these two designs is separately Holm6. Native SC and donor sensitivities
    # remain explicitly secondary.
    main=[r for r in rows if r["donor_scope"]=="all_recorded" and r["sc_kind"] in ("none","all")]
    gate=next(x["adequate_reference"] for x in supports if x["donor_scope"]=="all_recorded")
    paired=[];perm=[]
    for r in main:
        t=r.get("fits",{}).get("difference_residual",{}).copy()
        if not gate:t["status"]="inadequate_reference"
        paired.append(t)
        for k in ("all_residual","native_residual","difference_residual"):
            x=r.get("permutation",{}).get(k,{})
            perm.append({"status":"fit" if gate and x else "insufficient_support","p":x.get("p",1.)})
    b.holm(paired);b.holm(perm)
    for i,r in enumerate(main):
        r["paired_difference_holm2"]=paired[i]["holm_p"]
        for k,q in zip(("all_residual","native_residual","difference_residual"),perm[3*i:3*i+3]):
            if k in r.get("permutation",{}):r["permutation"][k]["holm6"]=q["holm_p"]
    report={"parent_sha256":PARENT,"parent_replayed":"four northern decomposition panels (all/native × with/without SC)",
      "source_doi":b.DOI,"source_hash":b.DATA_SHA,"protected_parent_hashes":b.LOCK,
      "original_rosters":{"broad":88,"literal_native":58},"matched_roster":len(roster),
      "support":supports,"panels":rows,
      "warning":"Outcome-selected same-source diagnostic. Literal native is documented origin, other includes unresolved and missing, not all introduced. Shared donor cross-block reference is not historical mainland pool. Paired slope difference conditions on identical islands and predictor design; no causal introduction effect. Coherent genus-restricted permutation assumes exchangeability of species labels within genera, preserves incidence, and recalculates reference algebraically; not external replication or phylogenetic proof. No gate relaxation or Article A/B changes."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("MARSHALL_ORIGIN_REFERENCE_SUPPORT "+json.dumps(supports,allow_nan=False),flush=True)
    for r in rows:print("MARSHALL_ORIGIN_REFERENCE_PANEL "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
