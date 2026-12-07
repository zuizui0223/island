"""Bounded post-hoc check of the inverse morphology association.
Replay exact primary functional models; coherent species-pair permutations
within family preserve all island incidences and the ITD–tongue dependence.
No causal inference, direct mouthpart interpretation, or threshold relaxation.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_bee_functional_bridge as f
import marshall_bee_functional_intake as i
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b

FUNCTIONAL_SHA="019a9298ef4087279ab2ad6fc52a88a3b0de1cc36ff79d33cd05e134bf98ee0b"
REGION="northern_midlatitude"
DRAW=1999
SEED=20261205
METRICS=("itd","tongue")
# Fixed before further outcome analysis.
SPECS=(
 ("scalar_published","published",False,False),
 ("scalar_raw","raw",False,False),
 ("scalar_no_effort","none",False,False),
 ("scalar_plant_coverage","published",True,False),
 ("full_family_published","published",False,True),
 ("full_family_raw","raw",False,True),
 ("full_family_no_effort","none",False,True),
)

def trait_matrix(roster,pairs,traits):
    v=traits[traits.tongue_valid&traits.itd_n.ge(1)].copy()
    for k in METRICS:
        v[k]=np.log2(v[k+"_mm"])
        v[k+"_ref"]=v.groupby("family")[k].transform("mean")
        v[k+"_res"]=v[k]-v[k+"_ref"]
    j=pairs[pairs.sid.isin(roster.sid)].merge(v,on="taxon",validate="many_to_one")
    assert not j.duplicated(["sid","taxon"]).any()
    v=j.drop_duplicates("taxon").sort_values("taxon").reset_index(drop=True)
    v["ix"]=np.arange(len(v))
    j=j.merge(v[["taxon","ix"]],on="taxon",validate="many_to_one")
    idx={sid:k for k,sid in enumerate(roster.sid)}
    mat=np.zeros((len(roster),len(v)))
    for sid,z in j.groupby("sid"):mat[idx[sid],z.ix.to_numpy(int)]=1/len(z)
    assert np.allclose(mat.sum(1),1)
    for k in METRICS:
        assert np.allclose(mat@v[k+"_res"].to_numpy(float),roster[k+"_residual"],atol=1e-12)
        assert np.allclose(mat@v[k+"_ref"].to_numpy(float),roster[k+"_family_ref"],atol=1e-12)
    fams=sorted(v.family.unique())
    for k in fams:roster["fam_"+k]=mat@v.family.eq(k).to_numpy(float)
    assert np.allclose(roster[["fam_"+k for k in fams]].sum(1),1)
    return mat,v,fams

def permutations(v,draws=DRAW,seed=SEED):
    rng=np.random.default_rng(seed)
    values=v[[k+"_res" for k in METRICS]].to_numpy(float)
    sims=np.broadcast_to(values,(draws,*values.shape)).copy()
    center=values.copy(); movable=0; groups=0
    for _,ix in v.groupby("family",sort=True).indices.items():
        ix=np.asarray(ix)
        center[ix]=values[ix].mean(0)
        if len(ix)>1 and np.any(np.ptp(values[ix],axis=0)>1e-12):
            groups+=1;movable+=len(ix)
            order=np.argsort(rng.random((draws,len(ix))),axis=1)
            sims[:,ix,:]=values[ix[order]]
    return sims,center,{"draws":draws,"seed":seed,"movable_species":movable,"mixed_families":groups}

def nuisance(z,metric,effort,coverage,full,conditional,fams):
    cols=[b.DIST,*b.COV]
    if effort=="published":cols+=["effort"]
    elif effort=="raw":cols+=["raw_effort"]
    cols+=["bee"]
    if conditional:cols+=["sc"]
    if coverage:cols+=["plant_n","plant_coverage","fraction"]
    if full:cols+=["fam_"+k for k in fams[1:]]
    else:cols+=[metric+"_family_ref"]
    return cols

def panel(z,mat,v,sims,center,metric,cols):
    # Same roster and fixed nuisance design for actual and permuted traits.
    ycol=a.END+"_y";focus=metric+"_residual"
    keep=np.isfinite(z[[*cols,ycol,focus]].to_numpy(float)).all(1)
    d=z.loc[keep].copy();M=mat[keep]
    n=len(d);g=d.spatial_block.nunique()
    out={"n":n,"blocks":int(g),"nuisance_columns":cols}
    if n<50 or g<10:return out|{"status":"insufficient_support"}
    X=b.design(d,cols+[focus])
    if X is None:return out|{"status":"constant_predictor"}
    X[:,-1]*=float(d[focus].std(ddof=0))
    Z=X[:,:-1];y=d[ycol].to_numpy(float);r=X[:,-1]
    rank=int(np.linalg.matrix_rank(Z));out.update(nuisance_rank=rank,design_columns=X.shape[1],cluster_df_gate=bool(g>X.shape[1]))
    if rank!=Z.shape[1] or np.linalg.matrix_rank(X)!=X.shape[1]:
        return out|{"status":"rank_failure"}
    out["cluster_fit"]=b.fit(X,y,d.spatial_block.to_numpy(str),X.shape[1]-1)
    # If cluster degrees of freedom are insufficient, do not substitute a
    # parametric p value. The coherent permutation is a separate null on
    # trait-label assignment conditional on the incidence matrix.
    yr=y-Z@np.linalg.lstsq(Z,y,rcond=None)[0]
    rr=r-Z@np.linalg.lstsq(Z,r,rcond=None)[0]
    out["partial_beta_descriptive"]=float(rr@yr/(rr@rr))
    out["focus_residual_sd"]=float(np.std(rr))
    k=METRICS.index(metric);w=yr@M
    values=v[metric+"_res"].to_numpy(float)
    obs=float(w@values);mu=float(w@center[:,k])
    null=sims[:,:,k]@w
    p=(1+int((np.abs(null-mu)>=abs(obs-mu)-1e-12).sum()))/(len(null)+1)
    out["permutation"]={"p":p,"observed_score":obs,"null_center":mu,
                        "null_sd":float(null.std()),"draws":len(null)}
    out["incremental_block_cv"]=b.cv(d,y,cols+[focus])
    loo=[]
    for block in sorted(d.spatial_block.unique()):
        use=d.spatial_block.to_numpy(str)!=block
        if np.linalg.matrix_rank(X[use])==X.shape[1]:
            loo.append(float(np.linalg.lstsq(X[use],y[use],rcond=None)[0][-1]))
    out["leave_one_block"]={"valid":len(loo),"min":min(loo) if loo else None,"max":max(loo) if loo else None}
    return out|{"status":"permutation_diagnostic"}

def self_test():
    v=pd.DataFrame({"family":["a","a","b","b"],"itd_res":[-1.,1.,-2.,2.],"tongue_res":[-2.,2.,-4.,4.]})
    s,c,r=permutations(v,99,3)
    assert s.shape==(99,4,2) and np.allclose(s[:,:,1],2*s[:,:,0])
    assert np.allclose(s[:,:2,0].sum(1),0) and np.allclose(c,0)
    # Verify exact covariance-score equivalence on a repeated incidence matrix.
    M=np.array([[.5,.5,0,0],[.5,0,.5,0],[0,.5,0,.5]])
    y=np.array([-.4,.1,.3]);w=y@M
    assert np.allclose(s[:,:,0]@w,np.einsum("i,di->d",y,s[:,:,0]@M.T))
    print("MARSHALL_MORPHOLOGY_AUDIT_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--functional-parent",type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==a.PARENT_SHA
    assert b.digest(arg.functional_parent)==FUNCTIONAL_SHA
    parent=json.loads(arg.parent.read_text());old=json.loads(arg.functional_parent.read_text())
    t,src=i.source(arg.work/"eupolltrait")
    assert src["archive_sha256"]==f.ARCHIVE_SHA and src["workbook_sha256"]==f.WORKBOOK_SHA and src["metadata_sha256"]==f.META_SHA
    v,au=f.extract_traits(t);assert au["common_valid"]==1623
    matches,flora,ledger,geo=a.load(arg)
    frame=matches.merge(b.counts(flora,ledger,"all_recorded"),on="island_id",validate="one_to_one")
    assert a.replay(frame,parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    pp,cc=i.named_pairs(c,True)
    m=f.carrier_frame(pp,cc,v,"common",1)
    d=frame[frame.analysis_regime.eq(REGION)].merge(m,on="sid",validate="one_to_one")
    replay=0
    for metric in METRICS:
        for sc in (False,True):
            for residual in (False,True):
                orig=next(x for x in old["panels"] if x["panel"]=="inclusive_common" and x["region"]==REGION and x["metric"]==metric and x["sc_conditioned"]==sc and x["family_residual"]==residual)
                r=f.analyze(d,metric,sc,"published",5,.5,False,residual)
                for k in ("n","blocks","status"):assert r[k]==orig[k]
                for k in ("beta","se","p"):assert np.isclose(r[k],orig[k],atol=1e-10,rtol=1e-8),(metric,sc,residual,k)
                replay+=1
    z=a.prepare(d,conditional=True)
    z=z[z.FinalRichNat.gt(0)&z.listed_total.eq(z.FinalRichNat)].copy()
    z["fraction"]=z.matched/z.FinalRichNat
    z=z[z.matched.ge(5)&z.fraction.ge(.5)].copy()
    req=[b.DIST,*b.COV,"bee","sc","effort","raw_effort","plant_n","plant_coverage","fraction",a.END+"_y",
         *[k+s for k in METRICS for s in ("_family_ref","_residual")]]
    z=z.replace([np.inf,-np.inf],np.nan).dropna(subset=req+["spatial_block"]).sort_values("island_id").reset_index(drop=True)
    assert len(z)==52 and z.spatial_block.nunique()==14
    M,taxa,fams=trait_matrix(z,pp,v)
    sims,center,design=permutations(taxa)
    rows=[]
    for spec,effort,coverage,full in SPECS:
        for metric in METRICS:
            for sc in (False,True):
                cols=nuisance(z,metric,effort,coverage,full,sc,fams)
                rows.append({"spec":spec,"metric":metric,"sc_conditioned":sc,"full_family":full}|panel(z,M,taxa,sims,center,metric,cols))
    primary=[r for r in rows if r["spec"] in ("scalar_published","full_family_published")]
    tests=[{"status":"fit" if "permutation" in r else "unsupported","p":r.get("permutation",{}).get("p",1.)} for r in primary]
    b.holm(tests)
    for r,x in zip(primary,tests):r["permutation_holm8"]=x["holm_p"]
    # Check conditional published scalar descriptive coefficients against the
    # previously emitted fit, even when the new permutation is unsupported.
    for r in rows:
        if r["spec"]=="scalar_published":
            x=next(q for q in old["panels"] if q["panel"]=="inclusive_common" and q["region"]==REGION and q["metric"]==r["metric"] and q["sc_conditioned"]==r["sc_conditioned"] and q["family_residual"])
            assert np.isclose(r["partial_beta_descriptive"],x["beta"],atol=1e-10,rtol=1e-8)
    report={"functional_parent_sha256":FUNCTIONAL_SHA,"richness_parent_replayed":22,"functional_parent_replayed":replay,
       "roster_n":len(z),"blocks":int(z.spatial_block.nunique()),"carriers":len(taxa),"families":{str(k):int(x) for k,x in taxa.family.value_counts().items()},
       "permutation_design":design,"panels":rows,
       "warning":"Outcome-selected, inclusive-source sensitivity. Species-label exchangeability within family is an explicit null, not independent evidence or an observation model. Coherent paired ITD/tongue permutation retains incidence and within-family allometry, centers at the exact conditional carrier-label expectation. Full family shares are distinct from a scalar family mean; retain existing cluster_df gate and never report invalid parametric p values. Block CV has shared training sets. No direct proboscis measurement, causal selection, tropical extrapolation or Article A/B change."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("MARSHALL_MORPHOLOGY_AUDIT_DESIGN "+json.dumps({k:v for k,v in report.items() if k!="panels"},allow_nan=False),flush=True)
    for r in rows:print("MARSHALL_MORPHOLOGY_AUDIT_PANEL "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
