"""Bounded post-hoc Bombus composition specificity test.
Recorded checklist composition, not biological absence or channel disruption.
Reconcile component counts to published native-richness total before fitting.
Protected flora rows remain in original island runner; aggregate receipts only.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b
from marshall_bee_flora_overlap import ids,label

REGION="northern_midlatitude"
END=a.END
PARENT_SHA=a.PARENT_SHA

def checklist_counts(c,include_uncertain=False):
    c=c.copy()
    assert set(["OBJECTID_1","Corrected","Uncertain","NonNative"])<=set(c)
    c["sid"]=ids(c.OBJECTID_1)
    c["taxon"]=label(c.Corrected)
    for k in ("Uncertain","NonNative"):
        c[k]=c[k].astype("string").str.strip()
        assert c[k].isin(["0","1"]).all(),("unreviewed flag encoding",k)
    # Keep exact binomials; never silently resolve cf. or genus-only labels.
    valid=c.taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)
    z=c[valid].copy()
    g=z.groupby(["sid","taxon"],sort=False)
    state=g.agg(native_flags=("NonNative","nunique"),uncertain_flags=("Uncertain","nunique"),
                nn=("NonNative","first"),unc=("Uncertain","first")).reset_index()
    conflict=state.native_flags.gt(1)|state.uncertain_flags.gt(1)
    s=state[~conflict&state.nn.eq("0")].copy()
    if not include_uncertain:s=s[s.unc.eq("0")]
    s["bombus"]=s.taxon.str.startswith("bombus ")
    k=s.groupby("sid").bombus.agg(["size","sum"]).rename(columns={"size":"listed_total","sum":"listed_bombus"})
    allids=pd.DataFrame({"sid":sorted(c.sid.unique())}).set_index("sid")
    k=allids.join(k).fillna(0).astype(int)
    k["listed_other"]=k.listed_total-k.listed_bombus
    assert k.listed_other.ge(0).all()
    audit={"rows":len(c),"valid_binomial_rows":int(valid.sum()),
           "unique_island_taxon_pairs":len(state),"conflicting_pairs_excluded":int(conflict.sum()),
           "retained_pairs":len(s),"retained_bombus_pairs":int(s.bombus.sum()),
           "retained_bombus_labels":int(s.loc[s.bombus,"taxon"].nunique()),
           "uncertain_included":include_uncertain}
    return k.reset_index(),audit

def support(d):
    q=d[d.listed_total.eq(d.FinalRichNat)&d.listed_total.gt(0)]
    pos=q.listed_bombus.gt(0)
    return {"islands_before_reconciliation":len(d),"exact_total_nonzero_islands":len(q),
            "exact_total_blocks":int(q.spatial_block.nunique()),
            "exact_total_with_bombus_record":int(pos.sum()),
            "exact_total_without_bombus_record":int((~pos).sum()),
            "positive_blocks":int(q.loc[pos,"spatial_block"].nunique()),
            "zero_record_blocks":int(q.loc[~pos,"spatial_block"].nunique()),
            "published_minus_listed_summary":b_summary(d.FinalRichNat-d.listed_total)}

def b_summary(x):
    x=x.dropna()
    return {"n":len(x),"min":float(x.min()) if len(x) else None,
            "median":float(x.median()) if len(x) else None,"max":float(x.max()) if len(x) else None}

def fit_specificity(d,conditional,effort="published",strict_coverage=False):
    d=a.prepare(d,conditional=conditional)
    if strict_coverage:d=d[d.Cov.ge(.8)&d.n_records.ge(10)].copy()
    before=support(d)
    d=d[d.listed_total.eq(d.FinalRichNat)&d.listed_total.gt(0)].copy()
    d["bombus10"]=10*d.listed_bombus/d.listed_total
    cols=[b.DIST,*b.COV]
    if effort=="published":cols+=["effort"]
    elif effort=="raw":cols+=["raw_effort"]
    if conditional:cols+=["sc"]
    cols+=["bee","bombus10"]
    y=END+"_y"
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,y,"spatial_block"])
    d=d[d.spatial_block.astype(str).str.strip().ne("")].sort_values("island_id")
    after=support(d)
    n=len(d);g=int(d.spatial_block.nunique())
    out={"support_before":before,"support_complete":after,"n":n,"blocks":g}
    if n<50 or g<10 or min(after["exact_total_with_bombus_record"],after["exact_total_without_bombus_record"])<10 or min(after["positive_blocks"],after["zero_record_blocks"])<5:
        return out|{"status":"insufficient_composition_support"}
    x=b.design(d,cols)
    if x is None:return out|{"status":"constant_predictor"}
    # b.design retains raw bee units but standardizes other predictors.
    # Restore composition units: one unit equals a 10 percentage point share.
    x[:,-1]*=d.bombus10.to_numpy(float).std()
    yy=d[y].to_numpy(float);blocks=d.spatial_block.to_numpy(str)
    r=b.fit(x,yy,blocks,x.shape[1]-1)
    if r["status"]!="fit":return out|r
    out.update(r)
    out["total_only_same_rows"]=b.fit(x[:,:-1],yy,blocks,x.shape[1]-2)
    out["total_plus_composition_same_rows"]=b.fit(x,yy,blocks,x.shape[1]-2)
    out["incremental_block_cv"]=b.cv(d,yy,cols)
    resid=x[:,-1]-x[:,:-1]@np.linalg.lstsq(x[:,:-1],x[:,-1],rcond=None)[0]
    out["composition_residual_sd"]=float(np.std(resid))
    loo=[]
    for block in sorted(set(blocks)):
        ok=blocks!=block
        if np.linalg.matrix_rank(x[ok])==x.shape[1]:
            loo.append(float(np.linalg.lstsq(x[ok],yy[ok],rcond=None)[0][-1]))
    out["leave_one_block"]={"valid":len(loo),"min":min(loo) if loo else None,"max":max(loo) if loo else None}
    return out

def self_test():
    c=pd.DataFrame({"OBJECTID_1":["1"]*5+["2"]*3,
       "Corrected":["Bombus testus","Bombus testus","Apis testus","Ceratina sp.","Bombus dubius",
                    "Bombus testus","Bombus testus","Apis testus"],
       "Uncertain":["0","0","0","0","1","0","0","0"],
       "NonNative":["0","0","0","0","0","0","1","0"]})
    k,audit=checklist_counts(c)
    assert k.listed_total.tolist()==[2,1] and k.listed_bombus.tolist()==[1,0]
    assert audit["conflicting_pairs_excluded"]==1
    q,_=checklist_counts(c,True);assert q.listed_total.tolist()==[3,1]
    # Reconciliation and share units.
    d=k.assign(FinalRichNat=[2,2],spatial_block=["a","b"])
    assert support(d)["exact_total_nonzero_islands"]==1
    rng=np.random.default_rng(3);n=120
    x=pd.DataFrame({"bee":rng.normal(size=n),"bombus10":rng.uniform(0,5,n),"z":rng.normal(size=n)})
    xx=b.design(x,["z","bee","bombus10"]);xx[:,-1]*=x.bombus10.to_numpy().std()
    y=.5-.02*x.bombus10.to_numpy()+.01*x.bee.to_numpy()+rng.normal(0,.001,n)
    fit=b.fit(xx,y,np.repeat(np.arange(20),6),3)
    assert fit["status"]=="fit" and abs(fit["beta"]+.02)<.001
    print("MARSHALL_BOMBUS_SPECIFICITY_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==PARENT_SHA
    parent=json.loads(arg.parent.read_text())
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    audits=[];rows=[]
    for uncertain in (False,True):
        k,au=checklist_counts(c,uncertain);audits.append(au)
        for scope,f in frames.items():
            d=f[f.analysis_regime.eq(REGION)].merge(k,on="sid",validate="one_to_one")
            for conditional in (False,True):
                for effort,coverage in (("published",False),("raw",False),("none",False),("published",True)):
                    r=fit_specificity(d,conditional,effort,coverage)
                    rows.append({"scope":scope,"uncertain_included":uncertain,"sc_conditioned":conditional,
                                 "effort":effort,"strict_coverage":coverage}|r)
    primary=[r for r in rows if r["scope"]=="all_recorded" and not r["uncertain_included"] and r["effort"]=="published" and not r["strict_coverage"]]
    assert len(primary)==2 and len(rows)==48
    b.holm(primary)
    result={"source_doi":b.DOI,"source_sha256":b.DATA_SHA,"parent_sha256":PARENT_SHA,
      "primary_parent_replay":22,"protected_source_hashes":b.LOCK,"checklist_audits":audits,"panels":rows,
      "estimand":"At fixed log10(published total+1), change in shallow/open tube share per 10 percentage points of recorded Bombus share. Exact positive published total reconstruction required using unique binomials with NonNative=0 and primary Uncertain=0, excluding conflicting pairs. 50 islands/10 blocks and >=10 islands/5 blocks in each recorded zero/positive class. CR1 spatial t; Holm2 primary unconditioned and common SC. Same-row total-only comparison, incremental blocked CV and deletion sensitivity.",
      "warning":"Outcome-selected post-hoc specificity diagnostic. Checklist flags are source annotations, not independent verified nativeness; zero means no retained named record, not absence, adequate non-detection or disrupted channel. No regional source applicability, service, historical loss, causation, or Article A/B change. Failed support is not biological null."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("MARSHALL_BOMBUS_SPECIFICITY_AUDIT "+json.dumps(audits,allow_nan=False),flush=True)
    for r in rows:print("MARSHALL_BOMBUS_SPECIFICITY_PANEL "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
