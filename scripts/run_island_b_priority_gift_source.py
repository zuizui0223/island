"""Priority GIFT source recovery. Exact historical scope; no status promotion."""
import argparse,hashlib,itertools,json,math,os
from pathlib import Path
from collections import Counter
import geopandas as gpd
import numpy as np
import pandas as pd
from run_island_b_native_status_budget import load
from island_v2.gift_floristic_status_match import match_gift_islands_to_gshhg,build_status_ledger,prepare_list_metadata
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def support(q):
    return dict(islands=int(len(q)),blocks=int(q.block.nunique()),sources=int(q.source.nunique()))
def priorities(root):
    d,f=load(root)
    t=d[(d.region=="tropical")&(d.g>=15)&(d.donor>=15)].copy()
    t["cost"]=np.maximum((50*t.t+99)//100-t.r,0)
    base=t[t.cost.eq(0)];z=t[t.cost.gt(0)].reset_index(drop=True)
    assert len(base)==17 and len(z)==19
    full=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
        usecols=["island_id","accepted_species","n_status_rows","status_source","status_conflict","endemic_status","floristic_status"])
    u=f[f.origin_status.eq("unresolved")].merge(full,on=["island_id","accepted_species"],validate="one_to_one")
    z["existing_rows"]=z.key.map(u[u.n_status_rows.notna()].groupby("island_id").size()).fillna(0).astype(int)
    z["reuse_capacity"]=np.minimum(z.existing_rows,z.cost)
    costs=z.cost.to_numpy();reuse=z.reuse_capacity.to_numpy();bs=z.block.tolist();ss=z.source.tolist();B=set(base.block);S=set(base.source)
    opt=math.inf;sets=[];feasible=0
    for ix in itertools.combinations(range(len(z)),13):
        b=len(B|{bs[i] for i in ix});s=len(S|{ss[i] for i in ix})
        if b<10 or s<10:continue
        feasible+=1;v=sum(int(costs[i]) for i in ix)
        if v<opt:opt=v;sets=[ix]
        elif v==opt:sets.append(ix)
    assert opt==57 and len(sets)==2 and feasible==27011
    alternatives=[]
    for ix in sets:
        q=z.iloc[list(ix)];sel=u[u.island_id.isin(q.key)]
        alternatives.append(dict(required_labels=int(q.cost.sum()),existing_source_capacity=int(q.reuse_capacity.sum()),
            new_source_minimum=int((q.cost-q.reuse_capacity).sum()),existing_source_rows=int(sel.n_status_rows.notna().sum()),
            unknown_rows=int(len(sel)),additional_islands=13,**{k:v for k,v in support(pd.concat([base,q])).items()}))
    ix=max(sets,key=lambda ix:(sum(int(reuse[i]) for i in ix),len(B|{bs[i] for i in ix}),len(S|{ss[i] for i in ix}),tuple(-i for i in ix)))
    q=z.iloc[list(ix)].copy();u=u[u.island_id.isin(q.key)].copy()
    assert len(u)==600 and int(u.n_status_rows.notna().sum())==239 and int(q.reuse_capacity.sum())==53
    previous=u[u.n_status_rows.notna()]
    assert previous.n_status_rows.eq(1).all() and previous.status_source.eq("GIFT_origin+WCVP_endemism").all()
    assert previous.endemic_status.eq("unresolved").all() and previous.floristic_status.eq("unresolved").all()
    assert not previous.status_conflict.any()
    return q,u,f,dict(minimum_labels=57,feasible_combinations=feasible,alternative_count=len(sets),
        alternatives=sorted(alternatives,key=lambda x:x["existing_source_capacity"]),
        preferred_existing_source_capacity=53,preferred_new_source_minimum=4)

def run(root,folder,polygons,out):
    q,u,f,priority=priorities(root)
    meta=pd.read_csv(folder/"metadata.csv",dtype=str).fillna("")
    check=pd.read_csv(folder/"checklists.csv",dtype=str).fillna("")
    refs=pd.read_csv(folder/"references.csv",dtype=str).fillna("")
    pm=prepare_list_metadata(meta)
    assert len(pm)>0 and set(pm.list_ID)<=set(check.list_ID)
    assert pm.list_ID.is_unique
    g=gpd.read_file(polygons);assert len(g)==8265 and g.island_id.is_unique and set(f.island_id)<=set(g.island_id)
    gs=gpd.read_file(folder/"shapes.gpkg")
    matches,spatial=match_gift_islands_to_gshhg(gs,g,min_bidirectional_overlap=.70,min_iou=.50,ambiguity_margin=.20)
    acc=matches[matches.spatial_match_status.eq("accepted")]
    # Historical helper retains the original source reference and taxon safety notes.
    ledger,audit=build_status_ledger(check,meta,matches,f[["island_id","accepted_species"]],gift_version="3.2")
    if ledger.empty or audit.empty:
        raise ValueError("No usable source-level matches for original reference")
    ids=set(refs.ref_ID.astype(str))
    assert set(audit.ref_ID.astype(str))-{"","nan"}<=ids
    keys=["island_id","accepted_species"]
    sub=audit.merge(u[keys+["n_status_rows"]],on=keys,how="inner",validate="many_to_one")
    matched=u.merge(sub[keys].drop_duplicates().assign(matched=True),on=keys,how="left",validate="one_to_one")
    matched["matched"]=matched["matched"].eq(True)
    positive=[];conflicts=0;unresolved=0;ref_ok=0
    for k,x in sub.groupby(keys,sort=True):
        a=set(x.origin_status)&{"native","introduced"}
        if len(a)>1:conflicts+=1;continue
        if not a:unresolved+=1;continue
        # Cited candidates only: explicit status from historical classifier,
        # references present in source metadata; all unresolved originals preserved.
        v=next(iter(a));y=x[x.origin_status.eq(v)]
        if not set(y.ref_ID.astype(str))<=ids or y.ref_ID.eq("").any():
            continue
        ref_ok+=1
        positive.append(dict(island_id=k[0],accepted_species=k[1],candidate=v))
    p=pd.DataFrame(positive,columns=keys+["candidate"])
    p=p.merge(u[keys+["n_status_rows"]],on=keys,validate="one_to_one")
    zz=q.copy();zz["candidate_count"]=zz.key.map(p.groupby("island_id").size()).fillna(0).astype(int)
    zz["covered_quota"]=np.minimum(zz.cost,zz.candidate_count)
    # Existing known labels retained; discordance explicitly counted.
    known=f[f.origin_status.ne("unresolved")].merge(audit[keys+["origin_status"]],on=keys,how="inner",suffixes=("_old","_recovered"))
    known=known[known.origin_status_recovered.isin(["native","introduced"])]
    same=int(known.origin_status_old.eq(known.origin_status_recovered).sum())
    diff=int(len(known)-same)
    result=dict(status="GIFT_3_2_retrieved_current_public_snapshot_review_only",
      original_reference=2234,original_parent=928,priority=priority,
      source_receipt=json.loads((folder/"manifest.json").read_text()),
      source_file_sha256={n:sha(folder/n) for n in ("metadata.csv","checklists.csv","references.csv","shapes.gpkg")},
      geometry_match_counts={str(k):int(v) for k,v in matches.spatial_match_status.value_counts().items()},
      original_priority_islands_with_accepted_geometry=int(q.key.isin(acc.island_id).sum()),
      matched_priority_rows=int(matched.matched.sum()),
      matched_existing_source_rows=int((matched.matched&matched.n_status_rows.notna()).sum()),
      matched_previously_unsourced_rows=int((matched.matched&matched.n_status_rows.isna()).sum()),
      recovered_priority_source_rows=int(len(sub)),
      recovered_priority_references=int(sub.ref_ID.nunique()),
      recovered_source_classification_counts={str(k):int(v) for k,v in sub.origin_status.value_counts().items()},
      recovered_source_note_counts={str(k or "no_specific_note"):int(v) for k,v in sub.status_note.value_counts().items()},
      unresolved_matched_pairs=int(unresolved),conflicting_matched_pairs=int(conflicts),
      candidate_counts={str(k):int(v) for k,v in p.candidate.value_counts().items()},
      existing_source_review_candidates=int(p.n_status_rows.notna().sum()),
      previously_unsourced_review_candidates=int(p.n_status_rows.isna().sum()),
      possible_quota_from_new_review_candidates=int(zz.covered_quota.sum()),
      islands_whose_quota_could_be_met=int(zz.candidate_count.ge(zz.cost).sum()),
      known_label_source_rows_agree=same,known_label_source_rows_disagree=diff,
      new_origin_labels_promoted=0,new_traits_promoted=0,no_effect_fit=True,
      limitation="Source-level status review candidates only; original names and reference context require manual validation. Same version is not guaranteed historical byte identity. Absence never implies origin.")
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("island_id","accepted_species","entity_ID","list_ID","ref_ID","spatial_block","source_signature","longitude","latitude"))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")
    print("Anonymous priority source recovery audit complete; no status changes")
if __name__=="__main__":
    a=argparse.ArgumentParser()
    for k in ("root","folder","polygons","output"):a.add_argument("--"+k,type=Path,required=True)
    x=a.parse_args()
    try:run(x.root,x.folder,x.polygons,x.output)
    except Exception as e:raise SystemExit("Source recovery stopped: "+type(e).__name__) from None
