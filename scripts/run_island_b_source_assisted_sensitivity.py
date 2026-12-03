"""Conditional source-assisted status-resolution selection; no status promotion.

Reproduce frozen source and original effects before any selection-only summaries.
No protected row, source name, or identifier appears in aggregate output.
"""
from __future__ import annotations
import argparse, hashlib, json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import geopandas as gpd
# Current flora reference and historical matcher live in different versions
# of the same ordinary Python package. Keep current modules first, append
# the pinned historical module directory, and check the used helper.
import ast
import inspect
import island_v2
from island_v2 import flora_status_support as current_status
from pathlib import Path
historical_pkg = Path(__file__).resolve().parents[1] / "work/historical/src/island_v2"
matcher_path = historical_pkg / "gift_floristic_status_match.py"
matcher_bytes = matcher_path.read_bytes()
assert hashlib.sha1(("blob "+str(len(matcher_bytes))+"\0").encode()+matcher_bytes).hexdigest()=="c477e7d405871c8ab60bf2136a84f8fd7b82bbea"
def text_function_ast(source):
    return ast.dump(next(x for x in ast.parse(source).body if isinstance(x, ast.FunctionDef) and x.name=="_text"),include_attributes=False)
assert text_function_ast(inspect.getsource(current_status)) == text_function_ast((historical_pkg/"flora_status_support.py").read_text())
island_v2.__path__.append(str(historical_pkg))
import island_b_status_frame_core as old
import run_island_b_glonaf_priority_status as gl
assert Path(inspect.getfile(gl.match_gift_islands_to_gshhg)).resolve()==matcher_path.resolve()

from run_island_b_native_status_budget import load
from run_island_b_priority_gift_source import priorities
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import AxisGeometry, _complete_direct, _by_genus, strict_direct_928_flora
TERMS=old.TERMS
COLS=[f"{b}_{k}_{fr}_{t}" for b in old.BINS for k in old.KINDS for fr in ("B","N","N_minus_B") for t in TERMS]
REGIONS=("tropical","northern_midlatitude")
SCOPES=("original","catalogue","broad_union","strong_strict_union","strong_strict_exact_union","agreement_only")
PREV_GLO="b91573676bdb736f063bd14d23fa3dd314fed474720ee2251b41ac392c4c3eb3"
PREV_FRAME="7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90"

def read_verified(p,digest):
    b=p.read_bytes()
    assert hashlib.sha256(b).hexdigest()==digest
    return json.loads(b)

def source_review(root,folder,poly,pdf,prev):
    receipt=gl.verify_files(folder)
    assert receipt==prev["source_files"]
    data={k:gl.table(folder,k) for k in ("flora2","taxon_wcvp","list","reference","region")}
    audit={}
    fl,ts=gl.public_join(data,audit,folder)
    assert len(fl)==340759
    assert audit["key_audit"]==prev["key_audit"]
    tx,ls,rf,reg=(ts[k] for k in ("taxon_wcvp","list","reference","region"))
    q,u,f,_=priorities(root)
    d,_=load(root)
    eligible=d[(d.region=="tropical")&(d.g>=10)&(d.donor>=10)].copy()
    assert len(eligible)==42
    geo=gpd.read_file(poly).to_crs(4326)
    assert len(geo)==8265 and geo.island_id.is_unique and set(f.island_id)<=set(geo.island_id)
    cat,entries,catmap=gl.catalogue(q,u,f,geo,pdf)
    all_f=f[f.island_id.isin(eligible.key)].copy()
    all_cat={};cat_conflict=set()
    for row in all_f.itertuples():
        place=catmap.get(row.island_id)
        if place is None:continue
        key=(row.island_id,row.accepted_species)
        vals={v for pl,v in entries.get(row.accepted_species,set()) if pl==place}
        if len(vals)==1:all_cat[key]=next(iter(vals))
        elif len(vals)>1:cat_conflict.add(key)
    refs=gl.bibliography(rf)
    assert dict(Counter(refs.values()))==prev["reference_class_counts"]
    maps,gm=gl.map_regions(folder,reg,geo,eligible)
    assert gm==prev["geometry"]
    mp=maps[["entity_ID","island_id","strong"]].rename(columns={"entity_ID":"region_id"})
    mp["region_id"]=mp.region_id.map(gl.idstr)
    x=fl[fl.region_id.isin(mp.region_id)].merge(mp,on="region_id",validate="many_to_one")
    fields=["id","region_id","ref_id","taxon_group_id","naturalized_explicit_id","casuals_listed","cultivated_listed"]
    x=x.merge(ls[fields].rename(columns={"id":"list_id","region_id":"list_region","ref_id":"list_ref"}),on="list_id",validate="many_to_one")
    assert x.region_id.eq(x.list_region).all() and x.ref_id.eq(x.list_ref).all()
    fields=["id","taxa_accepted","wcvp_taxon_status","wcvp_taxon_rank","accepted_plant_name_id","taxon_corrected","taxon_orig","taxa_and_authors_accepted"]
    x=x.merge(tx[fields].rename(columns={"id":"taxon_wcvp_id"}),on="taxon_wcvp_id",validate="many_to_one")
    good=x.wcvp_taxon_status.str.casefold().eq("accepted")&x.wcvp_taxon_rank.str.casefold().eq("species")&x.accepted_plant_name_id.ne("")&x.accepted_plant_name_id.ne("NA")&x.taxa_accepted.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+")
    x=x[good].copy()
    x["accepted_species"]=x.taxa_accepted
    x["exact_source_name"]=x.taxon_corrected.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_corrected.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["raw_name_exact"]=x.taxon_orig.map(gl.norm).eq(x.taxa_accepted.map(gl.norm))|x.taxon_orig.map(gl.norm).eq(x.taxa_and_authors_accepted.map(gl.norm))
    x["strict_list"]=x.naturalized_explicit_id.eq("1")&x.casuals_listed.eq("0")&x.cultivated_listed.eq("0")&x.taxon_group_id.isin(["1","2","3"])
    x["reference_class"]=x.ref_id.map(refs)
    # Only source-linked, exact original-roster pairs in the analysis.
    y=x.merge(all_f[["island_id","accepted_species","origin_status"]],on=["island_id","accepted_species"],how="inner",validate="many_to_one")
    scopes={"broad":y,"strong_strict":y[y.strong&y.strict_list],
            "strong_strict_exact":y[y.strong&y.strict_list&y.exact_source_name]}
    sets={k:set(zip(z.island_id,z.accepted_species)) for k,z in scopes.items()}
    orig={(r.island_id,r.accepted_species):r.origin_status for r in all_f.itertuples()}
    unknown={k for k,v in orig.items() if v=="unresolved"}
    cat_u={k:v for k,v in all_cat.items() if k in unknown}
    cat_i={k for k,v in cat_u.items() if v=="introduced"}
    assert len(cat_u)==171 and len(cat_i)==154
    cat_i_all={k for k,v in all_cat.items() if v=="introduced"}
    cat_n_all={k for k,v in all_cat.items() if v=="native"}
    # Replay the previous per-scope union and support exactly before applying
    # the more conservative all-scope conflict exclusion.
    replay={}
    for k,oldname in (("broad","broad_geometry"),("strong_strict","strong_strict_list"),("strong_strict_exact","strong_strict_exact_source_name")):
        gu=sets[k]&unknown
        conflict={z for z in gu if cat_u.get(z)=="native"}
        union=(cat_i|gu)-conflict
        cnt=Counter(z[0] for z in union)
        for n in (10,15):
            t=eligible[(eligible.g>=n)&(eligible.donor>=n)]
            hyp=t[((t.r+t.key.map(cnt).fillna(0))*2>=t.t)]
            prior=next(a for a in prev["all_eligible_union_panels"] if a["scope"]==oldname+"__all_references__introduced_only" and a["n"]==n and a["resolved_percent"]==50)
            assert len(gu)==prior["glonaf_unique_candidate_rows"] and len(conflict)==prior["conflicting_candidate_rows"]
            assert old.support(hyp)==prior["hypothetical_all_candidate_support"]
            replay[f"{k}_n{n}"]=old.support(hyp)
    broad_conflict=cat_n_all&sets["broad"]
    excluded=broad_conflict|cat_conflict
    candidates={"original":set(),"catalogue":cat_i-excluded,
         "broad_union":(cat_i|(sets["broad"]&unknown))-excluded,
         "strong_strict_union":(cat_i|(sets["strong_strict"]&unknown))-excluded,
         "strong_strict_exact_union":(cat_i|(sets["strong_strict_exact"]&unknown))-excluded,
         "agreement_only":(cat_i&sets["strong_strict_exact"])-excluded}
    assert all(v<=unknown for v in candidates.values())
    known_conflicts={k for k,v in orig.items() if (v=="native" and k in (cat_i_all|sets["broad"])) or (v=="introduced" and k in cat_n_all)}
    known_strict={k for k,v in orig.items() if (v=="native" and k in (cat_i_all|sets["strong_strict_exact"])) or (v=="introduced" and k in cat_n_all)}
    assert not known_conflicts&unknown
    cf_native={k for k in known_conflicts if orig[k]=="native"}
    # Check previously reported priority-specific discordance.
    gl_known={k for k in sets["broad"] if orig[k]!="unresolved" and k[0] in set(q.key)}
    assert sum(orig[k]=="native" for k in gl_known)==prev["known_priority_labels_disagree"]
    assert sum(orig[k]=="introduced" for k in gl_known)==prev["known_priority_labels_agree"]
    # Source-level provenance: distinguish corrected-name exactness from raw
    # verbatim-name exactness and independent provider vs underlying reference.
    source_summary=dict(previous_support_replay=replay,all_broad_source_conflicts_on_unknown=int(len(broad_conflict&unknown)),
         within_catalogue_conflicts_on_unknown=int(len(cat_conflict&unknown)),
         all_known_disputed_rows=len(known_conflicts),all_known_disputed_native_rows=len(cf_native),
         all_known_disputed_introduced_rows=len(known_conflicts-cf_native),
         strict_known_disputed_rows=len(known_strict),strict_known_disputed_native_rows=sum(orig[k]=="native" for k in known_strict),
         strong_strict_raw_name_exact_source_rows=int((y.strong&y.strict_list&y.raw_name_exact).sum()),
         candidate_counts={k:len(v) for k,v in candidates.items()},
         source_review_scope="positive provider record, exact accepted name, verified geometry/list/reference; not independent proof of physical-island origin")
    return candidates,known_conflicts,cf_native,source_summary

def original_frames(root,old_receipt,cf_native):
    for p,h in INPUTS.items():assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    ledger=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    flora=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species","origin_status"])
    original,gate=strict_direct_928_flora(ledger,flora)
    triple=_complete_direct(ledger);original=original[original.accepted_species.isin(triple.index)]
    assert len(triple)==2234 and gate["n_original_eligible_islands"]==928 and len(original)==81635
    assert original.origin_status.value_counts().to_dict()=={"unresolved":71745,"native":7536,"introduced":2354}
    geo=pd.read_csv(root/"fixed/isolation/results/purpose_shortest_island_data.csv",usecols=["island_id","analysis_regime","spatial_block"]).drop_duplicates().set_index("island_id")
    src=pd.read_csv(root/"fixed/source/result/island_source_assignments.csv.gz",usecols=["island_id","source_mode","source_rank","entity_ID"])
    src=src[src.island_id.isin(original.island_id)&src.source_mode.eq("geo_k5")&src.source_rank.between(1,5)]
    assert geo.index.is_unique and not src.duplicated(["island_id","source_rank"]).any()
    donors=src.sort_values(["island_id","source_rank"]).groupby("island_id").entity_ID.agg(tuple).to_dict()
    main=pd.read_csv(root/"fixed/source/source/gift_native_mainland_flora.csv.gz",usecols=["entity_ID","work_species"])
    gift=main[main.work_species.isin(triple.index)].groupby("entity_ID").work_species.agg(set).to_dict()
    ref=AxisGeometry(triple);rows=[];reduced=[]
    conflict=defaultdict(set)
    for i,s in cf_native:conflict[i].add(s)
    for i,x in original.groupby("island_id",sort=True):
        all_names=set(x.accepted_species);nat=set(x.loc[x.origin_status.eq("native"),"accepted_species"])
        ng=_by_genus(nat)
        if len(ng)<10:continue
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        donor=set().union(*(gift.get(j,set()) for j in ds))-all_names
        bg=_by_genus(all_names);dg=_by_genus(donor)
        if len(dg)<10:continue
        en=set(x.loc[~x.origin_status.eq("introduced"),"accepted_species"])
        eg=_by_genus(en);gg={k:eg[k] for k in ng}
        frames={k:ref.roster(v) for k,v in (("B",bg),("E",eg),("G",gg),("N",ng),("D",dg))}
        kept=nat-conflict[i];kg=_by_genus(kept)
        for n in (10,15):
            if min(len(ng),len(dg))<n:continue
            z={k:ref.score(v,n) for k,v in frames.items()}
            meta=dict(key=i,n=n,region=str(geo.at[i,"analysis_regime"]),block=str(geo.at[i,"spatial_block"]),source=int(ds[0]),
                n_carriers=len(nat),t=len(all_names),r=int(x.origin_status.isin(("native","introduced")).sum()),
                resolved_fraction=float(x.origin_status.isin(("native","introduced")).mean()),
                native_fraction_of_E_genera=len(ng)/len(eg),native_fraction_of_E_species=len(nat)/len(en))
            row=old.make_row(meta,z,z["D"]);rows.append(row)
            if len(kg)<n:continue
            # Boundary only: contested documented native names removed,
            # never reclassified as introduced. No change to B or donor.
            out=dict(meta)
            kn=z["N"] if kept==nat else ref.score(ref.roster(kg),n)
            for b in old.BINS:
                for k in ("rare","common"):
                    for t in TERMS:
                        pre=f"{b}_{k}_";bb=z["B"][(b,k)][t];nn=kn[(b,k)][t];dd=z["D"][(b,k)][t]
                        out[pre+"B_"+t]=bb-dd;out[pre+"N_"+t]=nn-dd;out[pre+"N_minus_B_"+t]=nn-bb
                for fr in ("B","N","N_minus_B"):
                    for t in TERMS:out[f"{b}_rare_minus_common_{fr}_{t}"]=out[f"{b}_rare_{fr}_{t}"]-out[f"{b}_common_{fr}_{t}"]
            reduced.append(out)
    data=pd.DataFrame(rows);assert len(data)==258
    assert not data.duplicated(["key","n"]).any()
    checked=0
    for p in old_receipt["panels"]:
        q=old.select(data[(data.n==p["n"])&(data.region==p["region"])],p["stratum"])
        assert old.support(q)==p["support"] and old.enough(q)==p["estimable"]
        if p["estimable"]:
            for g in ("block","source"):
                z=q.groupby(g)[list(p["estimates"][g])].mean().mean()
                for c,e in p["estimates"][g].items():
                    assert abs(z[c]-e["estimate"])<1e-10
                    checked+=1
    assert checked==4608
    return data,pd.DataFrame(reduced),checked

def seed(*label):
    return int.from_bytes(hashlib.sha256("|".join(map(str,(20261213,*label))).encode()).digest()[:8],"big")

def stats(q,g,label):
    a=q.groupby(g,sort=True)[COLS].mean().to_numpy()
    assert np.isfinite(a).all()
    w=np.random.default_rng(seed(*label,g)).multinomial(len(a),np.full(len(a),1/len(a)),size=1999)
    ci=np.quantile(w@a/len(a),[.025,.975],axis=0)
    mu=a.mean(axis=0)
    return {c:dict(estimate=float(mu[i]),interval=ci[:,i].tolist()) for i,c in enumerate(COLS)}

def joint(a,b,g,label):
    s=dict(tropical_support=old.support(a),north_support=old.support(b),estimable=old.enough(a) and old.enough(b))
    if not s["estimable"]:return s
    A=a.groupby(g,sort=True)[COLS].mean();B=b.groupby(g,sort=True)[COLS].mean()
    ids=A.index.union(B.index);x=A.reindex(ids).to_numpy();y=B.reindex(ids).to_numpy()
    xa=np.isfinite(x[:,0]);ya=np.isfinite(y[:,0])
    assert np.isfinite(x[xa]).all() and np.isfinite(y[ya]).all()
    w=np.random.default_rng(seed(*label,g,"regional")).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=1999)
    na=w@xa.astype(float);nb=w@ya.astype(float);ok=(na>0)&(nb>0);assert ok.sum()>=1980
    d=(w[ok]@np.nan_to_num(x))/na[ok,None]-(w[ok]@np.nan_to_num(y))/nb[ok,None]
    ci=np.quantile(d,[.025,.975],axis=0);m=A.mean().to_numpy()-B.mean().to_numpy()
    s.update(overlap_clusters=int((xa&ya).sum()),valid_draws=int(ok.sum()),estimates={c:dict(estimate=float(m[i]),interval=ci[:,i].tolist()) for i,c in enumerate(COLS)})
    return s

def summarize(data,reduced,candidates,conflicts):
    panels=[];north=[]
    for n in (10,15):
        b=data[(data.n==n)&data.region.eq("northern_midlatitude")]
        assert len(b)==(88 if n==10 else 82)
        for label,t in (("original_resolved50",b[b.r*2>=b.t]),("all_native_eligible",b)):
            north.append(dict(n=n,scope=label,support=old.support(t),estimable=old.enough(t),
                         estimates={g:stats(t,g,(n,label,"north")) for g in ("block","source")} if old.enough(t) else {}))
        c=Counter(i for i,_ in conflicts)
        for scope in SCOPES:
            count=Counter(i for i,_ in candidates[scope])
            for mode,frame in (("unchanged_native",data),("exclude_disputed_known_native",reduced)):
                t=frame[(frame.n==n)&frame.region.eq("tropical")].copy()
                t["candidate_count"]=t.key.map(count).fillna(0).astype(int)
                t["disputed_count"]=t.key.map(c).fillna(0).astype(int) if mode!="unchanged_native" else 0
                t["hypothetical_resolved"]=t.r+t.candidate_count-t.disputed_count
                assert (t.hypothetical_resolved<=t.t).all()
                t=t[t.hypothetical_resolved*2>=t.t].copy()
                s=dict(n=n,scope=scope,mode=mode,support=old.support(t),estimable=old.enough(t),
                     status_is_candidate_not_literal=True)
                if s["estimable"]:
                    s.update(candidate_rows_in_qualified_islands=int(t.candidate_count.sum()),
                             median_candidate_assisted_resolution=float((t.hypothetical_resolved/t.t).median()),
                             estimates={g:stats(t,g,(n,scope,mode,"trop")) for g in ("block","source")})
                s["regional_contrasts"]={}
                for nl,nt in (("original_resolved50",b[b.r*2>=b.t]),("all_native_eligible",b)):
                    s["regional_contrasts"][nl]={g:joint(t,nt,g,(n,scope,mode,nl)) for g in ("block","source")}
                panels.append(s)
    return panels,north

def main(a):
    prev=read_verified(a.prior_glonaf,PREV_GLO);frame=read_verified(a.prior_frame,PREV_FRAME)
    candidates,conflicts,cf_native,review=source_review(a.root,a.folder,a.poly,a.pdf,prev)
    print("Verified source union support and conflict counts replayed",flush=True)
    data,reduced,checked=original_frames(a.root,frame,cf_native)
    print("All 4608 historical point estimates replayed",flush=True)
    panels,north=summarize(data,reduced,candidates,conflicts)
    result=dict(status="post_result_source_assisted_selection_boundary_not_literal_resolution",
        original_primary_unchanged=True,original_origin_labels_changed=0,
        original_roster_changed=0,new_traits_promoted=0,original_reference_species=2234,original_parent=928,
        historical_status_frame_points_replayed=checked,source_review=review,north=north,panels=panels,
        bootstrap_draws=1999,seed=20261213,minimum_support=[30,10,10],
        limits="Source assistance is tropical-only. Selection-only unchanged native outcomes; conflict removal is a sensitivity, not corrected labels. Neither establishes true native assembly or independent replication.")
    text=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in text for k in ("key","island_id","accepted_species","entity_ID","list_ID","ref_ID","spatial_block","longitude","latitude"))
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(text+"\n")
    print("Source review, historical point replay and conditional selection sensitivities complete")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","poly","pdf","prior-glonaf","prior-frame","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:main(a)
    except Exception as e:
        import traceback
        last=traceback.extract_tb(e.__traceback__)[-1]
        raise SystemExit("Source-assisted sensitivity stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
