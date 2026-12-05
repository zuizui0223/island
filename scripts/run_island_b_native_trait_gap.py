"""Audit missing exact Direct trait axes in native checklist scope; no new labels."""
import argparse,hashlib,itertools,json
from collections import Counter
from pathlib import Path
import pandas as pd
from run_island_b_checklist_join import hawaii_data,geography
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import _complete_direct,_by_genus,strict_direct_928_flora,TRAITS
AXES=tuple(TRAITS)
def run(folder,root,polygons,out):
    for p,h in INPUTS.items():assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    l=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
        usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    f=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species","origin_status"])
    ori,gate=strict_direct_928_flora(l,f);triple=_complete_direct(l);assert len(triple)==2234 and gate["n_original_eligible_islands"]==928
    ori=ori[ori.accepted_species.isin(triple.index)]
    good=l[l.trait_name.isin(AXES)&l.evidence_scope.eq("species_direct")&l.evidence_quality.isin(["high","medium"])&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains("|",regex=False)]
    assert not good.duplicated(["accepted_species","trait_name"]).any()
    axis={s:set(g.trait_name) for s,g in good.groupby("accepted_species")}
    assert {s for s,v in axis.items() if len(v)==3}==set(triple.index)
    multi=l[l.trait_name.isin(AXES)&l.evidence_scope.eq("species_direct")&l.evidence_quality.isin(["high","medium"])&l.normalized_value.notna()&l.normalized_value.astype(str).str.contains("|",regex=False)]
    multiaxes={s:set(g.trait_name) for s,g in multi.groupby("accepted_species")}
    ca,hr=hawaii_data(folder/"hawaii.xlsx")
    geo,mapped,receipt=geography(root,polygons,hr["island_codebook_verified"])
    assert set(ori.island_id).issubset(set(geo.island_id))
    mapped={c:i for c,i in mapped.items() if i in set(ori.island_id)}
    assert len(mapped)==6
    panels=[]
    scopes={"strict_single_island_endemic":{"native_strict"},"archipelago_native_present_inclusive":{"native_strict","archipelago_native_present"},"introduced_naturalized":{"introduced"}}
    for label,valid in scopes.items():
        for present_only in (False,True):
            per={};patterns=Counter();naxes=Counter();multicount=Counter();unique_names=set()
            for c,i in mapped.items():
                vs=set(ca.loc[ca.code.eq(c)&ca.candidate.isin(valid),"accepted_species"])
                if present_only:vs&=set(f.loc[f.island_id.eq(i),"accepted_species"])
                per[c]=vs;unique_names|=vs
                for s in vs:
                    missing=tuple(sorted(set(AXES)-axis.get(s,set())))
                    patterns[" + ".join(missing) if missing else "complete"]+=1
                    naxes[str(3-len(missing))]+=1
                    for a in multiaxes.get(s,set()):multicount[a]+=1
            scenarios=[]
            for max_missing in (0,1,2,3):
                ns={s for s in unique_names if 3-len(axis.get(s,set()))<=max_missing}
                cells={(s,a) for s in ns for a in AXES if a not in axis.get(s,set())}
                nc=[len(_by_genus(v&ns)) for v in per.values()]
                scenarios.append(dict(max_missing_axes=max_missing,unique_species_available_if_completed=len(ns),
                    unique_new_species_axis_cells=len(cells),missing_cells_by_axis=dict(Counter(a for s,a in cells)),
                    potential_islands_ge10=sum(x>=10 for x in nc),potential_islands_ge15=sum(x>=15 for x in nc),
                    median_potential_genera=float(pd.Series(nc).median())))
            panels.append(dict(scope=label,original_full_flora_presence_required=present_only,islands=6,
                 checklist_rows=sum(map(len,per.values())),unique_accepted_names=len(unique_names),
                 usable_axis_count=dict(naxes),missing_axis_patterns=dict(patterns),
                 multistate_island_species_axis_rows=dict(multicount),completion_upper_bound_scenarios=scenarios))
    for label,total,complete in [("strict_single_island_endemic",495,2),("archipelago_native_present_inclusive",2401,36),("introduced_naturalized",4051,330)]:
        x=next(p for p in panels if p["scope"]==label and not p["original_full_flora_presence_required"])
        assert x["checklist_rows"]==total and x["usable_axis_count"].get("3",0)==complete
    result=dict(status="native_trait_gap_opportunity_only",reference_species=2234,original_parent=928,
        baseline_complete_counts_verified=True,scenarios_are_upper_bounds=True,new_trait_cells_acquired=0,
        new_native_labels=0,new_roster_rows=0,panels=panels)
    txt=json.dumps(result,sort_keys=True,indent=2,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("island_id","accepted_species","entity_ID","spatial_block","source_signature","longitude","latitude"))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")
    print("All fixed native carrier baselines reproduced; anonymous missing-axis opportunity complete")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("folder","root","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.folder,a.root,a.polygons,a.output)
    except Exception as e:raise SystemExit("Trait-gap audit stopped: "+type(e).__name__) from None
