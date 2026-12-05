"""Complete-checklist trait carrier opportunity; public botanical-country concordance."""
import argparse,hashlib,json,re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from run_island_b_checklist_join import hawaii_data,geography,book,verify,val
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import _complete_direct,_by_genus,strict_direct_928_flora
LABELS=("Cuba","Jamaica","Dominica","Barbados","Aruba","Bonaire","Curacao","Saba","Sint Eustatius","St. Lucia","Montserrat")

def caribbean(p):
    verify(p,"caribbean");w=book(p);sh=w["All trees"]
    it=sh.values;next(it);cols=list(map(val,next(it)));rows=list(it);w.close()
    assert len(rows)==3442 and cols.count("native_to_botanical_countries")==1
    j=cols.index("native_to_botanical_countries")
    fields=[val(x[j]) for x in rows]
    delimiters=(",",";","|")
    # Diagnostic only: check each possible exact-token interpretation independently.
    counts={d:sum(d in f for f in fields) for d in delimiters}
    marker={}
    for label in LABELS:
        assert cols.count(label)==1
        k=cols.index(label);x=[val(r[k])=="+" for r in rows]
        assert set(val(r[k]) for r in rows)<={"+",""}
        slot={"marker_positive":sum(x)}
        for d in delimiters:
            y=[label in [v.strip() for v in s.split(d)] for s in fields]
            slot[d]={"positive_in_field":sum(y),"both_positive":sum(a and b for a,b in zip(x,y)),
                     "marker_only":sum(a and not b for a,b in zip(x,y)),
                     "field_only":sum(b and not a for a,b in zip(x,y))}
        marker[label]=slot
    return dict(rows=len(rows),delimiter_occurrences=counts,concordance=marker,
                botanical_country_not_literal_island=True,independent_origin_not_established=True)

def run(folder,root,polygons,out):
    for p,h in INPUTS.items():
        assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    l=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
         usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    f=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",
         usecols=["island_id","accepted_species","origin_status"])
    ori,gate=strict_direct_928_flora(l,f);triple=_complete_direct(l);names=set(triple.index)
    ori=ori[ori.accepted_species.isin(names)]
    assert gate["n_original_eligible_islands"]==928 and len(names)==2234 and len(ori)==81635
    ca,hr=hawaii_data(folder/"hawaii.xlsx")
    geo,mapped,receipt=geography(root,polygons,hr["island_codebook_verified"])
    assert set(ori.island_id).issubset(set(geo.island_id))
    mapped={c:i for c,i in mapped.items() if i in set(ori.island_id)}
    assert len(mapped)==6
    scopes={"strict_single_island_endemic":{"native_strict"},"archipelago_native_present_inclusive":{"native_strict","archipelago_native_present"},"introduced_naturalized":{"introduced"}}
    res={}
    for label,valid in scopes.items():
        rows=[]
        for c,i in mapped.items():
            v=set(ca.loc[ca.code.eq(c)&ca.candidate.isin(valid),"accepted_species"])
            direct=v&names;local=set(ori.loc[ori.island_id.eq(i),"accepted_species"])
            overlap=direct&local
            rows.append(dict(provider=len(v),global_carriers=len(direct),original_local_carriers=len(overlap),
                             absent_global=len(v-direct),missing_only_local=len(direct-overlap),
                             global_genera=len(_by_genus(direct)),original_local_genera=len(_by_genus(overlap)),
                             coverage_global=len(direct)/len(v) if v else None))
        a=pd.DataFrame(rows)
        assert (a.provider==a.absent_global+a.missing_only_local+a.original_local_carriers).all()
        res[label]=dict(covered_islands=len(a),provider_island_species_rows=int(a.provider.sum()),
          global_direct_carrier_rows=int(a.global_carriers.sum()),original_local_direct_carrier_rows=int(a.original_local_carriers.sum()),
          absent_from_global_direct_reference=int(a.absent_global.sum()),missing_only_original_roster=int(a.missing_only_local.sum()),
          median_global_reference_coverage=float(a.coverage_global.median()) if a.coverage_global.notna().any() else None,
          median_global_direct_genera=float(a.global_genera.median()),median_original_local_direct_genera=float(a.original_local_genera.median()),
          islands_global_direct_genera_ge10=int(a.global_genera.ge(10).sum()),islands_global_direct_genera_ge15=int(a.global_genera.ge(15).sum()),
          islands_local_direct_genera_ge10=int(a.original_local_genera.ge(10).sum()),islands_local_direct_genera_ge15=int(a.original_local_genera.ge(15).sum()))
    result=dict(status="complete_checklist_trait_carrier_opportunity_not_new_fit",source_parent=928,reference_species=2234,
        hawaii=res,caribbean=caribbean(folder/"caribbean.xlsx"),new_roster_rows_added=0,new_status_labels_promoted=0,
        limitations="Checklist scopes are not necessarily literal island-native; absent from complete reference is not absence of all trait evidence. No biological validation.")
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("island_id","accepted_species","entity_ID","spatial_block","source_signature","longitude","latitude"))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")
    print("Anonymous complete-checklist carrier opportunity and botanical country concordance complete")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("folder","root","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.folder,a.root,a.polygons,a.output)
    except Exception as e:raise SystemExit("Carrier audit stopped: "+type(e).__name__) from None
