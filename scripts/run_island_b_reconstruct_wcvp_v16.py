"""Reconstruct independently versioned WCVP/TDWG scope; no identity export.
All intermediate files remain in original source workspace.
"""
from pathlib import Path
import argparse,hashlib,json
import pandas as pd
import geopandas as gpd
from island_v2.floristic_status_resolve import map_islands_to_tdwg_l3
from export_wcvp_native_ranges import export_ranges
def main():
    p=argparse.ArgumentParser()
    for k in ("root","bulk","islands","tdwg","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    h=hashlib.sha256(a.bulk.read_bytes()).hexdigest()
    if h!="d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa":
        raise ValueError("Kew bulk differs from pinned historical v16 checksum")
    t=pd.read_csv(a.root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
        usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"],dtype=str)
    cols=["flower_primary_color","floral_form","floral_symmetry"]
    t=t[t.trait_name.isin(cols)&t.evidence_scope.eq("species_direct")&t.evidence_quality.isin(["high","medium"])&t.normalized_value.notna()&~t.normalized_value.str.contains("|",regex=False)]
    tri=t.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=cols)
    assert len(tri)==2234
    a.out.mkdir(parents=True,exist_ok=True)
    target=a.out/"target.csv";tri.reset_index()[["accepted_species"]].to_csv(target,index=False)
    export_ranges(target,a.bulk,a.out)
    geo=gpd.read_file(a.islands);tdwg=gpd.read_file(a.tdwg)
    mapping=map_islands_to_tdwg_l3(geo,tdwg)
    f=pd.read_csv(a.root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species"],dtype=str)
    n=f[f.accepted_species.isin(tri.index)].groupby("island_id").accepted_species.nunique()
    ids=set(n[n>=30].index);assert len(ids)==928
    if len(mapping)!=8265 or not mapping.island_id.is_unique or not ids.issubset(set(mapping.island_id)):
        raise ValueError("historical island geometry ID universe mismatch")
    mp=a.out/"island_tdwg_l3_mapping.csv";mapping.to_csv(mp,index=False)
    md=hashlib.sha256(mp.read_bytes()).hexdigest()
    receipt={"wcvp_bulk_sha256":h,"wcvp_version":"16_20260604","tdwg_commit":"52da7828aba9d461dd133c27b3bd7a4407161f54",
      "gshhg_version":"2.3.7_h","mapping_rows":len(mapping),"accepted_mapping":int(mapping.tdwg_match_status.eq("accepted").sum()),
      "mapping_sha256":md,"old_mapping_sha_match":md=="e28351c297ab1ca7416b50b55a99fafd2c5d4ab6c8b984761fe987e0a57953b3",
      "all_original_928_island_ids_matched":True,"old_resolved_ledger_recovered":False}
    (a.out/"anonymous_wcvp_reconstruction_receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print("Version-pinned public WCVP and geometry reconstruction verified")
if __name__=="__main__":
    try:main()
    except Exception as e:raise SystemExit("WCVP reconstruction stopped: "+type(e).__name__) from None
