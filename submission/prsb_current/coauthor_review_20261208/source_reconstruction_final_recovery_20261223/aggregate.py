"""Compare all-islands diagnostic with the archived reference and completed primary shards."""
import pathlib,sys,json,numpy as np,pandas as pd
primary=pathlib.Path(sys.argv[1]);diag=pathlib.Path(sys.argv[2]);out=pathlib.Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
def read(root,pattern):
    ids=[]; rows=[]
    for p in sorted(root.glob(pattern)):
        idx=p/"matched_indices.npy"; rec=p/"block_receipts.json"
        assert idx.is_file() and rec.is_file()
        ids.append(np.load(idx));rows.extend(json.loads(rec.read_text()))
    assert ids
    return np.unique(np.concatenate(ids)),rows
p,pr=read(primary,"flora-shard-*");d,dr=read(diag,"flora-diagnostic-*")
assert len(dr)==8 and len({a["key"] for a in dr})==8
assert len(pr)==len({a["key"] for a in pr})==103
assert all(a["source_rows_match"] for a in pr)
assert p.min()>=0 and d.min()>=0 and max(p.max(),d.max())<1039757
ref=pd.read_csv("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz",usecols=["island_id","species"],dtype=str)
assert len(ref)==1039757
u=np.union1d(p,d);new=np.setdiff1d(d,p)
receipt={"primary_blocks_in_snapshot":len(pr),"primary_unique_reference_pairs":len(p),"primary_reference_fraction":len(p)/len(ref),"primary_source_row_matches":sum(a["source_rows_match"] for a in pr),"primary_exact_assignment_counts":sum(a["exact_rows_match"] for a in pr),"primary_retained_count_matches":sum(a["retained_rows_match"] for a in pr),"diagnostic_blocks":len(dr),"diagnostic_unique_reference_pairs":len(d),"additional_archived_reference_keys_supported":len(new),"combined_reference_pairs":len(u),"reference_pairs":len(ref),"combined_reference_fraction":len(u)/len(ref),"additional_islands_with_recovered_pairs":ref.iloc[new].island_id.nunique(),"new_species_island_incidences_outside_reference":sum(x["n_new_pairs"] for x in dr),"diagnostic_source_row_matches":sum(x["source_rows_match"] for x in dr),"diagnostic_exact_row_matches":sum(x["exact_rows_match"] for x in dr),"scope":"Strict replay unchanged. All-islands diagnostic uses reference-key filter, is not evidence of original query membership. No unmatched raw occurrence or pair exported.","original_archive_coverage_complete":len(pr)==103}
(out/"flora_diagnostic_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("FLORA_DIAGNOSTIC_RECEIPT "+json.dumps(receipt),flush=True)
