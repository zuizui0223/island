"""Verify Article B's historical GBIF campaign and complete incidence ancestry.

Reads only pinned source files inside source custody. No occurrence-level
data, selected DOI subset, taxon or island identifiers are exported.
No biological re-estimation, rights clearance or new citation DOI creation.
"""
import argparse,hashlib,json,subprocess,traceback
from pathlib import Path
import pandas as pd
from run_island_b_native_status_budget import INPUTS,load

HIST="660036d934045a885fc129fb8209385de080e4b5"
AHEAD="0d3ee7ea108d7c5da2726228e5d030780df25544"
DIR="data/v2/staging/gbif/collected/"
PINS={DIR+"collection_manifest.csv":"efa918fef76f47255d28ebb53737eff37769b90e",
      DIR+"collection_status.json":"9b186799a43f9108cf62f6a54eef074f8d42d3c3",
      DIR+"island_species_occurrences.csv.gz":"d311557334579a7efbef838cc01f927339d16f77",
      DIR+"island_observation_effort.csv":"8abb8203dd60293eb3595a6a8daa0943cc373137",
      DIR+"island_taxa.csv":"5ae92313517118f0dbb29d8863aa2e379ce88747",
      "src/island_v2/gbif_collect_incremental.py":"67e3b9d40bd1ac334026906db56c204219967205",
      "src/island_v2/flora_status_support.py":"5bb35269a3daa88ff16918a5d585709cb9c028fd"}
A_FILE="submission/prsb_current/Table_GBIF_download_citations.csv"
A_BLOB="ba826ac312bfacc0160992cc0ca44cd9a43f6b65"
KEYS=["island_id","accepted_species"]
COMMON=["block_id","download_key","doi","collection_status","archive_sha256","n_source_rows","n_rows_retained_after_global_dedup"]
def blob(path):
    b=path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def normalized(f):
    # Historical normalize_island_species at the canonical run's checkout.
    # Keep exact names, strip whitespace, drop missing names and duplicate pairs.
    if "accepted_species" not in f and "species" in f:
        f=f.rename(columns={"species":"accepted_species"})
    q=f[KEYS].copy()
    for k in KEYS:q[k]=q[k].fillna("").astype(str).str.strip()
    return q[q.island_id.ne("")&q.accepted_species.ne("")].drop_duplicates().reset_index(drop=True)
def compare(a,b):
    a=normalized(a);b=normalized(b)
    q=a.merge(b,on=KEYS,how="outer",indicator=True,validate="one_to_one")
    n=q["_merge"].value_counts()
    return {"left_pairs":len(a),"right_pairs":len(b),"shared_pairs":int(n.get("both",0)),
      "left_only":int(n.get("left_only",0)),"right_only":int(n.get("right_only",0)),
      "equal":int(n.get("left_only",0))==int(n.get("right_only",0))==0}
def fixture():
    a=pd.DataFrame({"island_id":[" 1","1","2","2",None],"species":["Abca alba","Abca alba","Bona beta","", "Cona gamma"]})
    b=pd.DataFrame({"island_id":["1","2"],"accepted_species":["Abca alba","Bona beta"]})
    assert compare(a,b)=={"left_pairs":2,"right_pairs":2,"shared_pairs":2,"left_only":0,"right_only":0,"equal":True}
    assert compare(a,b.iloc[:1])["left_only"]==1
    print("Historical normalization and exact pair comparison fixtures passed")
def run(root,hist,aroster):
    assert subprocess.check_output(["git","-C",str(hist),"rev-parse","HEAD"],text=True).strip()==HIST
    assert all(blob(hist/p)==s for p,s in PINS.items()) and blob(aroster)==A_BLOB
    # Source archive hashes and B selection are checked by the existing loader.
    d,f=load(root);assert len(d)==928 and len(f)==81635
    status=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",dtype=str,usecols=KEYS)
    p=hist/DIR/"island_species_occurrences.csv.gz"
    occurrence=pd.read_csv(p,dtype=str)
    parent=normalized(occurrence);assert len(parent)==1039757
    pair=compare(parent,status)
    subset=compare(f,parent.merge(normalized(f),on=KEYS,how="inner",validate="one_to_one"))
    # Count aggregate reported observations, not unique original occurrence IDs.
    raw=occurrence.rename(columns={"species":"accepted_species"}) if "accepted_species" not in occurrence else occurrence.copy()
    for k in KEYS:raw[k]=raw[k].fillna("").astype(str).str.strip()
    x=raw.merge(normalized(f),on=KEYS,how="inner",validate="one_to_one")
    n=int(pd.to_numeric(x.n_records,errors="raise").sum())
    ids=int(pd.to_numeric(x.n_unique_gbif_ids,errors="raise").sum())
    cols=("gbif_id","gbifID","datasetKey","dataset_key","gbif_download_key","download_key","doi","license","licence")
    m=pd.read_csv(hist/DIR/"collection_manifest.csv",dtype=str,keep_default_na=False)
    a=pd.read_csv(aroster,dtype=str,keep_default_na=False)
    s=json.loads((hist/DIR/"collection_status.json").read_text())
    assert len(m)==len(a)==103 and m.download_key.is_unique and a.download_key.is_unique
    assert m.doi.is_unique and m.doi.str.fullmatch(r"10\.15468/dl\.[a-z0-9]+",case=False).all()
    assert m.collection_status.eq("collected").all() and m.archive_sha256.str.fullmatch(r"[a-f0-9]{64}").all()
    j=m[COMMON].merge(a[COMMON],on="download_key",suffixes=("_historical","_article_a"),how="outer",indicator=True,validate="one_to_one")
    eq={c:int(j[c+"_historical"].eq(j[c+"_article_a"]).sum()) for c in COMMON if c!="download_key"}
    # Reproduce collection_status.json using the actual historical producer's
    # denominators: effort islands and taxa-table ROWS, not incidence richness.
    effort=pd.read_csv(hist/DIR/"island_observation_effort.csv",dtype=str)
    taxa=pd.read_csv(hist/DIR/"island_taxa.csv",dtype=str)
    ei=set(effort.island_id.dropna().str.strip())-{""}
    pi=set(parent.island_id)
    tt=set(taxa.accepted_species.dropna().str.strip())-{""}
    pt=set(parent.accepted_species)
    denominators={"manifest_reported_pairs":int(s["n_island_species_pairs"]),
       "manifest_reported_effort_islands":int(s["n_islands_with_records"]),
       "manifest_reported_taxa_rows":int(s["n_accepted_species"]),
       "actual_effort_islands":int(effort.island_id.nunique()),
       "actual_taxa_rows":len(taxa),"actual_taxa_distinct_names":len(tt),
       "incidence_islands":len(pi),"incidence_species":len(pt),
       "effort_only_islands":len(ei-pi),"incidence_only_islands":len(pi-ei),
       "taxa_only_species":len(tt-pt),"incidence_only_species":len(pt-tt)}
    print("Historical denominator accounting "+json.dumps(denominators,sort_keys=True))
    assert int(s["n_island_species_pairs"])==len(parent)
    assert int(s["n_islands_with_records"])==effort.island_id.nunique()
    assert int(s["n_accepted_species"])==len(taxa)
    assert int(s["n_collected_succeeded_blocks"])==103
    assert int(s["n_succeeded_blocks_remaining"])==int(s["n_failed_blocks"])==0
    out={"status":"historical_gbif_campaign_and_pair_ancestry_not_record_level_attribution",
       "historical_canonical_run":32845980788,"historical_canonical_commit":HIST,
       "article_a_roster_commit":AHEAD,"historical_git_blob_pins":PINS,
       "article_a_roster_blob":A_BLOB,"source_sha256":{p:sha(hist/p) for p in PINS},
       "article_a_roster_sha256":sha(aroster),"five_frozen_input_hashes_verified":True,
       "historical_parent":{"pairs":len(parent),"islands":int(parent.island_id.nunique()),
           "species":int(parent.accepted_species.nunique()),"duplicate_or_blank_source_rows":len(occurrence)-len(parent)},
       "historical_collection_denominators":denominators,
       "full_status_parent_pair_comparison":pair,"article_b_pair_readback":subset,
       "article_b":{"pairs":len(f),"islands":len(d),"species":int(f.accepted_species.nunique()),
          "sum_reported_retained_occurrence_counts":n,"sum_pair_reported_distinct_gbif_id_counts":ids},
       "campaign":{"downloads":len(m),"collected":int(m.collection_status.eq("collected").sum()),
          "distinct_download_keys":int(m.download_key.nunique()),"distinct_download_dois":int(m.doi.nunique()),
          "archive_sha256_nonempty":int(m.archive_sha256.ne("").sum()),
          "total_source_rows":int(pd.to_numeric(m.n_source_rows).sum()),
          "total_retained_rows":int(pd.to_numeric(m.n_rows_retained_after_global_dedup).sum()),
          "article_a_shared_download_keys":int(j._merge.eq("both").sum()),"article_a_common_field_equal_counts":eq},
       "record_attribution_fields_present":{c:c in occurrence for c in cols},
       "minimal_b_only_download_subset_recovered":False,"dataset_key_contribution_counts_recovered":False,
       "new_rights_decisions":0,"new_biological_fits":0,"protected_identifiers_exported":False,
       "limits":"All historical campaign downloads form the acquisition citation universe, not a certified minimal B-specific subset. Aggregated occurrence table does not retain individual GBIF IDs or dataset keys. Reported per-pair sums are not a new global occurrence-ID deduplication. Original archive hash and manifest agreement do not certify publisher-specific redistribution rights or current availability of original raw archives. No new DOI created."}
    out["historical_campaign_citation_ready"]=bool(pair["equal"] and subset["equal"] and j._merge.eq("both").all() and all(v==103 for v in eq.values()))
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","historical","article-a-roster","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.historical,a.article_a_roster)
            s=json.dumps(q,sort_keys=True,indent=2,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__)
        last=next((x for x in reversed(fs) if Path(x.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("GBIF historical ancestry audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
