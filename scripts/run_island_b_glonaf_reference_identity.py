"""Public-only GloNAF duplicate-reference diagnosis. No protected input or joins.

Compare the pinned September 2025 CSV and February 2025 XLSX releases of
2.02. A duplicate ID can be collapsed only if every metadata field agrees
within that release. Cross-version agreement is diagnostic, not repair.
"""
import argparse,hashlib,json,re,unicodedata
from pathlib import Path
from collections import Counter
import pandas as pd
FILES={"current_reference.csv":"6b98f05790ea5f30383eac60e1b43c81",
       "previous_reference.xlsx":"1e9404727ab2f778cbca4c406c0cb46c",
       "current_list.csv":"efbe00842ea4f6425721106e5a1d6dfb",
       "previous_list.xlsx":"577d0f9d83c3cdaf578783ffc0aeaedd"}
def canonical(x):
    if pd.isna(x):return ""
    s=unicodedata.normalize("NFC",str(x)).strip()
    if re.fullmatch(r"\d+\.0+",s):s=s.split(".")[0]
    return s
def table(path):
    if path.suffix==".xlsx":t=pd.read_excel(path,dtype=str,keep_default_na=False,engine="openpyxl")
    else:t=pd.read_csv(path,dtype=str,keep_default_na=False,encoding="utf-8-sig")
    return t.map(canonical)
def groups(t):
    assert "id" in t and t.id.ne("").all()
    return {k:g for k,g in t.groupby("id",sort=True)}
def run(folder,out):
    rec={}
    for name,md in FILES.items():
        b=(folder/name).read_bytes()
        assert hashlib.md5(b).hexdigest()==md
        rec[name]=dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5_verified=True)
    c=table(folder/"current_reference.csv");p=table(folder/"previous_reference.xlsx")
    l=table(folder/"current_list.csv");q=table(folder/"previous_list.xlsx")
    assert set(c)==set(p) and set(l)==set(q)
    p=p[c.columns];q=q[l.columns]
    assert len(c)==372 and len(l)==2774
    cg=groups(c);pg=groups(p)
    dup={k:v for k,v in cg.items() if len(v)>1}
    assert sum(map(len,dup.values()))==2
    panels=[]
    for k,v in dup.items():
        # The provider IDs and bibliographic strings stay out of the receipt,
        # even though they are public. Only field-level integrity is needed.
        eq=v.drop_duplicates()
        old=pg.get(k,p.iloc[:0])
        diffs=[col for col in v.columns if v[col].nunique()>1]
        current_l=l[l.ref_id.eq(k)]
        old_l=q[q.ref_id.eq(k)]
        keys=set(current_l.id)&set(old_l.id)
        same=0
        for i in keys:
            a=current_l[current_l.id.eq(i)]
            b=old_l[old_l.id.eq(i)]
            if len(a)==len(b)==1 and a.reset_index(drop=True).equals(b.reset_index(drop=True)):same+=1
        variants=set(map(tuple,eq.to_numpy()));old_variants=set(map(tuple,old.drop_duplicates().to_numpy()))
        panels.append(dict(current_duplicate_rows=len(v),distinct_complete_metadata_rows=len(eq),
          differing_fields=diffs,current_identical_duplicate_safe_to_collapse=len(eq)==1,
          previous_reference_rows=len(old),previous_distinct_complete_metadata_rows=len(old_variants),
          complete_metadata_variants_matching_previous=len(variants&old_variants),
          current_referencing_lists=len(current_l),previous_referencing_lists=len(old_l),
          list_ids_shared_across_releases=len(keys),exact_same_list_metadata_rows=same,
          cross_release_identity_proven=False))
    result=dict(status="public_duplicate_reference_diagnosis_only",source_files=rec,
       current_reference_rows=len(c),previous_reference_rows=len(p),current_list_rows=len(l),previous_list_rows=len(q),
       current_duplicate_id_groups=len(dup),panels=panels,
       all_current_duplicate_groups_identical=all(x["current_identical_duplicate_safe_to_collapse"] for x in panels),
       protected_data_read=False,source_rows_repaired=0,origin_labels_promoted=0)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--folder",type=Path,required=True);a.add_argument("--output",type=Path,required=True)
    p=a.parse_args();run(p.folder,p.output)
