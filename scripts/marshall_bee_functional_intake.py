"""Outcome-blind EuPollTrait coverage on the locked Marshall/plant rosters.
No morphology effect fit. Public source schema/metadata must be reviewed before
using any numeric field; derived tongue length is not a direct measurement.
"""
import argparse,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b
from marshall_bee_flora_overlap import ids,label
from marshall_bombus_specificity import checklist_counts

DOI="10.5281/zenodo.18032357"
RECORD="18032357"
FILENAME="pollinator_traits_bees_hoverflies_repository.zip"
MD5="7a50cc03e2c5a287e663dc5d029f8026"
END=a.END
PARENT=a.PARENT_SHA
REGIONS=b.REGIONS

def txt(x):
    return "" if pd.isna(x) else re.sub(r"\s+"," ",str(x).strip())

def find_one(root,name):
    files=list(root.rglob(name))
    if len(files)!=1:raise ValueError("expected one "+name)
    return files[0]

def source(root):
    root.mkdir(parents=True,exist_ok=True)
    r=requests.get("https://zenodo.org/api/records/"+RECORD,timeout=(30,60))
    r.raise_for_status();j=r.json()
    assert str(j["id"])==RECORD and j["doi"]==DOI
    fs=[f for f in j["files"] if f["key"]==FILENAME]
    assert len(fs)==1 and fs[0]["checksum"]=="md5:"+MD5
    assert 0<int(fs[0]["size"])<=20_000_000
    z=root/FILENAME
    b.get(fs[0]["links"]["self"],z,20_000_000)
    assert z.stat().st_size==int(fs[0]["size"])
    assert hashlib.md5(z.read_bytes()).hexdigest()==MD5
    b.extract(z,root/"unpacked")
    u=root/"unpacked"
    report={"doi":DOI,"record_id":RECORD,"archive_md5":MD5,"archive_sha256":b.digest(z),
      "archive_bytes":z.stat().st_size,"license_metadata":j.get("metadata",{}).get("license"),
      "file_names":sorted(str(p.relative_to(u)) for p in u.rglob("*") if p.is_file())}
    raw=find_one(u,"traits_raw_bees_hoverflies.xlsx")
    meta=find_one(u,"metadata_traits_raw.xlsx")
    report["workbook_sha256"]=b.digest(raw);report["metadata_sha256"]=b.digest(meta)
    sheets=pd.read_excel(raw,header=None,sheet_name=None,dtype=object)
    report["sheet_shapes"]={k:list(v.shape) for k,v in sheets.items()}
    hit=[(k,v) for k,v in sheets.items() if v.shape==(3055,108)]
    if len(hit)!=1:raise ValueError("published workbook dimensions not reproduced")
    name,table=hit[0];report["sheet"]=name
    m=pd.read_excel(meta,header=None,sheet_name=None,dtype=object)
    excerpts=[]
    for k,v in m.items():
        for i,row in v.iterrows():
            q=[txt(x) for x in row.tolist()]
            if any(re.search(r"inter.?tegular|\bitd\b|tongue length|proboscis|caste|cleptoparasit",x,re.I) for x in q):
                excerpts.append({"sheet":k,"row":i+1,"cells":[s[:700] for s in q]})
    report["relevant_public_metadata"]=excerpts
    return table,report

def table_profile(t):
    assert t.shape[1]>=5 and len(t)>3
    headers=t.iloc[:3].copy()
    raw_headers=[[txt(headers.iloc[i,j]) for i in range(3)] for j in range(t.shape[1])]
    filled=headers.copy()
    filled.iloc[:2]=filled.iloc[:2].ffill(axis=1)
    h=[[txt(filled.iloc[i,j]) for i in range(3)] for j in range(t.shape[1])]
    z=t.iloc[3:].reset_index(drop=True).copy()
    order=label(z.iloc[:,0])
    bee=z[order.eq("hymenoptera").fillna(False)].copy()
    if len(t)==3055:assert len(bee)==2139
    # Published raw workbook's first five columns: order, family, genus,
    # species and combined genus/species. Require independent name agreement.
    combined=label(bee.iloc[:,4]);genus=label(bee.iloc[:,2]);ep=label(bee.iloc[:,3])
    candidate=genus+" "+ep
    full_ep=ep.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)
    candidate=candidate.mask(full_ep,ep)
    ok=combined.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)&combined.eq(candidate).fillna(False)
    names=combined[ok]
    dup=names.duplicated(keep=False);unique_names=set(names[~dup])
    usable=combined.isin(unique_names)&ok
    prof={"total_taxon_rows":len(z),"order_counts":{str(k):int(v) for k,v in order.fillna("<missing>").value_counts().items()},
          "bee_rows":len(bee),"consistent_exact_binomial_rows":int(ok.sum()),
          "ambiguous_duplicate_rows":int(dup.sum()),"unique_exact_bee_species":len(unique_names),
          "first_five_header_columns":raw_headers[:5],"all_header_columns":[{"column":i+1,"header":v} for i,v in enumerate(h)],
          "candidate_fields":[]}
    sets={"exact_taxon":unique_names};unions={}
    for i,header in enumerate(h):
        if i<5:continue
        desc=" / ".join(x for x in header if x)
        group="itd" if re.search(r"inter.?tegular|\bitd\b",desc,re.I) else "tongue" if re.search(r"tongue length|proboscis",desc,re.I) else None
        if group is None:continue
        raw=bee.iloc[:,i]
        numeric=pd.to_numeric(raw,errors="coerce").replace([np.inf,-np.inf],np.nan)
        # Header classification is only a proposed candidate. Some numeric
        # columns can be N/SD/etc; no measurements are promoted here.
        state=header[-1].lower()
        count_or_spread=bool(re.search(r"(^|\W)(n|sd|se|count|number|sample|std|error|variance|range|min|max)(\W|$)|individuals",state,re.I))
        positive=usable&numeric.gt(0)
        nameset=set(combined[positive])
        key=group+"_col"+str(i+1)
        prof["candidate_fields"].append({"key":key,"column":i+1,"header":header,"raw_header":raw_headers[i],
             "numeric_positive_unique_species":len(nameset),"nonempty_bee_rows":int(raw.notna().sum()),
             "count_or_spread_candidate":count_or_spread,"value_status":"not_reviewed_for_units_sex_caste_or_origin"})
        if count_or_spread:continue
        sets[key]=nameset
        unions.setdefault(group,set()).update(nameset)
    for group,s in unions.items():sets[group+"_any_candidate_upper_bound"]=s
    if not unions:raise ValueError("no morphology header candidates")
    return prof,sets

def named_pairs(c,uncertain):
    c=c.copy();c["sid"]=ids(c.OBJECTID_1);c["taxon"]=label(c.Corrected)
    for k in ("Uncertain","NonNative"):
        c[k]=c[k].astype("string").str.strip()
        assert c[k].isin(["0","1"]).all()
    z=c[c.taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)]
    s=z.groupby(["sid","taxon"],sort=False).agg(
        nn_n=("NonNative","nunique"),unc_n=("Uncertain","nunique"),
        nn=("NonNative","first"),unc=("Uncertain","first")).reset_index()
    s=s[s.nn_n.eq(1)&s.unc_n.eq(1)&s.nn.eq("0")]
    if not uncertain:s=s[s.unc.eq("0")]
    counts,audit=checklist_counts(c,uncertain)
    assert len(s)==audit["retained_pairs"]
    return s[["sid","taxon"]],counts

def cov_summary(d):
    if d.empty:return {"islands":0,"blocks":0,"median_matched_n":None,"median_fraction":None}
    return {"islands":len(d),"blocks":int(d.spatial_block.nunique()),
       "median_matched_n":float(d.matched.median()),"median_fraction":float(d.fraction.median()) if d.fraction.notna().any() else None}

def support(d,pairs,sets,counts):
    d=d.merge(counts[["sid","listed_total"]],on="sid",validate="one_to_one")
    d=d[d[END+"_n"].ge(10)].copy()
    d["exact_total"]=d.listed_total.eq(d.FinalRichNat)&d.FinalRichNat.gt(0)
    out=[]
    for key,s in sets.items():
        k=pairs[pairs.taxon.isin(s)].groupby("sid").size()
        q=d.copy();q["matched"]=q.sid.map(k).fillna(0).astype(int)
        q["fraction"]=q.matched/q.FinalRichNat.where(q.FinalRichNat.gt(0))
        assert q.matched.le(q.listed_total).all()
        for region in REGIONS:
            u=q[q.analysis_regime.eq(region)]
            for reconcile in (True,False):
                z=u[u.exact_total] if reconcile else u
                z=z[z.FinalRichNat.gt(0)]
                row={"field":key,"region":region,"exact_total_required":reconcile,"roster":cov_summary(z),"support":{}}
                for sc in (False,True):
                    r=z[z.self_compatibility_n.ge(10)] if sc else z
                    vals={}
                    for n,f in [(5,0.),(5,.5),(5,.8),(10,.5)]:
                        v=r[r.matched.ge(n)&r.fraction.ge(f)]
                        info=cov_summary(v)
                        vals["n"+str(n)+"_fraction"+str(f)]=info|{
                            "candidate_50_10_gate":bool(info["islands"]>=50 and info["blocks"]>=10)}
                    row["support"]["sc_common" if sc else "depth_only"]=vals
                out.append(row)
    return out

def self_test():
    t=pd.DataFrame([
       ["taxonomy",None,None,None,None,"Adult morphology","Adult morphology","Adult morphology"],
       ["Order","Family","Genus","Species","Name","Inter-tegular distance","Inter-tegular distance","Tongue length"],
       [None,None,None,None,None,"female mean","N individuals","worker mean"],
       ["Hymenoptera","Apidae","Bombus","testus","Bombus testus",2.3,5,4.2],
       ["Hymenoptera","Apidae","Apis","testus","Apis testus",None,3,0],
       ["Diptera","Syrphidae","Syrphus","testus","Syrphus testus",4,4,1],
       ["Hymenoptera","Apidae","Bombus","badus","Bombus wrongus",2,4,3]])
    prof,sets=table_profile(t)
    assert sets["exact_taxon"]=={"bombus testus","apis testus"}
    assert sets["itd_any_candidate_upper_bound"]=={"bombus testus"}
    assert sets["tongue_any_candidate_upper_bound"]=={"bombus testus"}
    assert "itd_col7" not in sets
    print("MARSHALL_BEE_FUNCTIONAL_INTAKE_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==PARENT
    parent=json.loads(arg.parent.read_text())
    table,src=source(arg.work/"eupolltrait")
    profile,sets=table_profile(table)
    print("MARSHALL_BEE_FUNCTIONAL_SOURCE "+json.dumps(src,ensure_ascii=True,allow_nan=False),flush=True)
    print("MARSHALL_BEE_FUNCTIONAL_SCHEMA "+json.dumps(profile,ensure_ascii=True,allow_nan=False),flush=True)
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    rows=[]
    for uncertain in (False,True):
        pp,cc=named_pairs(c,uncertain)
        for scope,d in frames.items():
            r=support(d,pp,sets,cc)
            for x in r:
                x.update(scope=scope,uncertain_included=uncertain)
            rows+=r
    result={"source":src,"profile":profile,"checklist_source_doi":b.DOI,"checklist_sha256":b.DATA_SHA,
         "parent_sha256":PARENT,"parent_replayed":22,"protected_source_hashes":b.LOCK,"panels":rows,
         "warning":"Outcome-blind source/coverage audit, not a fit or validated numeric trait ledger. EuPollTrait is European, not global. ITD is a body-size measure; the paper's tongue lengths are allometrically derived. Candidate columns require explicit units, sex/caste, validation and value-source review. Union of positive numeric candidate fields is an optimistic coverage upper bound, not a coherent functional trait. Exact names only, no synonym imputation. Source native/uncertain flags retained, no zero-as-absence or pollination service inference. Coverage fractions use published FinalRichNat, and non-reconciled rows are diagnostic only. No raw protected records or manuscript changes."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for r in rows:
        if r["field"].endswith("upper_bound") or r["field"]=="exact_taxon":
            print("MARSHALL_BEE_FUNCTIONAL_SUPPORT "+json.dumps(r,allow_nan=False),flush=True)
    print("MARSHALL_BEE_FUNCTIONAL_COMPLETE "+str(len(rows)),flush=True)
if __name__=="__main__":main()
