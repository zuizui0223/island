"""Coverage audit of directly measured bee mouthpart sources, no trait pooling.
Exact deposited bytes; preserve publication discrepancies and sex composition.
The tropical table remains provisional; union is an optimistic name-set bound.
"""
import argparse,hashlib,io,json
from pathlib import Path
import numpy as np
import pandas as pd
import marshall_measured_bee_intake as m
import marshall_bee_functional_intake as i
import marshall_tube_lineage_audit as a
import marshall_bee_richness_bridge as b
from marshall_bee_flora_overlap import label

MEASURED_PARENT="e2f34e875653d4a022ce4cd2dfc8ef18b42ffa458701ade47a4a27b8b297fbea"
SOURCES={
 "cariveau2016":("10.1371/journal.pone.0151482.s003","ca24345d29e7a903aab31d2c2fdc6978ce01dca56c72e08036b5248422ed913e","TableS1_v2",0,100,786),
 "melin2019":("10.1371/journal.pone.0217839.s005","62343453ce0b1359f8b830e348d82269bb663dae1081a827a9801489d330485f","S5_Table",1,11,179),
}
FIELDS=("family","genus","species","sample size","number of females","number of males","mean proboscis length (mm)","mean it length (mm)","mean glossa length (mm)","mean prementum length (mm)")

def parse_table(t):
    t=t.copy()
    t.columns=[str(x).strip().casefold() for x in t.columns]
    assert set(FIELDS)<=set(t.columns) and t.columns.is_unique
    g=label(t.genus);ep=label(t.species)
    taxon=g+" "+ep
    exact=taxon.str.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+").fillna(False)&~ep.isin(["sp","spp","cf","aff","indet"])
    dup=taxon.duplicated(keep=False)
    n,fe,ma,pb,it,gl,pr=[pd.to_numeric(t[x],errors="coerce").replace([np.inf,-np.inf],np.nan) for x in FIELDS[3:]]
    counts=n.gt(0)&n.eq(n.round())&fe.ge(0)&ma.ge(0)&fe.eq(fe.round())&ma.eq(ma.round())&(fe+ma).eq(n)
    positive=pb.gt(0)&it.gt(0)&gl.gt(0)&pr.gt(0)
    # Independent rounding of each reported mean to 2 decimals permits
    # approximately .015 mm error; .021 conservative fixed bound.
    parts=(pb-gl-pr).abs().le(.021)
    family=label(t.family).notna()&label(t.family).ne("")
    ok=exact&~dup&counts&positive&parts&family
    v=pd.DataFrame({"taxon":taxon,"family":label(t.family),"n":n,"female_n":fe,"male_n":ma,"pb":pb,"it":it,"eligible":ok})
    au={"rows":len(t),"reported_n":int(n.sum()),"reported_females":int(fe.sum()),"reported_males":int(ma.sum()),
        "invalid_name":int((~exact).sum()),"duplicate_names_rows":int(dup.sum()),"invalid_counts":int((~counts).sum()),
        "nonpositive_or_missing_lengths":int((~positive).sum()),"sum_parts_mismatch_rows":int((~parts).sum()),
        "eligible":int(ok.sum()),"eligible_n5":int((ok&n.ge(5)).sum()),"eligible_female_only":int((ok&ma.eq(0)).sum()),
        "eligible_female_only_n5":int((ok&ma.eq(0)&n.ge(5)).sum())}
    return v,au

def sets_for(v,key):
    ok=v.eligible
    return {key+"_n1":set(v.loc[ok,"taxon"]),key+"_n5":set(v.loc[ok&v.n.ge(5),"taxon"]),
            key+"_female_only_n1":set(v.loc[ok&v.male_n.eq(0),"taxon"]),
            key+"_female_only_n5":set(v.loc[ok&v.male_n.eq(0)&v.n.ge(5),"taxon"])}

def self_test():
    t=pd.DataFrame([
      ["Apidae","Bombus","testus",5,5,0,4.,2.,2.,2.],
      ["Apidae","Bombus","badus",5,2,2,4.,2.,2.,2.],
      ["Apidae","Bombus","wrongus",5,5,0,4.2,2.,2.,2.],
      ["Apidae","Bombus","sp",5,5,0,4.,2.,2.,2.]],columns=FIELDS)
    v,audit=parse_table(t)
    assert audit["eligible"]==1 and audit["invalid_counts"]==1 and audit["sum_parts_mismatch_rows"]==1
    assert sets_for(v,"test")["test_female_only_n5"]=={"bombus testus"}
    print("MARSHALL_DIRECT_MEASURED_UNION_SELF_TEST_PASS")

def main():
    p=argparse.ArgumentParser()
    for k in ("flora","ledger","geography","work","out","parent"):p.add_argument("--"+k,type=Path)
    p.add_argument("--measured-parent",type=Path)
    p.add_argument("--self-test",action="store_true");arg=p.parse_args()
    if arg.self_test:self_test();return
    assert b.digest(arg.parent)==a.PARENT_SHA and b.digest(arg.measured_parent)==MEASURED_PARENT
    parent=json.loads(arg.parent.read_text());old=json.loads(arg.measured_parent.read_text())
    arg.work.mkdir(parents=True,exist_ok=True)
    audits={};sets={}
    for key,(doi,sha,sheet,header,nrow,nind) in SOURCES.items():
        raw,_=m.download("https://journals.plos.org/plosone/article/file?id="+doi+"&type=supplementary")
        assert hashlib.sha256(raw).hexdigest()==sha
        t=pd.read_excel(io.BytesIO(raw),sheet_name=sheet,header=header,dtype=object)
        assert len(t)==nrow
        v,au=parse_table(t)
        au.update(doi=doi,sha256=sha,article_n=nind,article_n_reproduced=au["reported_n"]==nind,
                  measurement_status="measured species means, sex composition explicit")
        audits[key]=au
        sets.update(sets_for(v,key))
    raw,_=m.download("https://raw.githubusercontent.com/"+m.REPO+"/"+m.REV+"/03_final_data/mean_traits.csv")
    assert m.git_blob(raw)==m.LOCKED["03_final_data/mean_traits.csv"]
    au,trop=m.parse_means(raw)
    assert au["exact_valid_names"]==78 and au["rows"]==106 and au["sum_specimens"]==897
    au["measurement_status"]="provisional deposited version differs from article; unknown sex mix"
    audits["fruhholz2025"]=au
    for k in ("n1","n5"):
        sets["fruhholz_provisional_"+k]=trop["tropical_measured_"+k]
        sets["verified_supplement_union_"+k]=sets["cariveau2016_"+k]|sets["melin2019_"+k]
        sets["optimistic_three_source_union_"+k]=sets["verified_supplement_union_"+k]|trop["tropical_measured_"+k]
        sets["female_only_union_"+k]=sets["cariveau2016_female_only_"+k]|sets["melin2019_female_only_"+k]
    audit={"source_audits":audits,"name_set_sizes":{k:len(v) for k,v in sets.items()},
        "overlap_cariveau_melin":len(sets["cariveau2016_n1"]&sets["melin2019_n1"]),
        "overlap_supplements_tropical":len(sets["verified_supplement_union_n1"]&sets["fruhholz_provisional_n1"])}
    print("MARSHALL_DIRECT_MEASURED_UNION_SOURCES "+json.dumps(audit,allow_nan=False),flush=True)
    matches,flora,ledger,geo=a.load(arg)
    frames={s:matches.merge(b.counts(flora,ledger,s),on="island_id",validate="one_to_one") for s in ("all_recorded","high_only","literal_native")}
    assert a.replay(frames["all_recorded"],parent)==22
    c,_=b.read_public_csv(arg.work/"data"/"Data"/"islandspecieslist.csv")
    rows=[]
    for uncertain in (False,True):
        pp,cc=i.named_pairs(c,uncertain)
        for scope,d in frames.items():
            rows.extend(r|{"scope":scope,"uncertain_included":uncertain} for r in i.support(d,pp,sets,cc))
    report={"measured_parent_sha256":MEASURED_PARENT,"richness_parent_sha256":a.PARENT_SHA,"parent_replayed":22,
       "protected_source_hashes":b.LOCK,"audit":audit,"panels":rows,
       "warning":"Name-set coverage only; no numerical pooling, synonym imputation or outcome fit. Verified means are directly measured PB and IT, not the estimated 56-species Melittidae table; female-only subset does not establish caste identity. Tropical table retained provisionally due to article-version discrepancy. Union counts each exact species once and give optimistic support, not source-independent replication. Exact published total, 50-island/10-block and n5/50% coverage gates unchanged. Nonreconciled rows diagnostic only. Article A/B unchanged."}
    arg.out.parent.mkdir(parents=True,exist_ok=True);arg.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    for r in rows:
        if r["scope"]=="all_recorded" and r["exact_total_required"] and ("union" in r["field"]):
            print("MARSHALL_DIRECT_MEASURED_UNION_SUPPORT "+json.dumps(r,allow_nan=False),flush=True)
    print("MARSHALL_DIRECT_MEASURED_UNION_COMPLETE "+json.dumps({"panels":len(rows),"exact_total_gate_passes":sum(v["candidate_50_10_gate"] for r in rows if r["exact_total_required"] for v in r["support"]["depth_only"].values())}),flush=True)
if __name__=="__main__":main()
