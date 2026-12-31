"""Exact-source Ferrer direct SC/SI extension; no workbook or row-level export."""
import pathlib,sys,json,hashlib,requests,collections as C,pandas as pd,yaml
import xml.etree.ElementTree as ET
from urllib.parse import quote
from island_v2.ferrer_2024_si_traits import download_source_workbook,prepare_ferrer_2024
from island_v2.chapter1_all_data_probability import _prepare
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
temp=out.parent/"ferrer-private";temp.mkdir(exist_ok=True)
source=temp/"source.xlsx";expected="8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"
base="https://pmc-oa-opendata.s3.amazonaws.com/"
def get(url,**kw):
    r=requests.get(url,timeout=(20,120),**kw);r.raise_for_status();return r
try:
    r=get(base,params={"list-type":"2","prefix":"PMC11805948"})
    keys=[x.text for x in ET.fromstring(r.content).findall(".//{*}Contents/{*}Key") if x.text and x.text.lower().endswith("mcae056_suppl_supplementary_data.xlsx")]
    for k in keys:
        raw=get(base+quote(k,safe="/")).content
        if hashlib.sha256(raw).hexdigest()==expected:source.write_bytes(raw);break
except requests.RequestException:pass
if not source.exists():download_source_workbook(source)
assert hashlib.sha256(source.read_bytes()).hexdigest()==expected
# Exact accepted-name reconciliation and original family checks; no live GBIF or fuzzy expansion.
report=prepare_ferrer_2024(source_xlsx=source,master_csv=pathlib.Path("data/v2/staging/gbif/collected/island_taxa.csv"),output_dir=temp/"prepared",resolve_gbif=False)
f=pd.read_csv(temp/"prepared/trait_candidates.csv.gz",dtype=str).fillna("")
assert f.accepted_species.is_unique

# All candidate rows stay on the runner; only region-level model coefficients leave it.
from source_subset import resolve,traits
from island_v2.chapter1_h1_traitwise import fit_trait
import numpy as np
root=pathlib.Path(sys.argv[2]);shards=pathlib.Path(sys.argv[3])
baseline,_=resolve(root)
states,inputs=resolve(root,f)
# Add the previously hash-audited, visually checked regional transcriptions as sensitivity.
master=pd.read_csv("data/v2/staging/gbif/collected/island_taxa.csv",dtype=str).fillna("")
names={n.casefold():n for n in master.accepted_species.unique() if n}
family=master.drop_duplicates("accepted_species").set_index("accepted_species").family.to_dict()
extra=C.defaultdict(set)
base=pathlib.Path("data/v2/external/traits")
p=base/"konno_1999_bagging/konno_1999_bagging_table.csv"
assert hashlib.sha256(p.read_bytes()).hexdigest()=="fef4fe2aa9837f5dfa45b6cc66eeff841a74a977b849bf93efb8ea9e7285db0c"
for a in pd.read_csv(p,dtype=str).to_dict("records"):
    n=names.get(a["source_species"].strip().casefold())
    v=pd.to_numeric(a["bagged_fsr_percent"],errors="coerce");k=pd.to_numeric(a["bagged_n"],errors="coerce")
    if n and pd.notna(v) and pd.notna(k) and k>0 and 0<=v<=100:extra[n].add("autonomous" if v>0 else "absent")
p=base/"yomai_2021_pohnpei/hand_pollination_table_2_1.csv"
assert hashlib.sha256(p.read_bytes()).hexdigest()=="c14cac6d0eccf22faf8ff0e2a99ccb9fc76078f77e16f6d93ebd41b47be5902f"
for a in pd.read_csv(p,dtype=str).fillna("").to_dict("records"):
    if a["include_independent_chapter2"].lower()!="true":continue
    n=names.get(a["accepted_species"].strip().casefold())
    v=pd.to_numeric(a["autonomous_self_mean"],errors="coerce");k=pd.to_numeric(a["hand_self_mean"],errors="coerce")
    if n and family[n].casefold()==a["family"].casefold() and pd.notna(v) and pd.notna(k) and k>0 and v>=0:extra[n].add("autonomous" if v>0 else "absent")
expanded=dict(states)
for n,v in extra.items():
    k=(n,"autonomous_selfing_capacity");w=expanded.get(k,set())|v
    if len(w)==1:expanded[k]=w
    else:expanded.pop(k,None)
assert sum(t=="autonomous_selfing_capacity" for n,t in expanded)==732
reference=pathlib.Path("data/v2/staging/gbif/collected/island_species_occurrences.csv.gz")
geo=pathlib.Path("results/geography_20260924/corrected_geography_covariates.csv")
assert hashlib.sha256(reference.read_bytes()).hexdigest()=="ae33ad190a3f029bc625525a547b50dee532a0ab4137f98efc3d8f84b6a1216d"
assert hashlib.sha256(geo.read_bytes()).hexdigest()=="08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"
flora=pd.read_csv(reference,usecols=["island_id","species"],dtype=str).fillna("")
assert len(flora)==1039757 and not flora.duplicated().any()
rr=[];idxs=[]
for p in sorted(shards.glob("flora-shard-*/block_receipts.json")):
    rr.extend(json.loads(p.read_text()));idxs.append(np.load(p.parent/"matched_indices.npy"))
assert len(rr)==103 and len({a["key"] for a in rr})==103
idx=np.unique(np.concatenate(idxs));assert len(idx)==1038643
g=pd.read_csv(geo,dtype={"island_id":str})
cfg=yaml.safe_load(open("config/chapter1_h1_final_traitwise_t_20261004.yml"))
orig=pd.read_csv("results/h1_final_traitwise_t_20261004/direct_broad.csv")
outcomes=[k for k,s in cfg["broad_outcomes"].items() if s["trait_name"] in traits]
assert len(outcomes)==4
def fit(scope,roster,states):
    parts=[];rows=[];union=set()
    for outcome in outcomes:
        spec=cfg["broad_outcomes"][outcome];t=spec["trait_name"];pos=set(spec["positive_states"]);neg=set(spec["negative_states"])
        vals={n:int(bool(v&pos)) for (n,k),v in states.items() if k==t and len(v)==1 and bool(v&(pos|neg))}
        if outcome=="self_compatibility" and scope.startswith("expanded"):assert len(vals)==3921,len(vals)
        d=roster[roster.species.isin(vals)].copy();d["state"]=d.species.map(vals)
        counts=d.groupby("island_id",as_index=False).agg(successes=("state","sum"),trials=("state","size"))
        counts["outcome"]=outcome;counts["stratum"]="all_observed"
        z=_prepare(counts,g,cfg);union.update(z.island_id)
        for context in cfg["contexts"]:
            a=z[z.analysis_regime.eq(context)].sort_values("island_id")
            result=fit_trait(a,outcome,cfg)
            rows.append(dict(scope=scope,context=context,outcome=outcome,**result))
            print("FIT",scope,context,outcome,result.get("status"),result.get("estimate"),flush=True)
    return pd.DataFrame(rows),len(union)
frames=[];unions={}
for scope,roster,states in [("baseline_reference",flora,baseline),("expanded_reference",flora,expanded),("expanded_103_primary",flora.iloc[idx],expanded)]:
    x,unions[scope]=fit(scope,roster,states);frames.append(x)
res=pd.concat(frames,ignore_index=True)
keep=["context","outcome","estimate","se","ci_low","ci_high","p_two_sided","n_islands","n_species_trials","status"]
res=res.merge(orig[keep].rename(columns={k:"original_"+k for k in keep if k not in ("context","outcome")}),on=["context","outcome"],validate="many_to_one")
res["sign_agreement"]=np.sign(res.estimate)==np.sign(res.original_estimate)
res["original_estimate_inside_new_ci"]=(res.original_estimate>=res.ci_low)&(res.original_estimate<=res.ci_high)
res["delta_estimate"]=res.estimate-res.original_estimate
res.to_csv(out/"h1_refit_comparison.csv",index=False)
summary={}
for scope,a in res.groupby("scope"):
    ok=a[a.status.eq("ok")&a.original_status.eq("ok")]
    summary[scope]={"n_ok":len(ok),"sign_agreements":int(ok.sign_agreement.sum()),"original_estimate_inside_new_ci":int(ok.original_estimate_inside_new_ci.sum()),"estimate_pearson":float(ok.estimate.corr(ok.original_estimate)),"mean_absolute_difference":float(ok.delta_estimate.abs().mean()),"original_significant":int((ok.original_p_two_sided<.05).sum()),"recovered_significant_same_direction":int(((ok.original_p_two_sided<.05)&(ok.p_two_sided<.05)&ok.sign_agreement).sum()),"union_islands":unions[scope],"rows":ok[["context","outcome","estimate","original_estimate","ci_low","ci_high","p_two_sided","original_p_two_sided","n_islands","n_species_trials"]].to_dict("records")}
receipt={"source_inputs":inputs,"summary":summary,"scope":"Four focal source-reconstructed traits, broad historical flora or 102 primary archive reference-key intersection; exact original traitwise fit and t(G-1). Not exact input ledger, origin-specific covariates or full H1-H4 replay. No row data exported."}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
print("H1_REFIT_RECEIPT "+json.dumps(receipt),flush=True)
