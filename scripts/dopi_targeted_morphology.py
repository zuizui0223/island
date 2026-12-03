"""Audit corrected NHM candidate parsing, targeted acquisition and augmented genus identification.
No outcome fit, no protected rows/names exported, no evidence promotion."""
import argparse,itertools,json,re,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from dopi_published_morphology_support import keasar,flores,known_strict,merge,frame,A,O,depth,resolve,present
from dopi_external_morphology_intake import NHM
from dopi_floral_visitor_breadth import screen,name,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
from dopi_congeneric_coverage import compatible,summarize,audit
from dopi_genus_identification import weights,design_matrix,adjust

NHM_SHA="e392e51671a11438f054d332616a81741bccd6e61c6b000790efef264d36f39a"
def parse_tube(s):
    # Exact structured min/max fields; explicit cm suffix optional because
    # unit also occurs in field name. No free-text numeric extraction.
    values={}
    for p in s.strip().split("; "):
        m=re.fullmatch(r"corolla tube (min|max)_ length \[cm\]:\s*(\d+(?:\.\d+)?)\s*(?:cm)?",p.strip(),re.I)
        if not m or m[1].lower() in values:return None
        v=float(m[2])*10
        if not math.isfinite(v) or not 0<=v<=500:return None
        values[m[1].lower()]=v
    if not values:return None
    if "min" in values and "max" in values and values["min"]>values["max"]:return None
    states={depth(x) for x in values.values()}
    return next(iter(states)) if len(states)==1 else 2
def nhm():
    assert digest(NHM)==NHM_SHA
    x=pd.read_csv(NHM,dtype=str,keep_default_na=False)
    x=x[x.trait_name.isin([A,O])&x.evidence_scope.eq("species_direct")&x.source_provider.eq("nhm_adept_bhl_2026")].copy()
    x["plant"]=x.accepted_species.map(name);x=x[x.plant.notna()]
    v=defaultdict(set);q=Counter(source_rows=len(x))
    for r in x.itertuples():
        if not re.fullmatch(r"https://www\.biodiversitylibrary\.org/page/\d+",r.source_url):q["invalid_page"]+=1;continue
        if r.trait_name==O:
            s=parse_tube(r.source_excerpt)
            if s is None:q["unparsed_numeric"]+=1;continue
            q["parsed_numeric"]+=1
            # Conservative endpoints; if crossing or midpoint disagree,
            # block instead of silently choosing an eligible binary class.
            expected={"deep":0,"shallow":1,"absent_or_open":1,"intermediate":2}.get(r.normalized_value,2)
            if s!=expected:q["range_midpoint_disagreement"]+=1;s=2
        else:
            m=re.fullmatch(r"flower symmetry:\s*(actinomorphic|zygomorphic)",r.source_excerpt.strip(),re.I)
            if not m or m[1].lower()!=r.normalized_value:q["unparsed_symmetry"]+=1;continue
            s=int(m[1].lower()=="actinomorphic");q["parsed_symmetry"]+=1
        v[r.plant,r.trait_name].add(s)
    q["conflicting_species_axes"]=sum(len(s)>1 for s in v.values())
    return resolve(v),dict(q)
def carrier(d,k,design,ev,cohort):
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    x=d[d.pollination_num.isin(ev)][keys+["plant","visitor"]].drop_duplicates()
    m=x[keys].drop_duplicates().sort_values(keys).reset_index(drop=True);m["network"]=m.index.astype(str)
    x=x.merge(m,on=keys,validate="many_to_one")
    f=x.groupby(["network","ref","plant"]).visitor.nunique().reset_index(name="degree")
    f["genus"]=f.plant.str.split().str[0]
    if cohort=="rare3":f=f[f.degree.ge(3)]
    return f.reset_index(drop=True)
def target_audit(f,k,nh):
    # Candidate selection uses only co-observation and known trait states.
    # No taxon identities or outcome values exported.
    out={}
    for dep in (0,1):
        pairs=[];tasks=defaultdict(set);nh_tasks=set();refs=set();gens=set()
        for (n,r,g),z in f.groupby(["network","ref","genus"]):
            for p,q in itertools.combinations(sorted(z.plant.unique()),2):
                if not compatible(p,q,dep,k):continue
                missing=tuple(sorted((t,a) for t in (p,q) for a in (A,O) if (t,a) not in k))
                if not 1<=len(missing)<=2:continue
                pairs.append((n,r,g,p,q));refs.add(r);gens.add(g)
                for task in missing:
                    tasks[task].add((p,q))
                    if task in nh:nh_tasks.add(task)
        # Counts unique missing species-axes, pair coverage; task prioritization
        # by number of eligible pairs, not response. Upper bounds only.
        sizes=sorted((len(v) for v in tasks.values()),reverse=True)
        out["deep" if dep==0 else "shallow"]={"near_pairs":summarize(pairs),"unique_missing_axes":len(tasks),
          "missing_symmetry":sum(a==A for p,a in tasks),"missing_depth":sum(a==O for p,a in tasks),
          "nhm_candidate_axes_available":len(nh_tasks),"nhm_candidate_binary_axes":sum(nh[t] in (0,1) for t in nh_tasks),
          "largest_single_task_pair_count":sizes[0] if sizes else 0}
    return out
def design_audit(f,k,mode):
    z=f.copy()
    z["A"]=z.plant.map(lambda p:k.get((p,A),np.nan))
    z["O"]=z.plant.map(lambda p:k.get((p,O),np.nan))
    if mode=="symmetry_only":
        z=z[z.A.isin([0,1])].copy()
    else:
        z=z[z.A.isin([0,1])&z.O.isin([0,1])].copy()
        if mode in ("deep","shallow"):z=z[z.O.eq(int(mode=="shallow"))].copy()
        if mode=="joint_depth_adjusted":
            # Separate stratum for each depth, so depth is not an implicit
            # substitute for symmetry. Genus FE common across depths.
            z["network"]=z.network+"__"+z.O.astype(int).astype(str)
    z=z[z.groupby("network").A.transform("nunique").eq(2)].reset_index(drop=True)
    ans={"units":len(z),"species":int(z.plant.nunique()),"genera":int(z.genus.nunique()),"references":int(z.ref.nunique()),"strata":int(z.network.nunique())}
    if z.empty:return ans|{"status":"no_comparison"}
    s=z[["plant","genus","A"]].drop_duplicates();mixed=s.groupby("genus").A.nunique().loc[lambda x:x.eq(2)].index
    ans["mixed_genera"]=len(mixed)
    ans["same_stratum_genus_mixed"]=int(z.groupby(["network","genus"]).A.nunique().eq(2).sum())
    w=weights(z);x=z.A.to_numpy(float)[:,None]
    r0,rank0=adjust(design_matrix(z,["network"]),x,w)
    r,rank=adjust(design_matrix(z,["network","genus"]),x,w)
    d0=float(np.sum(w*r0[:,0]**2));dd=float(np.sum(w*r[:,0]**2));assert d0>0 and dd<=d0+1e-9
    ans["residual_information_fraction"]=dd/d0
    if dd<max(1e-12,d0*1e-9):return ans|{"status":"not_identified"}
    z["info"]=w*r[:,0]**2/dd
    gi=z.groupby("genus").info.sum();ri=z.groupby("ref").info.sum();si=z.groupby("plant").info.sum()
    ans.update(info_species=int((si>1e-8).sum()),info_references=int((ri>1e-8).sum()),
        effective_genus_information=1/float((gi**2).sum()),largest_genus_information=float(gi.max()))
    ok=len(mixed)>=5 and ans["info_references"]>=10 and ans["info_species"]>=20 and ans["effective_genus_information"]>=3 and ans["largest_genus_information"]<=.5
    return ans|{"status":"design_gate_pass_no_outcome_fit" if ok else "identified_insufficient_support"}
def test():
    assert parse_tube("corolla tube min_ length [cm]: 2.5 cm; corolla tube max_ length [cm]: 3.5 cm")==0
    assert parse_tube("corolla tube min_ length [cm]: 0.4 cm; corolla tube max_ length [cm]: 0.6 cm")==2
    assert parse_tube("corolla tube min_ length [cm]: 0.2; corolla tube max_ length [cm]: 0.5")==1
    assert parse_tube("corolla tube min_ length [cm]: 0.5-2.5 cm") is None
    assert parse_tube("corolla tube min_ length [cm]: 3 mm") is None
    assert parse_tube("corolla tube min_ length [cm]: 2; corolla tube max_ length [cm]: 1") is None
    print("TARGETED_MORPHOLOGY_SELF_TEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    kv,ks,ka,_=keasar();fv,_=flores();nh,nha=nhm()
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);assert flow["eligible_named_rows"]==147313
    plants=set(d.plant);base=known_strict(pd.read_csv(a.ledger,dtype=str))
    primary,q=merge(base,[kv,fv,ks],plants)
    assert int(frame(primary).plant.isin(plants).sum())==225
    aug,aq=merge(base,[kv,fv,ks,nh],plants)
    # NHM candidate extension is unreviewed; compare only as hypothetical
    # sensitivity. Do not merge into frozen or publication trait tables.
    out={"source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],"nhm_sha256":NHM_SHA,
       "nhm_parser":nha,"nhm_overlap":{a:{"matched":sum(p in plants and t==a for p,t in nh),
         "binary":sum(p in plants and t==a and s in (0,1) for (p,t),s in nh.items()),
         "new_binary_vs_published":sum(p in plants and t==a and s in (0,1) and (p,t) not in primary for (p,t),s in nh.items())} for a in (A,O)},
       "warning":"Outcome-blind support audit. NHM structured source extraction candidates unreviewed, not promoted. Fixed depth thresholds and conservative range checks. Symmetry-only estimand omits tube depth; joint model assumes common symmetry coefficient across depths. No outcome fit or causal claim; genus tokens not full phylogeny. All data export aggregate.","panels":{}}
    for label,k in [("published_cited_symmetry",primary),("plus_unreviewed_nhm",aug)]:
        coverage={a:{"binary":sum(k.get((p,a)) in (0,1) for p in plants),"blocked":sum(k.get((p,a))==2 for p in plants)} for a in (A,O)}
        coverage["both_binary"]=int(frame(k).plant.isin(plants).sum())
        pp={"coverage":coverage,"merge":q if label.startswith("published") else aq,"comparisons":{}}
        for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
            for design in ("site_year","study_year_pooled"):
                for cohort in ("all","rare3"):
                    f=carrier(d,k,design,es,cohort)
                    r={"target_audit":target_audit(f,k,nh),"identification":{m:design_audit(f,k,m) for m in ("deep","shallow","joint_depth_adjusted","symmetry_only")}}
                    pp["comparisons"][ev+"__"+design+"__"+cohort]=r
        out["panels"][label]=pp
        print("TARGETED_MORPHOLOGY",json.dumps({"panel":label,**pp},allow_nan=False),flush=True)
    print("TARGETED_NHM",json.dumps({"parser":nha,"overlap":out["nhm_overlap"]},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",out)
if __name__=="__main__":main()
