"""Pre-outcome audit of where missing floral traits could create congeneric contrasts."""
import argparse,itertools,json
from collections import defaultdict
from pathlib import Path
import pandas as pd
from dopi_floral_visitor_breadth import screen,taxonomy,traits,name,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
AXES={"floral_symmetry":{"actinomorphic":1,"zygomorphic":0},"tube_depth_class":{"deep":0,"shallow":1,"absent_or_open":1}}
def axis_values(ledger,high):
    # Exact names only; ambiguous normalized source names or conflicting
    # single-axis states are unknown, never adjudicated using interactions.
    z=ledger[ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high"] if high else ["high","medium"])&ledger.trait_name.isin(AXES)].copy()
    z["plant"]=z.accepted_species.map(name);z=z[z.plant.notna()]
    v={};conf=0
    for (p,axis),g in z.groupby(["plant","trait_name"],sort=True):
        states={AXES[axis][str(x).strip()] for x in g.normalized_value if str(x).strip() in AXES[axis]}
        if len(states)==1 and g.accepted_species.nunique()==1:v[p,axis]=next(iter(states))
        elif len(states)>1 or g.accepted_species.nunique()>1:conf+=1
    return v,conf
def compatible(p,q,depth,known):
    a="floral_symmetry";o="tube_depth_class"
    P=[(s,d) for s in (0,1) for d in (0,1) if (p,a) not in known or known[p,a]==s]
    P=[(s,d) for s,d in P if (p,o) not in known or known[p,o]==d]
    Q=[(s,d) for s in (0,1) for d in (0,1) if (q,a) not in known or known[q,a]==s]
    Q=[(s,d) for s,d in Q if (q,o) not in known or known[q,o]==d]
    return any(s!=t and d==e==depth for s,d in P for t,e in Q)
def summarize(rows):
    return {"pair_stratum_units":len(rows),"distinct_species_pairs":len({(p,q) for n,r,g,p,q in rows}),
        "species":len({p for n,r,g,p,q in rows}|{q for n,r,g,p,q in rows}),
        "genera":len({g for n,r,g,p,q in rows}),"strata":len({n for n,r,g,p,q in rows}),
        "references":len({r for n,r,g,p,q in rows})}
def audit(d,known,complete,design,ev):
    keys=["ref","methodology","habitat","year_num"]
    if design=="site_year":keys+=["latitude_num","longitude_num"]
    z=d[d.pollination_num.isin(ev)][keys+["plant","visitor"]].drop_duplicates().copy()
    meta=z[keys].drop_duplicates().sort_values(keys).reset_index(drop=True)
    meta["network"]=meta.index
    z=z.merge(meta,on=keys,validate="many_to_one")
    f=z.groupby(["network","ref","plant"],sort=True).visitor.nunique().reset_index(name="degree")
    f["genus"]=f.plant.str.split().str[0]
    plants=sorted(f.plant.unique());genera=f[["plant","genus"]].drop_duplicates().groupby("genus").plant.nunique()
    pairroster=set(complete.plant)&set(plants)
    coverage={"source_plants":len(plants),"source_genera":len(genera),"source_multispecies_genera":int(genera.ge(2).sum()),
        "complete_pair_match":len(pairroster),"single_axis_symmetry":sum((p,"floral_symmetry") in known for p in plants),
        "single_axis_depth":sum((p,"tube_depth_class") in known for p in plants),
        "both_axis_known":sum((p,"floral_symmetry") in known and (p,"tube_depth_class") in known for p in plants)}
    out={"coverage":coverage,"cohorts":{}}
    for cohort,ff in [("all",f),("rare3",f[f.degree.ge(3)])]:
        raw=[]
        for (n,r,g),h in ff.groupby(["network","ref","genus"],sort=True):
            for p,q in itertools.combinations(sorted(h.plant.unique()),2):raw.append((int(n),r,g,p,q))
        q={"all_congeneric_pairs":summarize(raw),"depths":{}}
        for dep in (0,1):
            cats=defaultdict(list)
            for row in raw:
                n,r,g,p,s=row
                if not compatible(p,s,dep,known):
                    cats["excluded_by_known_state"].append(row);continue
                missing=sum((t,ax) not in known for t in (p,s) for ax in AXES)
                cats["potential_missing_axes_"+str(missing)].append(row)
            poss=[r for k,v in cats.items() if k.startswith("potential") for r in v]
            near=[r for k,v in cats.items() if k in {"potential_missing_axes_0","potential_missing_axes_1","potential_missing_axes_2"} for r in v]
            q["depths"]["deep" if dep==0 else "shallow"]={"categories":{k:summarize(v) for k,v in sorted(cats.items())},
               "pairwise_possible":summarize(poss),"pairwise_possible_at_most_two_missing_axes":summarize(near)}
        out["cohorts"][cohort]=q
    return out
def test():
    p,q="a a","a b";k={(p,"floral_symmetry"):1,(q,"floral_symmetry"):1}
    assert not compatible(p,q,0,k)
    assert compatible(p,q,0,{(p,"floral_symmetry"):1})
    assert not compatible(p,q,0,{(p,"tube_depth_class"):1})
    assert compatible(p,q,0,{(p,"floral_symmetry"):1,(q,"floral_symmetry"):0,(p,"tube_depth_class"):0,(q,"tube_depth_class"):0})
    print("DOPI_COVERAGE_SELFTEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);assert flow["eligible_named_rows"]==147313
    ledger=pd.read_csv(a.ledger,dtype=str)
    report={"status":"pre_outcome_coverage_audit","source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
       "warning":"Pairwise feasible missing-state completions are optimistic upper bounds, not observed trait contrasts or jointly attainable assignments. No trait inferred from genus, visitors or outcomes. Exact names only; synonym resolution not attempted. All counts aggregate. No Article A change.","panels":{}}
    for high in (False,True):
        tr,_=traits(ledger,high);known,conf=axis_values(ledger,high)
        for p,A,O in tr[["plant","A","O"]].itertuples(index=False,name=None):
            assert known.get((p,"floral_symmetry"))==A and known.get((p,"tube_depth_class"))==O
        for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
            for design in ("site_year","study_year_pooled"):
                key=f"{ev}__{design}__"+("high_only" if high else "direct_high_medium")
                r=audit(d,known,tr,design,es);r["ambiguous_single_axis_labels"]=conf
                report["panels"][key]=r
                print("COVERAGE_AUDIT",json.dumps({"panel":key,**r},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",report)
if __name__=="__main__":main()
