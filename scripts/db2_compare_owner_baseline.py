"""Compare CC-BY NHM candidate states with owner-only frozen DB1, aggregate output only."""
import argparse,collections as C,hashlib,json,pathlib
import pandas as pd
AX={"flower_primary_color":"flower_colour","floral_form":"floral_structural_complexity","floral_symmetry":"floral_structural_complexity","tube_depth_class":"floral_structural_complexity","inflorescence_display":"floral_structural_complexity"}
def main():
    p=argparse.ArgumentParser();p.add_argument("--baseline",type=pathlib.Path,required=True);p.add_argument("--nhm-candidates",type=pathlib.Path,required=True);p.add_argument("--receipt",type=pathlib.Path,required=True);args=p.parse_args()
    assert hashlib.sha256(args.baseline.read_bytes()).hexdigest()=="a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a"
    old=pd.read_csv(args.baseline,dtype=str).fillna("");assert len(old)==318885 and old.accepted_species.nunique()==106295
    q={(r.accepted_species,r.axis):r.quality for r in old.itertuples()}
    prev={}
    for r in old.itertuples():
        for token in r.trait_composition.split("|"):
            k,sep,v=token.partition("=")
            if sep:prev[(r.accepted_species,k.strip())]=set(json.loads(v))
    new=pd.read_csv(args.nhm_candidates,dtype=str).fillna("")
    assert new.doi.eq("10.5519/p3dm31kc").all() and not new.duplicated(["accepted_species","trait_name"]).any()
    tally=C.defaultdict(C.Counter);axiskeys=C.defaultdict(set)
    for r in new.itertuples():
        t=r.trait_name;n=r.accepted_species
        if t not in AX:continue
        k=(n,AX[t]);assert k in q
        vv=json.loads(r.state_sets);a=tally[t]
        a["candidates"]+=1
        if len(vv)!=1:a["provider_conflict"]+=1;continue
        v=set(vv[0]);prior=prev.get((n,t),set())
        if not prior:a["new_atomic_trait"]+=1
        elif v==prior:a["exact_agreement"]+=1
        elif v&prior:a["partial_agreement"]+=1
        else:a["disjoint"]+=1;continue
        if q[k]=="":axiskeys["previously_unresolved"].add(k)
        if q[k]=="low":axiskeys["low_verify_candidate"].add(k)
        if q[k] in {"high","medium"}:axiskeys["direct_redundancy_or_extension"].add(k)
    result={"scope":"NHM-only, exact full DB1 comparator, pending promotion","baseline_cells":222688,"denominator":318885,"traits":{k:dict(v) for k,v in tally.items()},"axis_cells":{k:dict(C.Counter(a for n,a in v)) for k,v in axiskeys.items()},"new_axis_candidates":len(axiskeys["previously_unresolved"]),"potential_coverage":(222688+len(axiskeys["previously_unresolved"]))/318885,"low_upgrade_candidates":len(axiskeys["low_verify_candidate"]),"verified_new_direct_cells":None}
    args.receipt.write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result))
if __name__=="__main__":main()
