"""Owner-only merge of source candidates and exact original DB1; no row output to GitHub."""
import collections as C,hashlib,io,json,pathlib,sys,zipfile
import pandas as pd
P=pathlib.Path
AX={"flower_primary_color":"flower_colour",**dict.fromkeys(["floral_symmetry","floral_form","tube_depth_class","flower_size_class","inflorescence_display","reward_type"],"floral_structural_complexity"),**dict.fromkeys(["self_incompatibility","autonomous_selfing_capacity","mating_system","herkogamy","dichogamy","cleistogamy","sex_system"],"reproductive_assurance")}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def main():
    backup,work,receipt=map(P,sys.argv[1:4]);receipt.mkdir(parents=True,exist_ok=True)
    base=backup/"species_axis_coverage.csv.gz"
    assert sha(base)=="a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a"
    axis=pd.read_csv(base,dtype=str).fillna("")
    assert len(axis)==318885 and axis.accepted_species.nunique()==106295
    quality={(r.accepted_species,r.axis):r.quality.lower() for r in axis.itertuples()}
    assert len(quality)==318885
    arch=backup/"progressive.zip"
    assert sha(arch)=="b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999"
    with zipfile.ZipFile(arch) as z:
        all0=pd.read_csv(io.BytesIO(z.read("snapshot/chapter1_trait_state_audit_all.csv.gz")),compression="gzip",dtype=str)
        direct0=pd.read_csv(io.BytesIO(z.read("snapshot/chapter1_trait_state_audit_direct.csv.gz")),compression="gzip",dtype=str)
    def asdict(a):return {(r.accepted_species,r.trait_name):set(r.canonical_signature.split("|")) for r in a.itertuples()}
    original=asdict(all0);direct=asdict(direct0)
    assert len(original)==288211 and len(direct)==133421 and set(direct)<=set(original)
    # Verify all underlying records against exact source axis compositions.
    reconstructed={}
    for r in axis.itertuples():
        for token in r.trait_composition.split("|"):
            t,sep,v=token.partition("=")
            if sep:reconstructed[(r.accepted_species,t.strip())]=set(json.loads(v))
    assert reconstructed==original,"axis and atomic backup differ"
    expanded={k:set(v) for k,v in original.items()};directplus={k:set(v) for k,v in direct.items()}
    candidate=json.loads((work/"source_sets_web.json").read_text())
    counts=C.defaultdict(C.Counter);newaxis=set();lowaxis=set();acceptedaxis=set();matched_direct=set();lowexact=set();rows=[]
    for a in candidate:
        n,t=a["species"],a["trait"];k=(n,t)
        if t not in AX:continue
        ax=(n,AX[t]);assert ax in quality
        q=quality[ax];sets={tuple(sorted(v)) for v in a["sets"] if v};prev=original.get(k)
        flags=counts[t];flags["candidate_keys"]+=1
        disposition="conflict_between_sources"
        if len(sets)==1:
            state=set(next(iter(sets)))
            if not prev:
                disposition="new_atomic_source_supported";expanded[k]=state;directplus[k]=state
                if q=="":newaxis.add(ax)
                elif q=="low":lowaxis.add(ax)
            elif state==prev:
                disposition="exact_concordance"
                if q=="low":lowexact.add(k);lowaxis.add(ax);directplus[k]=state
                elif k in direct:matched_direct.add(k)
            elif state&prev:
                disposition="partial_concordance"
            else:disposition="disagreement_original_retained"
            if disposition in {"new_atomic_source_supported","exact_concordance"}:acceptedaxis.add(ax)
        flags[disposition]+=1
        for src in a["sources"]:counts["source:"+src][disposition]+=1
        rows.append({"species":n,"trait":t,"axis_quality":q,"source_sets":json.dumps(a["sets"]),"sources":"|".join(a["sources"]),"disposition":disposition})
    low_all={}
    for k in original:
        ax=(k[0],AX.get(k[1],""))
        if quality.get(ax)=="low":low_all.setdefault(ax,set()).add(k)
    low_fully=sum(v<=lowexact for v in low_all.values())
    def save_states(name,m):
        dump(work/(name+".json"),[dict(accepted_species=n,trait_name=t,canonical_signature="|".join(sorted(v)),resolved_for_primary=True) for (n,t),v in sorted(m.items())])
    for name,m in [("owner_all_original",original),("owner_all_candidate",expanded),("owner_direct_original",direct),("owner_direct_plus_source",directplus)]:save_states(name,m)
    dump(work/"owner_scopes.json",[["original_all","owner_all_original"],["db2_all_source_candidate","owner_all_candidate"],["original_direct","owner_direct_original"],["db2_direct_plus_provisional_source","owner_direct_plus_source"]])
    pd.DataFrame(rows).to_csv(work/"db2_private_candidate_ledger.csv.gz",index=False,compression="gzip")
    report={"baseline_cells":222688,"denominator":318885,"baseline_direct_cells":102932,"new_source_supported_axis_cells":len(newaxis),"new_axis_by_axis":dict(C.Counter(a for n,a in newaxis)),"candidate_coverage":(222688+len(newaxis))/318885,"atomic_before":len(original),"atomic_after":len(expanded),"direct_atomic_before":len(direct),"source_augmented_direct_atomic":len(directplus),"low_axis_with_new_or_matching_source":len(lowaxis),"low_axis_all_old_atomic_exactly_matched":low_fully,"matching_original_direct_atomic":len(matched_direct),"formal_high_medium_upgrade":0,"quality_note":"New source-supported cells and low concordance are provisional, not historical high/medium promotions or independent field validation. Conflicts preserve original data.","counts":{k:dict(v) for k,v in counts.items()}}
    dump(receipt/"owner_db2_coverage.json",report);print(json.dumps(report),flush=True)
if __name__=="__main__":main()
