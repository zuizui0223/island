"""Published flower morphology supplements: source-locked, outcome-blind overlap.
No promotion to frozen evidence ledger. All output aggregate."""
import argparse,hashlib,io,json,re,zipfile,math
from collections import defaultdict,Counter
from pathlib import Path
import pandas as pd
from dopi_external_morphology_intake import acquire
from dopi_floral_visitor_breadth import screen,name,SOURCE_SHA,MD5,URL,file_md5,LOCK,digest,get,dump
from dopi_congeneric_coverage import audit,AXES,axis_values
K="https://zenodo.org/api/records/17157828/files/"
F="https://zenodo.org/records/6963646/files/Data.zip?download=1"
K_SHA="c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e"
F_SHA="2576f823ef1e74851b6adcf7721be2269c9fb8768e8828ed977a0f01fdb9ade4"
MISSING={"","na","n/a","nan","none","unknown","not available","not reported"}
A="floral_symmetry";O="tube_depth_class"
def sha(b):return hashlib.sha256(b).hexdigest()
def load(b):
    try:return pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="utf-8-sig")
    except UnicodeDecodeError:return pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False,encoding="latin-1")
def present(s):return str(s).strip().casefold() not in MISSING
def num(s):
    try:
        v=float(str(s).strip())
        return v if math.isfinite(v) and v>=0 else None
    except ValueError:return None
def depth(v):
    return 1 if v<=5 else 0 if v>20 else 2
def resolve(v):
    return {k:next(iter(s)) if len(s)==1 else 2 for k,s in v.items()}
def add(v,k,x):v[k].add(x)
def known_strict(ledger):
    z=ledger[ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high","medium"])&ledger.trait_name.isin(AXES)].copy()
    z["plant"]=z.accepted_species.map(name);z=z[z.plant.notna()]
    out=defaultdict(set)
    for (p,a),g in z.groupby(["plant","trait_name"]):
        if g.accepted_species.nunique()!=1:out[p,a].add(2);continue
        for s in g.normalized_value:
            if not present(s):continue
            out[p,a].add(AXES[a].get(str(s).strip(),2))
    return resolve(out)
def frame(k):
    return pd.DataFrame([{"plant":p,"genus":p.split()[0],"A":s,"O":k[p,O]} for (p,a),s in k.items() if a==A and s in (0,1) and k.get((p,O)) in (0,1)],columns=["plant","genus","A","O"])
def merge(base,sources,plants):
    # Keep explicit unsupported states, ambiguities, and disagreements out of the
    # binary analysis, not as missing states. Never replace existing evidence.
    v=defaultdict(set)
    for d in sources:
        for k,s in d.items():
            if k[0] in plants:v[k].add(s)
    ext=resolve(v)
    out=base.copy();q=Counter()
    for k,s in ext.items():
        if k not in base:
            out[k]=s;q["new_"+k[1]+("_eligible" if s in (0,1) else "_blocked")]+=1
        elif base[k]!=s:
            out[k]=2;q["existing_disagreement_"+k[1]]+=1
        else:q["existing_agreement_"+k[1]]+=1
    q["cross_source_disagreements"]=sum(len(s)>1 for s in v.values())
    return out,dict(q)
def keasar():
    b=acquire(K+"Flower_trait_lookup.csv/content");assert sha(b)==K_SHA
    r=acquire(K+"Flower_shape_and_nectar_pollen_rewards_V5.R/content")
    assert hashlib.md5(r).hexdigest()=="73405584049dbe3ae3413b0adc81bb8e"
    # Source R code read as plain text, not executed. Unit evidence must be explicit.
    unitlines=[line.strip()[:240] for line in r.decode("utf-8",errors="replace").splitlines() if re.search(r"\bmm\b|millimet",line,re.I) and re.search(r"tube|length|corolla",line,re.I)]
    x=load(b);assert len(x)==5332 and {"Species","Genus","Family","Tube_length","Symmetry","Source"}.issubset(x.columns)
    v=defaultdict(set);s=defaultdict(set);ss=defaultdict(set);q=Counter()
    for t in x.itertuples(index=False):
        p=name(t.Species)
        if p is None or p.split()[0]!=str(t.Genus).strip().casefold():q["excluded_name"]=q["excluded_name"]+1;continue
        ref=present(t.Source)
        n=num(t.Tube_length)
        if n is not None:
            q["numeric_length_rows"]+=1
            if ref:
                q["cited_numeric_length_rows"]+=1
                if unitlines:add(v,(p,O),depth(n))
        a=str(t.Symmetry).strip().casefold()
        if a in ("radial","bilateral","actinomorphic","zygomorphic"):
            state=int(a in ("radial","actinomorphic"))
            add(ss,(p,A),state)
            if ref:add(s,(p,A),state)
        elif present(a):
            add(ss,(p,A),2)
            if ref:add(s,(p,A),2)
    return resolve(v),resolve(s),resolve(ss),{"table_sha256":sha(b),"code_sha256":sha(r),"unit_evidence_lines":unitlines,"numeric_unit_verified":bool(unitlines),"rows":len(x),"symmetry_labels":x.Symmetry.value_counts().to_dict(),"screen":dict(q)}
def flores():
    b=acquire(F,5_000_000);assert sha(b)==F_SHA
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        raw=z.read("Data/0_Raw_data.csv");assert sha(raw)=="dc5e72fa410646d017fe7dc3d9dc81e80223cfd437a662ee4c87e708faf4c4ac"
    x=load(raw);assert len(x)==1308
    v=defaultdict(set);q=Counter()
    for t in x.itertuples(index=False):
        p=name(t.species);p0=name(t.species_name_reference)
        # Both labels must be exactly the same binomial, no aggregation,
        # no inferred crosswalk. Raw paper codebook explicitly depth in mm.
        if p is None or p!=p0 or p.split()[0]!=str(t.genus).strip().casefold():q["excluded_name"]+=1;continue
        if not present(t.corolla_references) or str(t.corolla_unit).strip().casefold()!="mm":q["no_cited_mm"]+=1;continue
        n=num(t.corolla);lo=num(t.corolla_MIN);hi=num(t.corolla_MAX)
        # All reported endpoints must lie in same class. Missing mean can be
        # handled only by complete min/max; intermediate values block.
        if n is None and (lo is None or hi is None):continue
        values=[a for a in (n,lo,hi) if a is not None]
        states={depth(a) for a in values}
        add(v,(p,O),next(iter(states)) if len(states)==1 else 2);q["cited_numeric_rows"]+=1
    return resolve(v),{"archive_sha256":sha(b),"raw_sha256":sha(raw),"rows":len(x),"screen":dict(q),"unit":"mm, corolla tube depth (FloRes Table 2 codebook)"}
def test():
    assert load(b"Species,Source\nAbc_def,ref\xa0text\n").Source.iloc[0]=="ref\u00a0text"
    assert [depth(x) for x in (0,5,5.1,20,20.1)]==[1,1,2,2,0]
    k={("a b",O):2};v,q=merge(k,[{("a b",O):0,("a b",A):1}],{"a b"})
    assert v["a b",O]==2 and len(frame(v))==0
    print("PUBLISHED_MORPHOLOGY_SELFTEST_PASS")
def main():
    p=argparse.ArgumentParser()
    for k in ("ledger","work","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:test();return
    assert digest(a.ledger)==LOCK["ledger"]
    a.work.mkdir(parents=True,exist_ok=True);a.out.mkdir(parents=True,exist_ok=True)
    kv,ks,kall,ka=keasar();fv,fa=flores()
    print("PUBLISHED_SOURCE_AUDIT",json.dumps({"keasar":ka,"flores":fa},allow_nan=False),flush=True)
    raw=a.work/"dopi.csv";get(URL,raw,600_000_000)
    assert file_md5(raw)==MD5 and digest(raw)==SOURCE_SHA
    d,flow=screen(raw);assert flow["eligible_named_rows"]==147313
    ledger=pd.read_csv(a.ledger,dtype=str);base=known_strict(ledger);legacy,_=axis_values(ledger,False)
    plants=set(d.plant)
    report={"status":"outcome_blind_published_source_support","source_sha256":SOURCE_SHA,"ledger_sha256":LOCK["ledger"],
      "source_audit":{"keasar":ka,"flores":fa},"source_overlap":{},"panels":{},
      "warning":"Published compiled species-level values, not independently audited primary measurements. No frozen ledger promotion; explicit intermediate, unsupported and conflicting axes blocked, rather than missing. Keasar numerical source only when explicit unit in deposited code. Cited-row symmetry source may refer to other trait; external symmetry separate sensitivity. No outcome fitted or source independence assumed. Exact names only."}
    for label,v in [("keasar_depth",kv),("keasar_cited_symmetry",ks),("keasar_all_symmetry",kall),("flores_depth",fv)]:
        m={k:s for k,s in v.items() if k[0] in plants}
        report["source_overlap"][label]={"all_axes":len(v),"matched_axes":len(m),"binary":sum(s in (0,1) for s in m.values()),"blocked":sum(s==2 for s in m.values())}
    for label,src in [("legacy_baseline",None),("strict_baseline",[]),("flores_only",[fv]),("keasar_depth_only",[kv]),("both_depth",[fv,kv]),("both_depth_cited_symmetry",[fv,kv,ks]),("both_depth_all_symmetry",[fv,kv,kall])]:
        v,q=(legacy,{}) if src is None else merge(base,src,plants)
        coverage={ax:{"binary":sum(v.get((p,ax)) in (0,1) for p in plants),"blocked":sum(v.get((p,ax))==2 for p in plants),"missing":sum((p,ax) not in v for p in plants)} for ax in (A,O)}
        ff=frame(v);coverage["both_binary"]=int(ff.plant.isin(plants).sum())
        pp={"coverage":coverage,"merge":q,"comparisons":{}}
        for ev,es in [("evidence123",[1,2,3]),("evidence12",[1,2])]:
            for design in ("site_year","study_year_pooled"):
                z=audit(d,v,ff,design,es)
                pp["comparisons"][ev+"__"+design]=z
        report["panels"][label]=pp
        # aggregate-only compact log
        print("PUBLISHED_SUPPORT",json.dumps({"panel":label,"coverage":coverage,"merge":q,"known_pairs":{k:{co:{dep:zz["categories"].get("potential_missing_axes_0",{}) for dep,zz in cc["depths"].items()} for co,cc in z["cohorts"].items()} for k,z in pp["comparisons"].items()}},allow_nan=False),flush=True)
    dump(a.out/"receipt.json",report)
if __name__=="__main__":main()
