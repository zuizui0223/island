"""Plant-side test of categorical floral distance and recorded visitor overlap.
Uses B's fixed trait reference, EuPPollNet v1.3.0 full public download, no trait
imputation, no external request containing protected names. All output anonymous.
Not a test of effective pollination or island-specific ecological replacement.
"""
import argparse,collections,hashlib,itertools,json,re,traceback,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_native_status_budget import INPUTS,TRAITS,load
from run_island_b_upstream_metadata_audit import read,sha,single_state,nonempty

BASE="https://raw.githubusercontent.com/joseblanuza/EuPPollNet/v1.3.0/Data/3_Final_data/"
PINS={"Interaction_data.csv.gz":("cde17692dc66946002e19026433d9db429357d28873a369d884941f71131db61","6e639d4af81feee76eefa6804622f8b901c39feb"),
      "Metadata.csv":(None,"f9708e2f2b142ab2437a8be9d16e33aaefdef0ed")}
V1_SHA="7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577"
ORDERS=("hymenoptera","diptera","lepidoptera","coleoptera")
ALLOWED={"bees","bees, syrphids, conopids, tachinid flies and butterflies",
 "bees and syrphids","hymenoptera, syrphids, bombylids and coleoptera",
 "hymenoptera","bees, syrphids and butterflies","hymenoptera, diptera and lepidoptera",
 "hymenoptera and lpidoptera"}
DOI=re.compile(r"10\.\d{4,9}/[-._;()/:A-Z0-9]+",re.I)
ORCID=re.compile(r"(?<!\d)\d{4}-\d{4}-\d{4}-\d{3}[\dXx](?!\d)")
PLANT="Plant_accepted_name"; VISITOR="Pollinator_accepted_name"
REQ=["Study_id","Network_id","Latitude","Longitude","Date","Interaction",PLANT,VISITOR,
     "Plant_rank","Pollinator_rank","Pollinator_order","Pollinator_family"]

def binomial(v):
    if not isinstance(v,str):return None
    s=" ".join(v.strip().split())
    return s.casefold() if re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+",s) else None
def valid_orcid(s):
    x=s.replace("-","").upper();t=0
    for c in x[:-1]:t=(t+int(c))*2
    k=(12-t%11)%11
    return x[-1]==("X" if k==10 else str(k))
def components(meta):
    ids=sorted(meta.Study_id.unique());parent={s:s for s in ids};tokens={}
    def root(s):
        while parent[s]!=s:
            parent[s]=parent[parent[s]];s=parent[s]
        return s
    for s,g in meta.groupby("Study_id",sort=True):
        ds={m.group().casefold().rstrip(".,;") for v in g.DOI.fillna("") for m in DOI.finditer(v)}
        os={x.upper() for v in g.Orcids.fillna("") for x in ORCID.findall(v) if valid_orcid(x)}
        for tok in sorted({("doi",v) for v in ds}|{("orcid",v) for v in os}):
            if tok in tokens:
                a,b=root(s),root(tokens[tok])
                if a!=b:parent[max(a,b)]=min(a,b)
            else:tokens[tok]=s
    return {s:root(s) for s in ids}

def load_public(work):
    work.mkdir(parents=True,exist_ok=True)
    info={}
    for file,(expected,blob) in PINS.items():
        p=work/file
        with urllib.request.urlopen(urllib.request.Request(BASE+file,headers={"User-Agent":"Island B source verification"}),timeout=120) as r:
            b=r.read(5000001)
        assert len(b)<=5000000 and hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==blob
        if expected:assert hashlib.sha256(b).hexdigest()==expected
        p.write_bytes(b);info[file]={"sha256":sha(p),"bytes":len(b),"publisher_blob":blob}
    return info

def traits(root,v1):
    d,f=load(root);assert len(d)==928 and len(f)==81635
    z=read(root/next(iter(INPUTS)))
    z=z[z.trait_name.isin(TRAITS)&z.evidence_scope.eq("species_direct")&
        z.evidence_quality.isin(["high","medium"])&z.normalized_value.ne("")&
        ~z.normalized_value.str.contains("|",regex=False)].copy()
    assert not z.duplicated(["accepted_species","trait_name"]).any()
    tr=z.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=list(TRAITS))
    assert len(tr)==2234
    vp=v1/"direct_species_trait_ledger.csv.gz";assert sha(vp)==V1_SHA
    u=read(vp);u=u[u.trait_name.isin(TRAITS)].copy()
    u["singleton"]=u.state_set.map(single_state)
    z=z.loc[z.accepted_species.isin(tr.index),["accepted_species","trait_name","normalized_value"]].merge(
        u[["accepted_species","trait_name","singleton","resolution_status","source_lineages"]],
        on=["accepted_species","trait_name"],how="left",validate="one_to_one")
    ok=z.normalized_value.eq(z.singleton)&z.resolution_status.eq("resolved")&z.source_lineages.map(lambda s:nonempty(s) and any(nonempty(t) for t in s.split("|")))
    assert ok.sum()==6463
    keep=set(z.assign(ok=ok).groupby("accepted_species").ok.all().loc[lambda x:x].index)
    assert len(keep)==2029
    profiles={s:tuple(row) for s,row in zip(tr.index,tr[list(TRAITS)].astype(str).to_numpy())}
    counts=collections.Counter(profiles.values());pg=collections.defaultdict(set)
    for s,v in profiles.items():pg[v].add(s.split()[0])
    assert len(counts)==100 and sum(n<=2 for n in counts.values())==29 and sum(len(x)<=2 for x in pg.values())==37
    out={};ambiguous=collections.Counter(binomial(s) for s in profiles)
    for s,p in profiles.items():
        k=binomial(s)
        if k and ambiguous[k]==1:
            out[k]={"profile":p,"retained":s in keep,"rare_species":counts[p]<=2,"rare_genera":len(pg[p])<=2}
    return out,{"original_species":2234,"concordant_species":2029,"exact_binomial_traits":len(out),
                "exact_binomial_concordant":sum(x["retained"] for x in out.values())}

def prepare(raw,meta):
    assert len(raw)==623476 and set(REQ)<=set(raw)
    bad=raw[REQ].fillna("").apply(lambda x:x.str.contains("\ufffd",regex=False)).any(axis=1)
    assert bad.mean()<=.01
    q=raw.loc[~bad,REQ].copy()
    q["year"]=pd.to_numeric(q.Date.str.extract(r"^(\d{4})-",expand=False),errors="coerce")
    m=meta.copy();m["year"]=pd.to_numeric(m.Year,errors="coerce")
    m["label"]=m.Taxa_recorded.fillna("").str.strip().str.casefold()
    m["broad"]=m.label.map(lambda v:all(k in v for k in ORDERS))
    m["inclusive"]=m.broad|m.label.isin(ALLOWED)
    flags=m.groupby(["Study_id","year"],as_index=False)[["broad","inclusive"]].all()
    q=q.merge(flags,on=["Study_id","year"],validate="many_to_one")
    for k in ("Latitude","Longitude"):q[k]=pd.to_numeric(q[k],errors="coerce")
    for k in ("Plant_rank","Pollinator_rank","Pollinator_order","Pollinator_family"):
        q[k]=q[k].str.strip().str.casefold()
    q=q[q.inclusive&q.Latitude.between(-90,90)&q.Longitude.between(-180,180)&
        q.Plant_rank.eq("species")&q.Pollinator_rank.eq("species")&
        q.Pollinator_order.notna()&q.Pollinator_family.notna()&
        q.Pollinator_order.ne("")&q.Pollinator_family.ne("")&
        pd.to_numeric(q.Interaction,errors="coerce").gt(0)&q.Network_id.notna()].copy()
    q["plant"]=q[PLANT].map(binomial)
    # Publisher names sometimes have underscore spacing; only exact two-token
    # binomials and no inferred synonym, hybrid, author or rank truncation.
    q["visitor"]=q[VISITOR].map(lambda v:binomial(v.replace("_"," ")) if isinstance(v,str) else None)
    q=q[q.plant.notna()&q.visitor.notna()].copy()
    bp=set(q.groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    bv=set(q.groupby("visitor")[VISITOR].nunique().loc[lambda x:x>1].index)
    q=q[~q.plant.isin(bp)&~q.visitor.isin(bv)].copy()
    q["family"]=q.Pollinator_order+":"+q.Pollinator_family
    conflicts=q.groupby(["Study_id","year","visitor"]).family.transform("nunique").gt(1)
    q=q[~conflicts].copy()
    return q,{"qualified_visit_rows":len(q),"plant_name_collisions":len(bp),"visitor_name_collisions":len(bv)}

def distance(a,b):return sum(x!=y for x,y in zip(a,b))
def sorensen(a,b):return 2*len(a&b)/(len(a)+len(b))
def make_rows(net,tab,mp):
    rows=[];flow=collections.Counter()
    for key,h in net.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        study,year,*_=key
        edges=h[["plant","visitor"]].drop_duplicates()
        if min(edges.plant.nunique(),edges.visitor.nunique())<5:continue
        flow["full_eligible_webs"]+=1
        a=edges.groupby("plant").visitor.agg(frozenset).to_dict()
        names=sorted(set(a)&set(tab))
        if len(names)<3:continue
        flow["webs_with_at_least_three_trait_plants"]+=1
        web=len(flow) # overwritten by stable integer for internal grouping
        for p,q in itertools.combinations(names,2):
            if p.split()[0]==q.split()[0]:continue
            d=distance(tab[p]["profile"],tab[q]["profile"]);y=sorensen(a[p],a[q])
            retained=tab[p]["retained"] and tab[q]["retained"]
            for x,z in ((p,q),(q,p)):
                rows.append((key,study,int(year),mp[study],bool(h.broad.iloc[0]),x,z,len(a[z]),d,y,retained,
                             tab[x]["rare_species"],tab[x]["rare_genera"]))
    fields=["web","study","year","component","broad","anchor","candidate","candidate_degree","distance","overlap","retained","rare_species","rare_genera"]
    return pd.DataFrame(rows,columns=fields),dict(flow)

def support(q):
    ns=set(q.anchor)|set(q.candidate)
    pairs={tuple(sorted((a,b))) for a,b in zip(q.anchor,q.candidate)}
    return {"webs":int(q.web.nunique()),"components":int(q.component.nunique()),
            "studies":int(q.study.nunique()),"species":len(ns),"genera":len({s.split()[0] for s in ns}),
            "unique_pairs":len(pairs),"directed_pair_rows":len(q),"anchors":int(q.anchor.nunique())}
def gate(s):
    return s["webs"]>=30 and s["components"]>=10 and s["species"]>=50 and s["genera"]>=20 and s["unique_pairs"]>=100
def matched_panel(q,contrast,scope,repeat):
    # Anchor and alternative visitor richness are fixed within site-year.
    # A candidate has exactly one Hamming mismatch (primary) versus >=2;
    # secondary exact versus one. Different plant genera only.
    a,b=(q.distance.eq(1),q.distance.ge(2)) if contrast=="one_vs_far" else (q.distance.eq(0),q.distance.eq(1))
    x=q[a|b].copy();x["near"]=a[a|b].to_numpy()
    key=["web","anchor","candidate_degree"]
    if x.empty:return {"status":"insufficient_support","support":support(x)}
    x=x[x.groupby(key).near.transform("nunique").eq(2)].copy()
    s=support(x);out={"status":"insufficient_support","support":s}
    if not gate(s):return out
    if repeat:
        pair=[tuple(sorted((a,b))) for a,b in zip(x.anchor,x.candidate)]
        rec=collections.Counter(pair);x["w"]=[1/rec[p] for p in pair]
    else:x["w"]=1.
    x["wy"]=x.w*x.overlap
    g=x.groupby(["component","study","year","web","anchor","candidate_degree","near"],sort=True)[["w","wy"]].sum()
    m=(g.wy/g.w).unstack("near")
    assert not m.isna().any().any()
    h=m.rename(columns={True:"near",False:"far"}).reset_index()
    h["contrast"]=h.near-h.far
    # Equal degree strata within each anchor, anchors within web, webs
    # within study-year, years within study, studies within component.
    c=["near","far","contrast"]
    for keys in (["component","study","year","web","anchor"],["component","study","year","web"],
                 ["component","study","year"],["component","study"],["component"]):
        h=h.groupby(keys,sort=True,as_index=False)[c].mean()
    vals=h[c].to_numpy(float);n=len(vals);assert n==s["components"]
    rng=np.random.default_rng(20261206)
    boot=vals[rng.integers(n,size=(1999,n))].mean(axis=1)
    loo=(vals.sum(0)-vals)/(n-1)
    out.update(status="descriptive_estimable",means=dict(zip(c,map(float,vals.mean(0)))),
        intervals={k:np.quantile(boot[:,i],[.025,.975]).tolist() for i,k in enumerate(c)},
        contrast_leave_component_range=[float(loo[:,2].min()),float(loo[:,2].max())],
        equal_component_weights=True)
    return out

def run(root,v1,work):
    tab,ts=traits(root,v1);pins=load_public(work)
    raw=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
    meta=pd.read_csv(work/"Metadata.csv",dtype=str).fillna("")
    mp=components(meta);net,flow=prepare(raw,meta);r,rf=make_rows(net,tab,mp)
    out={"status":"recorded_visitor_overlap_bridge_not_functional_equivalence",
         "source_pins":pins,"trait_support":ts,"network_intake":flow,"pair_intake":rf,
         "candidate_support":support(r),"reference_definition":"Original B fixed rarity, exact binomials only",
         "gates":{"webs":30,"components":10,"species":50,"genera":20,"unique_pairs":100},
         "new_trait_or_origin_labels":0,"protected_identifiers_exported":False,
         "panels":[],"limits":"Recorded European visitor species-set overlap, not effective pollination, actual substitution, island effect or global validation. Pairs matched on same web, anchor identity and candidate degree, excluding same genus. Residual within-genus/family, phenology and observation confounding remain. Nested concordance and protocol panels are not independent replication."}
    for scope in ("broad","inclusive"):
        base=r[r.broad] if scope=="broad" else r
        for roster in ("original","concordant"):
            x=base[base.retained] if roster=="concordant" else base
            for anchor in ("all","rare_species","rare_genera"):
                q=x if anchor=="all" else x[x[anchor]]
                for contrast in ("one_vs_far","exact_vs_one"):
                    for repeat in (False,True):
                        y=matched_panel(q,contrast,scope,repeat)
                        out["panels"].append(dict(protocol=scope,roster=roster,anchor=anchor,contrast=contrast,
                            weight="inverse_pair_recurrence" if repeat else "equal_candidate",**y))
    return out

def fixture():
    assert distance(("a","b","c"),("a","b","x"))==1
    assert sorensen({"a","b"},{"a","c"})==.5
    # Anchor-degree matching cannot treat unmatched bins as contrasts.
    q=pd.DataFrame({"web":[("x",1,0.,0.)]*3,"anchor":["a a"]*3,
                    "candidate":["b b","c c","d d"],"candidate_degree":[1,1,2],
                    "distance":[1,2,1],"overlap":[1.,0.,0.],"component":["x"]*3,
                    "study":["x"]*3,"year":[1]*3})
    a=matched_panel(q,"one_vs_far","broad",False)
    assert a["support"]["directed_pair_rows"]==2 and a["status"]=="insufficient_support"
    print("Hamming, observed overlap and matched-stratum fixtures passed")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","work","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.work)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            assert q["protected_identifiers_exported"] is False
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__)
        last=next((x for x in reversed(fs) if Path(x.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Visitor-overlap bridge stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
