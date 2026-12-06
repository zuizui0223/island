"""Source-first intake of Saunders et al. global Geonet network matrices.

Publisher code specifies rows=plants, columns=visitors, positive cells=links,
reference=leading network token. The B roster and all joins stay in source
custody; only counts and frozen-gate conditional summaries are exported.
"""
import argparse,collections,csv,hashlib,json,math,re,subprocess,traceback
from pathlib import Path
import numpy as np
import pandas as pd
from run_island_b_flower_visitor_overlap import traits,binomial
from run_island_b_flower_rarity_visitor_niche import rarity,metrics,support,panel,fixture,BINS,PREDICTORS

PIN="5c4494cd4b05caa596d79a2e77f60bdf1bc7a243"
DOI="10.1111/geb.13643"
def norm(s):
    # The publisher processing script uses periods and underscores as spaces.
    # Retain the exact binomial rule. Do not interpret morphospecies, hybrid or
    # infraspecific labels as accepted species.
    return binomial(s.replace("_"," ").replace("."," "))

def read_matrix(path):
    raw=path.read_bytes()
    # Use the original CSV, not automatic R/pandas name mangling.
    for enc in ("utf-8-sig","cp1252"):
        try:
            txt=raw.decode(enc)
            break
        except UnicodeDecodeError:pass
    else:raise ValueError("unresolved encoding")
    import io
    rows=list(csv.reader(io.StringIO(txt)))
    if len(rows)<2 or len(rows[0])<2:return None,"empty_matrix"
    if any(len(r)!=len(rows[0]) for r in rows):return None,"ragged_matrix"
    pl=[r[0] for r in rows[1:]];vi=rows[0][1:]
    # Never collapse multiple publisher rows or columns into a guessed taxon.
    pn=[norm(s) for s in pl];vn=[norm(s) for s in vi]
    pc=collections.Counter(v for v in pn if v);vc=collections.Counter(v for v in vn if v)
    pi=[i for i,s in enumerate(pn) if s and pc[s]==1]
    vj=[i for i,s in enumerate(vn) if s and vc[s]==1]
    x=pd.DataFrame([r[1:] for r in rows[1:]]).apply(pd.to_numeric,errors="coerce").to_numpy(float)
    if not np.isfinite(x).all() or (x<0).any():return None,"unresolved_or_negative_cell"
    # Filter species-level endpoints on both sides, retain full original
    # record-positive matrix size separately to quantify the loss.
    full=x>0;strict=full[np.ix_(pi,vj)]
    a={}
    for j,i in enumerate(pi):
        z=frozenset(vn[vj[k]] for k in np.flatnonzero(strict[j]))
        if z:a[pn[i]]=z
    return (a,{"raw_positive_links":int(full.sum()),"strict_positive_links":int(strict.sum()),
        "raw_positive_plants":int(full.any(1).sum()),"raw_positive_visitors":int(full.any(0).sum()),
        "strict_plants":len(a),"strict_visitors":len(set().union(*a.values())) if a else 0,
        "ambiguous_plant_labels":sum(pc[s]>1 for s in pc),
        "ambiguous_visitor_labels":sum(vc[s]>1 for s in vc)}),None

def run(root,v1,source):
    assert subprocess.check_output(["git","-C",str(source),"rev-parse","HEAD"],text=True).strip()==PIN
    # All inputs come from the author's current (not 2019 legacy) data directory.
    paths=sorted((source/"data/Networks").glob("*.csv"))
    assert len(paths)==101
    coords=pd.read_csv(source/"data/Networks_coordinates.csv")
    assert set(coords)=={"Networks","Lat","Long"} and not coords.Networks.duplicated().any()
    assert set(coords.Networks)=={p.stem for p in paths}
    assert coords.Lat.between(-90,90).all()
    lat=dict(zip(coords.Networks,coords.Lat))
    tab,ts=traits(root,v1);counts=rarity(tab)
    flow=collections.Counter();skip=collections.Counter();rows=[];candidate=[]
    raw_sha=hashlib.sha256()
    for p in paths:
        raw_sha.update(p.name.encode()+b"\0"+hashlib.sha256(p.read_bytes()).digest())
        r,reason=read_matrix(p)
        if reason:skip[reason]+=1;continue
        a,diag=r;flow.update(diag)
        flow["parsed_networks"]+=1
        if min(diag["strict_plants"],diag["strict_visitors"])<5:skip["strict_web_size_below5"]+=1;continue
        if len({s.split()[0] for s in a})<2:skip["one_plant_genus"]+=1;continue
        group=p.stem.split("_",1)[0]
        assert group.isdigit()
        region="tropical_latitude" if abs(lat[p.stem])<=23.436 else "extratropical_latitude"
        flow["eligible_networks"]+=1
        focal=sorted(set(a)&set(tab))
        candidate.append((p.stem,group,region,len(focal)))
        for s in focal:
            u,v=metrics(s,a);z=tab[s]
            rows.append(dict(web=p.stem,study=group,year=0,component=group,region=region,plant=s,
                genus=s.split()[0],profile=z["profile"],degree=len(a[s]),retained=z["retained"],
                count_species=counts[s]["species"],count_genera=counts[s]["genera"],
                nearest_other_genus_dissimilarity=u,private_visitor_fraction=v))
    fields=["web","study","year","component","region","plant","genus","profile","degree","retained","count_species","count_genera","nearest_other_genus_dissimilarity","private_visitor_fraction"]
    q=pd.DataFrame(rows,columns=fields)
    assert not q.duplicated(["web","plant"]).any()
    def intake(x):
        return {"all":support(x),"rare":{b:support(x[x["count_"+b].le(2)]) for b in BINS}}
    result={"status":"global_geonet_source_support_and_frozen_visitor_rarity_gate",
        "publisher_commit":PIN,"article_doi":DOI,"network_matrix_manifest_sha256":raw_sha.hexdigest(),
        "coordinate_table_sha256":hashlib.sha256((source/"data/Networks_coordinates.csv").read_bytes()).hexdigest(),
        "source_networks":len(paths),"source_reference_groups":len({p.stem.split("_")[0] for p in paths}),
        "source_latitude_network_counts":dict(collections.Counter("tropical_latitude" if abs(v)<=23.436 else "extratropical_latitude" for v in lat.values())),
        "strict_matrix_intake":dict(flow),"excluded_networks_by_reason":dict(skip),"trait_reference":ts,
        "eligible_networks_with_trait_anchor":sum(x[-1]>0 for x in candidate),
        "candidate_support":{},"panels":[],
        "protected_identifiers_exported":False,"new_traits_or_origin_labels":0,
        "limits":"Geonet published network matrices, not necessarily single-year webs. Reference groups use the leading filename token exactly as the publisher R code; not DOI/ORCID-connected components or certified independent sources. Exact-name and positive species-level links only. Tropical latitude is not climate regime or island origin. Cross-source overlap with European and other compilations unadjudicated; never pool as independent. Graded effects are conditional descriptions if frozen gates pass, not evidence of effective pollination."}
    for scope in ("global","tropical_latitude","extratropical_latitude"):
        x=q if scope=="global" else q[q.region.eq(scope)]
        for roster in ("original","concordant"):
            z=x if roster=="original" else x[x.retained]
            result["candidate_support"][scope+"_"+roster]=intake(z)
            for b in BINS:
                for pred in PREDICTORS:
                    for w in ("equal_plant_web","inverse_plant_recurrence"):
                        for gf in (False,True):
                            result["panels"].append(dict(scope=scope,roster=roster,rarity=b,predictor=pred,weight=w,within_genus=gf,**panel(z,b,pred,w,gf)))
    assert len(result["panels"])==96
    return result

def selftest():
    fixture()
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as t:
        p=Path(t)/"toy.csv";p.write_text('"","Dona alba","Eona beta","Eona beta","Fona sp.1"\n"Aona alba",1,1,1,1\n"Bona beta",0,1,0,1\n"Cona gamma",2,0,0,1\n')
        r,reason=read_matrix(p);assert reason is None
        a,di=r;assert a=={"aona alba":{"dona alba"},"cona gamma":{"dona alba"}}
        assert di["raw_positive_links"]==8 and di["strict_positive_links"]==2
    print("Pinned-matrix orientation, exact names, ambiguity exclusion and original endpoint fixtures passed")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","source","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        selftest()
        if not a.test_only:
            q=run(a.root,a.v1,a.source)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((f for f in reversed(fs) if Path(f.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Geonet gate stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
