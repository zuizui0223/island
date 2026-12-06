"""DoPI native evidence classes and candidate-locality support, not measured function.

v1 is the GloBI-indexed 2025 file pinned by Git blob; v2 is the 2026
publisher CSV pinned by MD5. Never silently substitute or pool releases.
Only anonymous counts leave source custody. No selected names in requests.
"""
import argparse,collections,hashlib,json,math,re,traceback
from pathlib import Path
import pandas as pd
from run_island_b_flower_visitor_overlap import traits,binomial
from run_island_b_globi_rare_source_intake import windows,window_summary,coordinate,year
from island_v2.fd_globi_provider_v09 import reference

V1_BLOB="02a7d2a273beab3b5bb6f512be879452d843b87c"
V1_COMMIT="464a940165792e7e78038d609605243d10c5daf8"
V2_MD5="d1c76fc0fd4df6a6828550c5866e4af1"
CLASSES=("1","2","3","4","unknown")
LABELS={"1":"directly_demonstrated","2":"pollen_carriage","3":"circumstantial","4":"nonpollinating","unknown":"unresolved"}
MISSING={"","na","nan","none","null","unknown","not recorded","n/a"}
def clean(v):
    s=" ".join(str(v).strip().split())
    return "" if s.casefold() in MISSING else s
def colkey(s):
    return re.sub(r"[^a-z0-9]","",s.casefold().lstrip("\ufeff"))
def normname(s):
    return binomial(clean(s))
def eclass(s):
    t=clean(s)
    return t.split(".")[0] if re.fullmatch(r"[1-4](?:\.0+)?",t) else "unknown"
def identity(r):
    # DOI or full bibliographic source string; not study independence.
    d=clean(r["doi"])
    if d:
        d=d.lower().removeprefix("https://doi.org/").removeprefix("http://doi.org/").removeprefix("doi:").strip()
        if re.fullmatch(r"10\.\d{4,9}/\S+",d):return "doi:"+d
    pub=clean(r.get("publication",""))
    if not pub:
        # Title required for v1 citation fallback; avoid fake partial references.
        if clean(r.get("title","")):
            pub=" | ".join(clean(r.get(k,"")) for k in ("authors","title","journal","pubyear","pubvol"))
    if pub:return "citation:"+pub.casefold()
    u=clean(r.get("articleurl",""))
    return "url:"+u if u.startswith(("https://","http://")) else ""
def evidence_count(v):
    if not clean(v):return True # publisher allows unreported count
    try:
        n=float(v)
        return math.isfinite(n) and n>0
    except ValueError:return False
def survey_all(s):return clean(s).casefold()=="all"
def stream(path,version):
    if version=="v1":
        raw=path.read_bytes()
        assert len(raw)==35457232
        assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==V1_BLOB
        del raw
        pin={"source_commit":V1_COMMIT,"git_blob":V1_BLOB}
    else:
        m=hashlib.md5()
        with path.open("rb") as f:
            for b in iter(lambda:f.read(1<<20),b""):m.update(b)
        assert m.hexdigest()==V2_MD5
        pin={"md5":V2_MD5,"version_doi":"10.5281/zenodo.22876365"}
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    pin["sha256"]=h.hexdigest();pin["bytes"]=path.stat().st_size
    cols=pd.read_csv(path,nrows=0,encoding="utf-8-sig").columns.tolist()
    keys={colkey(k):k for k in cols}
    assert len(keys)==len(cols)
    required={"plantspecies","pollinatorspecies","doi","methodology","pollinatorsurvey","plantsurvey",
              "pollination","latitude","longitude","year","interactions","record"}
    required|={"title","authors"} if version=="v1" else {"publication"}
    assert required<=set(keys)
    wanted=required|{"publication","authors","title","journal","pubyear","pubvol","articleurl","country","month","date"}
    use=[k for k in keys if k in wanted]
    iterator=pd.read_csv(path,dtype=str,keep_default_na=False,encoding="utf-8-sig",
                         usecols=[keys[k] for k in use],chunksize=100000)
    return iterator,pin
def run(root,v1,path,version):
    tab,ts=traits(root,v1);it,pin=stream(path,version)
    flow=collections.Counter();seen_ids=set();duplicates=0;blank_ids=0
    stage=collections.defaultdict(set)
    rec=set()
    for df in it:
        df.columns=[colkey(k) for k in df.columns]
        flow["raw_rows"]+=len(df)
        for r in df.to_dict("records"):
            ident=clean(r["record"])
            if ident:
                if ident in seen_ids:duplicates+=1
                seen_ids.add(ident)
            else:blank_ids+=1
            a=normname(r["plantspecies"]);b=normname(r["pollinatorspecies"])
            if a in tab:stage["exact_plant_name"].add(a)
            if not a or not b:continue
            flow["strict_species_pair_rows"]+=1
            if a in tab:stage["strict_species_pair"].add(a)
            if not evidence_count(r["interactions"]):
                flow["invalid_or_nonpositive_reported_count"]+=1;continue
            ref=identity(r)
            if not ref:continue
            k=eclass(r["pollination"])
            flow["strict_cited_rows"]+=1
            flow["strict_cited_class_"+k]+=1
            c=coordinate({"decimalLatitude":r["latitude"],"decimalLongitude":r["longitude"]})
            y=year({"eventDate":clean(r["year"])})
            allscope=survey_all(r["plantsurvey"]) and survey_all(r["pollinatorsurvey"])
            if c is not None:flow["strict_cited_coordinate_rows"]+=1
            if c is not None and y is not None:flow["strict_cited_coordinate_year_rows"]+=1
            if allscope:flow["strict_cited_all_all_rows"]+=1
            if allscope and c is not None and y is not None:flow["strict_cited_all_all_coordinate_year_rows"]+=1
            if a in tab:
                stage["cited_species_pair"].add(a)
                if c is not None:stage["cited_coordinate"].add(a)
                if c is not None and y is not None:stage["cited_coordinate_year"].add(a)
            rec.add((a,b,ref,version,k,c,y,allscope))
    assert flow["raw_rows"]>100000 and rec
    result={"status":"dopi_native_evidence_support_not_local_web_or_function",
      "release":version,"pins":pin,"trait_reference":ts,"raw_accounting":dict(flow),
      "record_id_duplicate_rows":duplicates,"record_id_missing_rows":blank_ids,
      "unique_cited_record_tuples":len(rec),"evidence_classes":LABELS,"coverage":[],"candidate_groups":[],
      "new_traits_or_origin_labels":0,"biological_effects_estimated":0,
      "protected_identifiers_exported":False,"complete_local_web_validated":False,
      "limits":"DoPI is European; each release is distinct. Exact standardized binomial matches, no synonym guess. Class 1 is publisher-classified direct evidence, not our validation of source experiments; class 2 pollen carriage, class 3 circumstantial, class 4 nonpollinating, unknown unresolved. All/all declared surveys and exact reference/coordinate/year groups are leads, not validated comparable complete networks. Source keys are not independent studies; no pooling across releases or with EuPPollNet or Geonet."}
    for roster in ("original","concordant"):
        base={s for s,z in tab.items() if roster=="original" or z["retained"]}
        for scope in ("all","rare_species","rare_genera"):
            keep=base if scope=="all" else {s for s in base if tab[s][scope]}
            q=[z for z in rec if z[0] in keep];names={z[0] for z in q}
            refs=collections.defaultdict(set)
            for z in q:refs[z[0]].add(z[2])
            item={"roster":roster,"rarity_scope":scope,"reference_plants":len(keep),
               "reference_profiles":len({tab[s]["profile"] for s in keep}),"cited_plants":len(names),
               "cited_profiles":len({tab[s]["profile"] for s in names}),"distinct_reference_keys":len({z[2] for z in q}),
               "plants_with_three_reference_keys":sum(len(v)>=3 for v in refs.values()),
               "plants_with_coordinate":len({z[0] for z in q if z[5] is not None}),
               "plants_with_coordinate_year":len({z[0] for z in q if z[5] is not None and z[6] is not None}),
               "plants_with_declared_all_all":len({z[0] for z in q if z[7]}),
               "raw_stage_counts":{k:len(v&keep) for k,v in sorted(stage.items())},
               "classes":{}}
            for k in CLASSES:
                sub=[z for z in q if z[4]==k]
                nn={z[0] for z in sub}
                item["classes"][k]={"plants":len(nn),"profiles":len({tab[s]["profile"] for s in nn}),
                    "references":len({z[2] for z in sub}),"plant_visitor_pairs":len({(z[0],z[1]) for z in sub}),
                    "plants_coordinate_year":len({z[0] for z in sub if z[5] is not None and z[6] is not None})}
            result["coverage"].append(item)
    # Restrict frames at the record level only. Do not combine unobserved
    # plant/visitor sets across sites or infer completeness from all/all.
    positive={z for z in rec if z[4] in ("1","2","3")}
    frames={"positive_evidence":positive,"positive_declared_all_all":{z for z in positive if z[7]},
            "direct_evidence_declared_all_all":{z for z in positive if z[4]=="1" and z[7]}}
    for fr,q in frames.items():
        for level in ("reference","reference_coordinate","reference_coordinate_year"):
            z=windows({x[:7] for x in q},level)
            for roster in ("original","concordant"):
                for which in ("rare_species","rare_genera"):
                    result["candidate_groups"].append(dict(frame=fr,grouping=level,roster=roster,rarity_scope=which,
                       **window_summary(z,tab,roster,which)))
    assert len(result["coverage"])==6 and len(result["candidate_groups"])==36
    return result

def fixture():
    assert colkey("Pollinator Survey")=="pollinatorsurvey" and colkey("pollinator_survey")=="pollinatorsurvey"
    assert eclass("1.0")=="1" and eclass("4")=="4" and eclass("NA")=="unknown"
    assert identity({"doi":"https://doi.org/10.1234/abc"})=="doi:10.1234/abc"
    assert identity({"doi":"","publication":"Example citation"})=="citation:example citation"
    assert survey_all("All") and not survey_all("Group")
    assert not evidence_count("0") and evidence_count("NA") and evidence_count("3")
    print("Native evidence classes, schema keys and source scope fixtures passed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","source","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--release",choices=("v1","v2"));p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.source,a.release);s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n");print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((f for f in reversed(fs) if Path(f.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("DoPI source audit stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
