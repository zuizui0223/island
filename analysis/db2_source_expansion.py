"""DB2.0 candidate: pinned public-source evidence; no restricted rows in receipt."""
import collections as C
import csv, gzip, hashlib, io, json, pathlib, re, sys, unicodedata
import numpy as np
import pandas as pd
import requests, yaml
from analysis.prepare_nhm_adept_bhl_source_package_20260808 import _extract_record
P=pathlib.Path
ROOT=P("submission/prsb_current/coauthor_review_20261208")
sys.path.insert(0,str(ROOT/"source_reconstruction_full_flora_refit_20261224"))
from source_subset import resolve, namehash
PINS={"combined.csv":"e1cfd2d5c518c2061ec91d1a9e8b64fc7ca69389","bhl.csv":"f46e15b95e92b1daad5c0ebf2145df73173505be","ecoflora.csv":"dbdc6b4469583743b8b35e26912d21d05b550f32","efloras.flora_of_china.csv":"ec87a99eee2cc1bf9a8868e1d5425654e7974897","efloras.flora_of_north_america.csv":"3710b08d7b041205a6cb5e7b811c08de317e006d","efloras.flora_of_pakistan.csv":"7f506417a3ae31fc4daa959a27976ed62c7b1449"}
URL="https://raw.githubusercontent.com/NaturalHistoryMuseum/plant-traits/4843c22bb2fc91018d9828dcddebf067c83b1097/output/raw/ocr-traits/"
AX={"flower_primary_color":"flower_colour",**dict.fromkeys(["floral_symmetry","floral_form","tube_depth_class","flower_size_class","inflorescence_display","reward_type"],"floral_structural_complexity"),**dict.fromkeys(["self_incompatibility","autonomous_selfing_capacity","mating_system","herkogamy","dichogamy","cleistogamy","sex_system"],"reproductive_assurance")}
def fetch(url, **kw):
    r=requests.get(url,timeout=(20,180),**kw);r.raise_for_status();return r.content
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(s):return " ".join(unicodedata.normalize("NFKC",str(s)).split()).casefold()
def emit(path,obj):
    path.write_text(json.dumps(obj,indent=2,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
def singleton(c):
    return {k:set(next(iter(v))) for k,v in c.items() if len(v)==1}
def add(c,k,v):
    if v: c[k].add(tuple(sorted(v)))
def parse_public(b,master):
    a=pd.read_csv(io.BytesIO(b),compression="gzip",dtype=str).fillna("")
    c=C.defaultdict(set);counts=C.Counter()
    for row in a.to_dict("records"):
        n=row["accepted_species"]
        if n not in master:continue
        if row["quality"].lower() not in ("high","medium"):continue
        counts[row["axis"]]+=1
        for item in row["trait_composition"].split("|"):
            t,sep,v=item.partition("=");t=t.strip()
            if sep and t in AX:
                val=set(json.loads(v))-{"unresolved"}
                add(c,(n,t),val)
    return a,c,counts
def coverage(states):
    cells={(n,AX[t]) for (n,t),v in states.items() if t in AX and v}
    return {"n_axis_cells":len(cells),"rate_fixed_denominator":len(cells)/318885,"axes":dict(C.Counter(a for n,a in cells)),"atomic_trait_species":dict(C.Counter(t for n,t in states)),"species":len({n for n,t in states})}
def parse_cm(text):
    """NHM Git CSV uses period, not underscore, and explicit cm units."""
    x=str(text or "").strip()
    if not x:return []
    pieces=re.split(r"\s*[,;|]\s*",x)
    out=[]
    for piece in pieces:
        m=re.fullmatch(r"(\d+(?:\.\d+)?)(?:\s*(cm|mm|m))?",piece,re.I)
        if not m:return None
        v=float(m[1])*{"cm":10,"mm":1,"m":1000}[(m[2] or "cm").lower()]
        if not 0<=v<=1000:return None
        out.append(v)
    return out
def candidates(master,work):
    c=C.defaultdict(set);reports={};extra=[];raw_fields=["flower orientation","petal fusion","reproduction system","flower sex","flower architecture","spur min_ length [cm]","spur max_ length [cm]"]
    for file,pin in PINS.items():
        b=fetch(URL+file);assert blob(b)==pin,file
        (work/file).write_bytes(b)
        rows=csv.DictReader(io.StringIO(b.decode("utf-8-sig")));nrows=0;matched=set();allnames=set();local=C.defaultdict(set)
        for row in rows:
            nrows+=1;name=row.get("taxon","");allnames.add(norm(name))
            n=master.get(norm(name))
            if not n:continue
            matched.add(n)
            if file=="combined.csv":continue # census; provider rows preserve independence
            row["taxon"]=n
            for field in ("corolla tube min","corolla tube max","spur min","spur max"):
                row[field+"_ length [cm]"]=row.get(field+". length [cm]",row.get(field+"_ length [cm]",""))
            for a in _extract_record(row):
                t=a["trait_name"];v=set(a["normalized_value"].split("|"))
                if t=="tube_depth_class":
                    # Numeric source syntax only; reject negatives, exponents and ambiguous ranges.
                    vals=[]
                    for f in ("corolla tube min_ length [cm]","corolla tube max_ length [cm]"):
                        xs=parse_cm(row.get(f))
                        if xs is None:vals=[];break
                        vals.extend(xs)
                    if not vals:continue
                    m=float(np.mean(vals));v={"shallow" if m<=5 else "intermediate" if m<=20 else "deep"}
                    extra.append((n,file,str(row.get("source_id") or row.get("wfo") or ""),"tube_length_mm",json.dumps(vals)))
                add(local,(n,t),v);add(c,(n,t),v)
            for f in raw_fields:
                if str(row.get(f) or "").strip():extra.append((n,file,str(row.get("source_id") or row.get("wfo") or ""),f,str(row[f])))
        reports[file]={"rows":nrows,"unique_normalized_names":len(allnames),"matched_master_species":len(matched),"atomic_candidate_keys":len(local),"conflicting_keys":sum(len(v)>1 for v in local.values()),"git_blob":pin,"sha256":sha(b)}
        print("NHM",file,reports[file],flush=True)
    assert reports["combined.csv"]["rows"]==59369,reports["combined.csv"]
    extras=pd.DataFrame(extra,columns=["accepted_species","provider","source_record","trait","value"])
    extras.to_csv(work/"nhm_extended_measurements.csv.gz",index=False,compression="gzip")
    return c,reports,extras
def run():
    out=P(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    work=P(sys.argv[2]);work.mkdir(parents=True,exist_ok=True)
    root=P(sys.argv[3]);temp=work/"ferrer";temp.mkdir(exist_ok=True)
    masterframe=pd.read_csv("data/v2/staging/gbif/collected/island_taxa.csv",dtype=str).fillna("")
    # The master includes provisional taxa that were not in DB1.
    roster=P("data/v2/staging/traits/direct_llm_pilot/20260807_europe_pmc_reproduction_integrated/strict_species_axis_coverage.csv.gz")
    names=set(pd.read_csv(roster,usecols=["accepted_species"],dtype=str).accepted_species)-{""}
    assert len(names)==106295,len(names)
    assert sha(("\n".join(sorted(names))+"\n").encode())=="9bbf8e5428b9bf63328d23cc7089b1e7df347ab45d78a06798ab3bd4cf104eef","fixed name roster differs"
    assert names<=set(masterframe.accepted_species)
    namegroups=C.defaultdict(set)
    for n in names:namegroups[norm(n)].add(n)
    master={k:next(iter(v)) for k,v in namegroups.items() if len(v)==1}
    nc,providers,extended=candidates(master,work)
    # Only normalized candidates derived from the explicitly CC-BY NHM public dataset.
    pd.DataFrame([{"accepted_species":n,"trait_name":t,"state_sets":json.dumps(sorted(v)),"doi":"10.5519/p3dm31kc"} for (n,t),v in sorted(nc.items())]).to_csv(out/"nhm_public_atomic_candidates.csv.gz",index=False,compression="gzip")
    emit(out/"nhm_census.json",providers)
    assert any(t=="tube_depth_class" for n,t in nc),"NHM numeric header/units failed"
    # Rebuild cleared reference only; full v1 is owner-only and not uploaded.
    import time
    expected_public="5bfe3ff4a7417fc73fff67e67915db2300c0102a6c3af5e09821302aa553da12"
    urls=["https://zenodo.org/records/22704973/files/species_axis_coverage.public.csv.gz?download=1","https://zenodo.org/api/records/22704973/files/species_axis_coverage.public.csv.gz/content"]
    b=None
    for attempt in range(3):
        for url in urls:
            try:
                raw=fetch(url,headers={"User-Agent":"island-reproducibility/2.0","Accept":"application/octet-stream"})
                if sha(raw)==expected_public:b=raw;break
                print("Public reference hash mismatch",url,sha(raw),flush=True)
            except requests.RequestException as e:print("Public reference fetch",str(e),flush=True)
        if b is not None:break
        time.sleep(5*(attempt+1))
    assert b is not None,"Zenodo reference unavailable or hash mismatch; do not substitute"

    public,pc,pcounts=parse_public(b,names);assert len(public)==46274
    states0=singleton(pc)
    # Reuse reviewed public-source replay and exact source prepared Ferrer SC/SI.
    import xml.etree.ElementTree as ET
    from urllib.parse import quote
    from island_v2.ferrer_2024_si_traits import download_source_workbook,prepare_ferrer_2024
    source=temp/"source.xlsx";expected="8ef2f5ac99780ca19a15b847442272457634064577f8a12fbb9710f5521e5899"
    base="https://pmc-oa-opendata.s3.amazonaws.com/"
    try:
        keys=[x.text for x in ET.fromstring(fetch(base,params={"list-type":"2","prefix":"PMC11805948"})).findall(".//{*}Contents/{*}Key") if x.text and x.text.lower().endswith("mcae056_suppl_supplementary_data.xlsx")]
        for k in keys:
            raw=fetch(base+quote(k,safe="/"))
            if sha(raw)==expected:source.write_bytes(raw);break
    except requests.RequestException:pass
    if not source.exists():download_source_workbook(source)
    assert sha(source.read_bytes())==expected
    prepare_ferrer_2024(source_xlsx=source,master_csv=P("data/v2/staging/gbif/collected/island_taxa.csv"),output_dir=temp/"prepared",resolve_gbif=False)
    f=pd.read_csv(temp/"prepared/trait_candidates.csv.gz",dtype=str).fillna("")
    prior,inputs=resolve(root,f)
    # Full Wang name-hash matching (all fixed species, not just previous source overlap).
    wang=C.defaultdict(set)
    for a in csv.DictReader(gzip.open(root/"wang_full"/"wang_public_namehash_symmetry.tsv.gz","rt"),delimiter="\t"):
        wang[a["name_sha256"]].add(a["state"])
    other=C.defaultdict(set)
    for k,v in prior.items():
        if k[0] in names:add(other,k,v)
    for n in names:
        v=wang.get(namehash(n))
        if v:add(other,(n,"floral_symmetry"),v)
    # Actual measured multilocus outcrossing; fixed 0.2/0.8 class; multiple populations must agree.
    p=P("data/v2/external/traits/goodwillie_2005/mixed_mating_outcrossing_rate_database_normalized.csv")
    raw=p.read_text().replace("\r\n","\n");assert sha(raw.encode())=="7e2a72856f85f9f7db25b9d3888248b575f4502a0d1713407592fb1c95d5fbff"
    for a in csv.DictReader(io.StringIO(raw)):
        n=master.get(norm(a["Genus species"]))
        if not n or a["PopType (0=natural, 1= experimental, 2=seed orchard, 3=agricultural)"]!="0":continue
        try:v=float(a["Mean-tm"])
        except ValueError:continue
        if 0<=v<=1:add(other,(n,"mating_system"),{"predominantly_selfing" if v<=.2 else "predominantly_outcrossing" if v>=.8 else "mixed_mating"})
    # Extend the original exclusion-study corpus to every exact fixed-universe name.
    from island_v2 import rodger_2021_autofertility_checkpoint as rod
    rp=P("data/v2/external/traits/rodger_2021_pollinator_contribution/rodger_2021_pollinator_contribution_snapshot.csv.gz")
    manifest=json.loads(P("data/v2/staging/traits/open_web_pilot/rodger_2021_autofertility_checkpoint_20260811/rodger_2021_autofertility_manifest_20260811.json").read_text())
    assert sha(rp.read_bytes())==manifest["input_hashes"]["source_csv_sha256"]
    families=masterframe.drop_duplicates("accepted_species").set_index("accepted_species").family.to_dict()
    for a in pd.read_csv(rp,dtype=str).fillna("").to_dict("records"):
        n=master.get(norm(a["genus.species"].replace("_"," ")))
        v=rod._row_state(a)
        if n and rod._family(a["TPL.family"]).casefold()==rod._family(families[n]).casefold() and v in {"autonomous","absent"}:add(other,(n,"autonomous_selfing_capacity"),{v})
    # Existing source evidence + NHM, keep discordant candidate sets unresolved.
    allc=C.defaultdict(set)
    for c in (pc,other,nc):
        for k,v in c.items():allc[k].update(v)
    states=singleton(allc)
    # Source-only sets, including disagreements, retained for encrypted owner comparison.
    emit(work/"source_sets.json", [{"species":n,"trait":t,"sets":sorted(v),"sources": [label for label,cc in [("public",pc),("NHM",nc),("other_public",other)] if (n,t) in cc]} for (n,t),v in sorted(allc.items())])
    publickeys={(n,a):q for n,a,q in zip(public.accepted_species,public.axis,public.quality)}
    proposal=coverage(states);basecov=coverage(states0)
    newaxes={(n,AX[t]) for n,t in states if t in AX}
    result={"status":"PUBLIC_SOURCE_CANDIDATE_NOT_FULL_DB2_RELEASE","nhm_doi":"10.5519/p3dm31kc","providers":providers,"previous_source_replays":inputs,"public_reference_rows":len(public),"public_reference_direct_counts":dict(pcounts),"public_direct_baseline":basecov,"expanded_source_candidate":proposal,"new_axis_cells_absent_from_PUBLIC_subset":sum(k not in publickeys for k in newaxes),"public_low_axis_with_structured_candidate":sum(str(publickeys.get(k,"")).lower()=="low" for k in newaxes),"conflicting_atomic_keys":sum(len(v)>1 for v in allc.values()),"nhm_only":coverage(singleton(nc)),"new_extended_fields":extended.groupby("trait").accepted_species.nunique().to_dict(),"v1_full_fixed":{"resolved":222688,"direct":102932,"denominator":318885},"full_v1_delta":"not_identifiable_without_owner_backup","quality":"Structured source candidate, not automatically promoted to historical high/medium. Source overlap not independent field validation."}
    # Local optional reconciliation against exact owner-only baseline; NEVER upload ledger.
    if len(sys.argv)>4:
        raw=P(sys.argv[4]).read_bytes()
        assert sha(raw)=="a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a"
        v1=pd.read_csv(io.BytesIO(raw),compression="gzip",dtype=str).fillna("")
        assert len(v1)==318885 and not v1.duplicated(["accepted_species","axis"]).any()
        q={(n,a):v.lower() for n,a,v in zip(v1.accepted_species,v1.axis,v1.quality)}
        gap={k for k in newaxes if q.get(k) not in {"high","medium","low"}}
        result["full_v1_potential"]={"new_candidate_cells":len(gap),"low_candidate_upgrades":sum(q.get(k)=="low" for k in newaxes),"potential_coverage_if_all_verified":(222688+len(gap))/318885}
    emit(out/"coverage_receipt.json",result)
    emit(work/"states.json",[{"accepted_species":n,"trait_name":t,"canonical_signature":"|".join(sorted(v)),"resolved_for_primary":True} for (n,t),v in sorted(states.items())])
    emit(work/"baseline_states.json",[{"accepted_species":n,"trait_name":t,"canonical_signature":"|".join(sorted(v)),"resolved_for_primary":True} for (n,t),v in sorted(states0.items())])
    print(json.dumps(result,default=str),flush=True)
if __name__=="__main__":run()
