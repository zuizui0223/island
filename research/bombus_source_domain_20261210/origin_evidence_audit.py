"""Audit explicit origin evidence in versioned public compilations.
No protected data, no island-level classification or biological fit.
"""
import collections as C
import csv
import hashlib
import json
import re
import urllib.request
from pathlib import Path

OUT=Path("origin-audit")
OUT.mkdir(exist_ok=True)
csv.field_size_limit(10_000_000)
PINS={
    "GRIIS":(6348164,"GRIIS - Country Compendium V1_0.csv","6cdbed57a49f49d696ece545908baf1f",30_000_000),
    "SInAS":(21933976,"SInAS_3.2.csv","dcbf54c9e23def1694ab0d1fd70784e0",150_000_000),
}
def norm(v):return " ".join(str(v or "").strip().casefold().split())
def header(v):return re.sub("[^a-z0-9]","",v.casefold())
def get(url):
    req=urllib.request.Request(url,headers={"User-Agent":"Island Bombus origin evidence audit/1.0"})
    return urllib.request.urlopen(req,timeout=90)
def metadata(rid):
    with get(f"https://zenodo.org/api/records/{rid}") as res:return json.load(res)
def fetch(tag):
    rid,name,md5,cap=PINS[tag]
    m=metadata(rid)
    doi=f"10.5281/zenodo.{rid}"
    assert m["doi"]==doi
    f=next(x for x in m["files"] if x["key"]==name)
    licence=m["metadata"].get("license",{})
    ident=licence.get("id") if isinstance(licence,dict) else licence
    with get("https://api.datacite.org/dois/"+doi) as res:
        dc=json.load(res)["data"]["attributes"]
    assert dc["doi"].lower()==doi
    rights=dc.get("rightsList",[])
    permissive=norm(ident) in ("cc-by-4.0","cc0-1.0","cc-by-3.0") or any(
        "creativecommons.org/licenses/by/" in str(x.get("rightsUri","")) or "creativecommons.org/publicdomain/zero/" in str(x.get("rightsUri","")) for x in rights)
    print("ORIGIN_SOURCE_METADATA",json.dumps({"tag":tag,"doi":doi,"license":licence,"datacite_rights":rights,"size":f["size"],"checksum":f["checksum"]}),flush=True)
    assert permissive, "No explicit permissive exact-version licence"
    size=int(f["size"])
    assert 0<size<=cap and f["checksum"]=="md5:"+md5
    path=Path(tag+".csv")
    h=hashlib.md5()
    sha=hashlib.sha256()
    n=0
    with get(f["links"]["self"]) as res,path.open("wb") as o:
        while chunk:=res.read(1024*1024):
            n+=len(chunk)
            assert n<=size
            h.update(chunk);sha.update(chunk);o.write(chunk)
    assert n==size and h.hexdigest()==md5
    receipt={"doi":doi,"title":m["metadata"].get("title"),"file":name,"size":n,"md5":md5,"sha256":sha.hexdigest(),"licence":licence,"datacite_rights":rights}
    print("ORIGIN_SOURCE_VERIFIED",tag,json.dumps(receipt),flush=True)
    return path,receipt

ref=set()
with open("accepted-source/accepted_bombus_reference.csv",newline="") as f:
    for row in csv.DictReader(f):ref.add(norm(row["normalized_species"]))
assert len(ref)==289
with open("beebdc-pairs.csv",newline="") as f:
    bee={(norm(row["taxon"]),row["country"]) for row in csv.DictReader(f)}
assert len(bee)==2444 and len({t for t,c in bee})==276

def field(fields, names, required=True):
    by={header(x):x for x in fields}
    for x in names:
        if header(x) in by:return by[header(x)]
    if required:raise ValueError("missing documented field "+repr(names))
    return None

def audit(tag,path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        first=f.readline()
        f.seek(0)
        default=next(csv.reader([first]))
        if tag=="SInAS" and len(default)==1:
            # The exact v3.2 deposit is whitespace-separated R write.table
            # output despite the .csv name. Respect its quoted multiword fields.
            alternate=next(csv.reader([first],delimiter=" ",skipinitialspace=True,escapechar="\\"))
            assert [header(x) for x in alternate]==["location","locationid","taxon","taxonid","eventdate","habitat","occurrencestatus","establishmentmeans","degreeofestablishment","pathway","datasetname","bibliographiccitation"], alternate
            reader=csv.DictReader(f,delimiter=" ",skipinitialspace=True,escapechar="\\")
            print("SINAS_DELIMITER_REPAIRED exact R-style quoted whitespace schema",flush=True)
        else:
            reader=csv.DictReader(f)
        fields=reader.fieldnames
        print("ORIGIN_SCHEMA",tag,json.dumps(fields),flush=True)
        tax=field(fields,["species"] if tag=="GRIIS" else ["taxon"])
        state=field(fields,["establishmentMeans"])
        rank=field(fields,["taxonRank","rank"],False)
        occ=field(fields,["occurrenceStatus"],False)
        loc=field(fields,["country","countryName"] if tag=="GRIIS" else ["location","locationName"])
        lid=field(fields,["locationID"],False)
        srcfields=[x for x in fields if re.search("source|reference|citation|dataset|verified|degreeOfEstablishment",x,re.I)]
        # Record all actual source values on focal rows internally before matching.
        rows=[]
        total=0
        for row in reader:
            assert None not in row and all(v is not None for v in row.values()), ("row_width",tag,total+1)
            total+=1
            if norm(row[tax]).startswith("bombus "):
                rows.append(row)
        exact=[x for x in rows if norm(x[tax]) in ref and (rank is None or norm(x[rank])=="species")]
        print("ORIGIN_FOCAL_SCHEMA",tag,json.dumps({"rank_field":rank,"occurrence_field":occ,"location_field":loc,"location_id_field":lid,"source_fields":srcfields,"origin_counts":dict(C.Counter(norm(x[state]) for x in exact)),"occurrence_counts":dict(C.Counter(norm(x[occ]) for x in exact)) if occ else None}),flush=True)
        if tag=="GRIIS":
            # The descriptor explicitly supplies ISO 3166 alpha-3. Detect the actual
            # code column among country/ISO fields only, require unambiguous values.
            cc=[x for x in fields if ("iso" in header(x) or "country" in header(x) or "alpha" in header(x)) and exact and all(re.fullmatch("[A-Z]{3}",str(q[x] or "").strip().upper()) for q in exact)]
            print("GRIIS_CODE_COLUMNS",json.dumps(cc),flush=True)
            assert cc and all([norm(q[c]) for q in exact]==[norm(q[cc[0]]) for q in exact] for c in cc)
            code=cc[0]
            key=lambda q:(norm(q[tax]),q[code].strip().upper())
        else:
            code=None
            # No collapse from SInAS subnational locations to country codes.
            key=lambda q:(norm(q[tax]),str(q[lid] if lid else q[loc]))
        status=C.defaultdict(set)
        occurrences=C.defaultdict(set)
        locations={}
        details=C.defaultdict(set)
        for q in exact:
            k=key(q)
            assert k[1] and norm(q[loc])
            status[k].add(norm(q[state]))
            if occ:occurrences[k].add(norm(q[occ]))
            locations[k[1]]=q[loc]
            for col in srcfields:
                details[col].add(norm(q[col]))
        state_sets=C.Counter(" | ".join(sorted(v)) for v in status.values())
        # Distinguish explicit status labels from the full status-set count,
        # no inference of native or alien based on missing data.
        native_only={k for k,v in status.items() if v=={"native"}}
        alien_only={k for k,v in status.items() if v in ({"alien"},{"introduced"})}
        mixed={k for k,v in status.items() if v&{"native"} and v&{"alien","introduced"} or any("native|alien" in re.sub(r"\s+","",s) or "native|introduced" in re.sub(r"\s+","",s) for s in v)}
        remaining=set(status)-native_only-alien_only-mixed
        def subset(a):
            return {"pairs":len(a),"species":len({t for t,l in a}),"locations":len({l for t,l in a})}
        result={"dataset":tag,"all_rows":total,"fields":fields,"bombus_label_rows":len(rows),"bombus_raw_labels":len({norm(x[tax]) for x in rows}),
                "exact_species_rows":len(exact),"exact_species":len({norm(x[tax]) for x in exact}),"exact_species_location_pairs":len(status),
                "location_count":len(locations),"origin_field":state,"occurrence_field":occ,"rank_field":rank,"country_code_field":code,
                "source_field_value_counts":{k:len(v) for k,v in details.items()},"state_sets":dict(state_sets),
                "native_only_annotations":subset(native_only),"alien_only_annotations":subset(alien_only),"mixed_annotations":subset(mixed),"other_or_uncertain_annotations":subset(remaining),
                "native_only_occurrence_sets":dict(C.Counter(" | ".join(sorted(occurrences[k])) for k in native_only)),
                "alien_only_occurrence_sets":dict(C.Counter(" | ".join(sorted(occurrences[k])) for k in alien_only))}
        if tag=="GRIIS":
            overlap=set(status)&bee
            result.update({"beebdc_pairs":len(bee),"beebdc_overlap_any_explicit_origin":subset(overlap),
                           "beebdc_overlap_alien_only":subset(overlap&alien_only),"beebdc_overlap_mixed":subset(overlap&mixed),
                           "beebdc_overlap_other":subset(overlap&remaining),
                           "beebdc_no_griis_match":len(bee-overlap),
                           "negative_control_country_counts":[{"country":c,"beebdc_listed":sum(k[1]==c for k in bee),
                                "griis_exact_alien_only":sum(k[1]==c for k in alien_only),
                                "shared_exact_alien_only":sum(k[1]==c for k in bee&alien_only)} for c in ("AUS","NZL","ZAF")]})
        else:
            result["country_overlap"]="Not calculated: SInAS includes distinct subnational locations; no verified spatial crosswalk."
        # Aggregate results only. Explicit source origin labels are not our final native status.
        result["native_state_assigned"]=False
        result["plant_outcomes_opened"]=False
        print("ORIGIN_RESULT",tag,json.dumps(result,ensure_ascii=True),flush=True)
        return result

results={}
prior=Path("prior-origin/SUMMARY.json")
if prior.exists():
    saved=json.loads(prior.read_text())["GRIIS"]
    assert saved["source"]["sha256"]=="eb64e37cc08b27696fc4a2e9691958af8cef14ef361b91eb97b790dae2cd218b"
    assert saved["result"]["beebdc_pairs"]==2444 and saved["result"]["alien_only_annotations"]["pairs"]==18
    assert saved["result"]["beebdc_overlap_alien_only"]["pairs"]==14
    results["GRIIS"]=saved
    print("RETAINED_GRIIS_RECEIPT",json.dumps(saved),flush=True)
for tag in PINS:
    if tag in results:continue
    try:
        path,receipt=fetch(tag)
        results[tag]={"source":receipt,"result":audit(tag,path)}
    except Exception as e:
        results[tag]={"status":"unresolved","error":type(e).__name__+": "+str(e)[:400]}
        print("ORIGIN_UNRESOLVED",tag,json.dumps(results[tag]),flush=True)
    finally:
        Path(tag+".csv").unlink(missing_ok=True)
(OUT/"SUMMARY.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
assert any("result" in x for x in results.values()), "No origin source audit completed"
