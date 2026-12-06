"""Bounded original-source alternative after GloBI bulk download failed.

Pinned public GloBI-indexed Chile literature catalogue and Carvalheiro
flower-visit data. Match entirely within original source custody.
Only source-review leads and anonymous counts, never complete-web inference.
"""
import argparse,collections,csv,datetime,hashlib,json,math,re,subprocess,traceback
from pathlib import Path
import pandas as pd
from run_island_b_flower_visitor_overlap import traits,binomial
from run_island_b_globi_rare_source_intake import coverage,windows,window_summary,coordinate,year
from run_island_b_upstream_metadata_audit import sha

CHILE_PIN="8e987dcd5b67199fc54d46ca468f894ea38e04c9"
CARV_PIN="b71267f81c2e4b3c015a9cc0fafcc884fea1b177"
CHILE_BLOB="67a22fdaea281103576e4d97820545b3f599f416"
CARV_SHA="4d20e242ebfa3a09cafeb3f9a523b6d669b82d8a8ff9f5df63f53ea3fb220a6a"
CHILE_TYPES={"pollinator":"pollination","pollinated by":"pollination","pollinatedby":"pollination",
             "visitor":"flower_visit","has flowers visited by":"flower_visit","hasflowersvisitedby":"flower_visit"}
IRIS={"http://purl.obolibrary.org/obo/RO_0002456":"pollination","http://purl.obolibrary.org/obo/RO_0002623":"flower_visit"}
def canon(s):
    return " ".join(str(s).strip().split())
def exact(s,rank,genus="",qualifier=""):
    if canon(rank).casefold()!="species" or canon(qualifier):return None
    z=binomial(canon(s))
    if z and canon(genus) and z.split()[0]!=canon(genus).casefold():return None
    return z
def relation(label,iri):
    a=CHILE_TYPES.get(canon(label).casefold());b=IRIS.get(canon(iri))
    # Require one explicitly admitted direction and no contradictory
    # nonempty IRI or nonempty label. No generic interactsWith rescue.
    if canon(iri):
        if b is None:return None
        if canon(label) and a!=b:return None
        return b
    return a

def check_repo(root,pin):
    assert subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD"],text=True).strip()==pin

def chile(root,tab):
    check_repo(root,CHILE_PIN);p=root/"pollination_catalogue.csv";b=p.read_bytes()
    assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==CHILE_BLOB
    # Publisher source uses semicolon CSV. Fail on inconsistent rows.
    df=pd.read_csv(p,sep=";",encoding="utf-8-sig",dtype=str,keep_default_na=False)
    required={"scientificNamePlants","taxonRankPlants","genusPlants","identificationQualifierPlants",
              "scientificNameAnimals","taxonRankAnimals","genusAnimals","identificationQualifierAnimals",
              "interactionType","interactionTypeIRI","reference","eventDate","decimalLatitude","decimalLongitude",
              "samplingProtocol","sampleSizeValue","datasetID"}
    assert required<=set(df.columns)
    assert df.reference.nunique()>=100
    counts=collections.Counter(raw_rows=len(df),source_reference_labels=int(df.reference.nunique()))
    st=collections.defaultdict(set);rec=set()
    for r in df.to_dict("records"):
        a=exact(r["scientificNamePlants"],r["taxonRankPlants"],r["genusPlants"],r["identificationQualifierPlants"])
        if a in tab:st["plant_binomial_any_record"].add(a)
        k=relation(r["interactionType"],r["interactionTypeIRI"])
        if k is None:continue
        counts["explicit_flower_relation_rows"]+=1
        if not a:continue
        if a in tab:st["explicit_flower_plant"].add(a)
        v=exact(r["scientificNameAnimals"],r["taxonRankAnimals"],r["genusAnimals"],r["identificationQualifierAnimals"])
        if not v:continue
        counts["strict_species_pair_rows"]+=1
        ref=canon(r["reference"])
        if not ref:continue
        ref="citation:"+ref.casefold()
        c=coordinate(r);y=year(r)
        counts["cited_strict_rows"]+=1
        if c is not None:counts["coordinate_rows"]+=1
        if c is not None and y is not None:counts["coordinate_year_rows"]+=1
        if canon(r["samplingProtocol"]):counts["sampling_protocol_nonempty_rows"]+=1
        if canon(r["sampleSizeValue"]):counts["sample_size_nonempty_rows"]+=1
        if a in tab:st["strict_cited_pair"].add(a)
        rec.add((a,v,ref,"chile_catalogue",k,c,y))
    return rec,st,dict(counts),{"sha256":sha(p),"git_blob":CHILE_BLOB,"source_commit":CHILE_PIN}

def carv(root,tab):
    check_repo(root,CARV_PIN);p=root/"VisitationData_Luisa_Carvalheiro-REBIPP.tsv"
    assert sha(p)==CARV_SHA
    with p.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.reader(f,delimiter="\t"))
    # Six REBIPP header rows (role, namespace, class, term, section, label).
    role=rows[0];terms=rows[3]
    assert len(role)==len(terms)
    def col(r,t):
        a=[i for i,(x,y) in enumerate(zip(role,terms)) if x.casefold()==r and y==t]
        assert len(a)==1
        return a[0]
    pc={t:col("plant",t) for t in ("scientificName","taxonRank","genus","identificationQualifier")}
    vc={t:col("animal",t) for t in ("scientificName","taxonRank","genus","identificationQualifier")}
    ic={t:col("interaction",t) for t in ("interactionType","decimalLatitude","decimalLongitude","eventDate","year","samplingProtocol","sampleSizeValue")}
    counts=collections.Counter();st=collections.defaultdict(set);rec=set()
    assert rows[5][pc["scientificName"]]=="Scientific Name" and rows[5][vc["scientificName"]]=="Scientific Name"
    for r in rows[6:]:
        if not any(x.strip() for x in r):continue
        if len(r)!=len(role):counts["ragged_rows"]+=1;continue
        counts["raw_rows"]+=1
        def get(d,t):return r[d[t]]
        a=exact(*(get(pc,t) for t in ("scientificName","taxonRank","genus","identificationQualifier")))
        if a in tab:st["plant_binomial_any_record"].add(a)
        k=relation(get(ic,"interactionType"),"")
        if not k:continue
        counts["explicit_flower_relation_rows"]+=1
        if not a:continue
        if a in tab:st["explicit_flower_plant"].add(a)
        v=exact(*(get(vc,t) for t in ("scientificName","taxonRank","genus","identificationQualifier")))
        if not v:continue
        counts["strict_species_pair_rows"]+=1
        d={t:get(ic,t) for t in ("decimalLatitude","decimalLongitude","eventDate")}
        # Only explicitly supplied event year, not study-wide dates.
        if not canon(d["eventDate"]) and re.fullmatch(r"\d{4}",canon(get(ic,"year"))):
            d["eventDate"]=canon(get(ic,"year"))
        c=coordinate(d);y=year(d)
        counts["cited_strict_rows"]+=1
        if c is not None:counts["coordinate_rows"]+=1
        if c is not None and y is not None:counts["coordinate_year_rows"]+=1
        if canon(get(ic,"samplingProtocol")):counts["sampling_protocol_nonempty_rows"]+=1
        if canon(get(ic,"sampleSizeValue")):counts["sample_size_nonempty_rows"]+=1
        if a in tab:st["strict_cited_pair"].add(a)
        rec.add((a,v,"doi:10.1111/j.1365-2664.2008.01518.x","carvalheiro_worldfair",k,c,y))
    return rec,st,dict(counts),{"sha256":sha(p),"source_commit":CARV_PIN}

def summarize(label,records,stage,n,pins,tab):
    out={"source":label,"pins":pins,"raw_accounting":n,"unique_cited_record_tuples":len(records),"coverage":[],"candidate_groups":[]}
    for roster in ("original","concordant"):
        names={s for s,z in tab.items() if roster=="original" or z["retained"]}
        for scope in ("all","rare_species","rare_genera"):
            keep=names if scope=="all" else {s for s in names if tab[s][scope]}
            out["coverage"].append({"roster":roster,"rarity_scope":scope,**coverage(records,keep,tab),
                                  "raw_stage_plant_counts":{k:len(v&keep) for k,v in sorted(stage.items())}})
        for level in ("reference","reference_coordinate","reference_coordinate_year"):
            z=windows(records,level)
            for which in ("rare_species","rare_genera"):
                out["candidate_groups"].append({"grouping":level,"roster":roster,"rarity_scope":which,**window_summary(z,tab,roster,which)})
    return out

def fixture():
    assert relation("visitor","http://purl.obolibrary.org/obo/RO_0002623")=="flower_visit"
    assert relation("pollinated by","http://purl.obolibrary.org/obo/RO_0002456")=="pollination"
    assert relation("seed disperser","http://purl.obolibrary.org/obo/RO_0002456") is None
    assert relation("visitor","http://purl.obolibrary.org/obo/RO_0002437") is None
    assert exact("Abca alba","species","Abca","")=="abca alba"
    assert exact("Abca alba","genus","Abca","") is None
    assert exact("Abca alba","species","Abca","cf.") is None
    print("Original-source direction, rank and qualifier fixtures passed")

def run(root,v1,chile_root,carv_root):
    tab,ts=traits(root,v1)
    result={"status":"bounded_original_source_alternative_not_globi_global_snapshot",
        "trait_reference":ts,"sources":[],"new_traits_or_origin_labels":0,
        "biological_effects_estimated":0,"protected_identifiers_exported":False,
        "complete_local_web_validated":False,
        "limits":"Selected public GloBI-indexed original sources; not the frozen global GloBI v0.9 archive. Catalogue records span heterogeneous methods and do not prove comparable or complete surveys. Exact original species labels, not GloBI taxonomic reconciliation. Separate sources, no independent replication or measured service claims. CC BY-SA catalogue: no row-level derived records exported."}
    for label,fn,src in (("Chile_Muschett_Fonturbel",chile,chile_root),("Carvalheiro_WorldFAIR",carv,carv_root)):
        r,st,n,pins=fn(src,tab)
        result["sources"].append(summarize(label,r,st,n,pins,tab))
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","v1","chile","carv","output"):p.add_argument("--"+k,type=Path)
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            q=run(a.root,a.v1,a.chile,a.carv)
            s=json.dumps(q,indent=2,sort_keys=True,allow_nan=False)
            a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(s+"\n")
            print(s)
    except Exception as e:
        fs=traceback.extract_tb(e.__traceback__);last=next((f for f in reversed(fs) if Path(f.filename).name==Path(__file__).name),fs[-1])
        raise SystemExit("Original source intake stopped: "+type(e).__name__+" at "+Path(last.filename).name+":"+str(last.lineno)) from None
