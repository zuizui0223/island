"""Public global network inventory + subtropical island direct-interaction intake.
Metadata is not interaction data. Ogasawara contrasts are observational local
descriptions, never estimates of isolation, colonization or pollination efficacy.
"""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests

BRITO="10.5061/dryad.ffbg79d8z"
OGASAWARA="10.5281/zenodo.19221853"
OGFILE="Data_Quitianetal2026_B.xlsx"
OGMD5="68f295b91605ea82bce0c05bffc7f884"
UA={"User-Agent":"island-network-public-source-intake/1.0"}
def fetch(url,limit=40_000_000):
    with requests.get(url,headers=UA,timeout=(15,70),stream=True) as r:
        r.raise_for_status()
        b=bytearray()
        for c in r.iter_content(1024*1024):
            b.extend(c)
            if len(b)>limit:raise ValueError("download size cap")
        return bytes(b)
def sha(b):return hashlib.sha256(b).hexdigest()
def md5(b):return hashlib.md5(b).hexdigest()
def norm(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
def preview(d):
    return {"rows":len(d),"columns":[str(c) for c in d.columns],
            "first_rows":d.head(3).fillna("").astype(str).to_dict("records")}
def one(cols,aliases):
    hit=[c for c in cols if norm(c) in aliases]
    return hit[0] if len(hit)==1 else None
def get_brito():
    # Discover public file URL from the DOI's API metadata; no alternate credential route.
    from urllib.parse import quote,urljoin
    root="https://datadryad.org"
    r=json.loads(fetch(root+"/api/v2/datasets/"+quote("doi:"+BRITO,safe="")))
    vers=r.get("_links",{}).get("stash:version",{}).get("href")
    if not vers:raise ValueError("version link absent")
    ver=json.loads(fetch(urljoin(root,vers)))
    fl=ver.get("_links",{}).get("stash:files",{}).get("href")
    if not fl:raise ValueError("files link absent")
    files=json.loads(fetch(urljoin(root,fl))).get("_embedded",{}).get("stash:files",[])
    m=[x for x in files if x.get("path","").endswith("code-ecography.zip")]
    if len(m)!=1:raise ValueError("expected unique deposited archive")
    f=m[0]
    out={"doi":BRITO,"metadata_title":r.get("title"),"version":ver.get("versionNumber"),"file":{k:f.get(k) for k in ("path","size","digest","digestType")},"status":"metadata_only"}
    link=f.get("_links",{}).get("stash:download",{}).get("href")
    if not link:return out|{"reason":"public download link absent"}
    try:b=fetch(urljoin(root,link))
    except Exception as e:return out|{"reason":str(e)[:400]}
    if f.get("size") is not None and len(b)!=int(f["size"]):raise ValueError("Dryad size mismatch")
    if f.get("digest") and f.get("digestType"):
        h=hashlib.new(f["digestType"].lower().replace("-",""),b).hexdigest()
        if h.lower()!=f["digest"].lower():raise ValueError("Dryad digest mismatch")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        if z.testzip():raise ValueError("archive CRC failure")
        files=[n for n in z.namelist() if Path(n).name=="webs.csv" and not n.startswith("__MACOSX/")]
        if len(files)!=1:raise ValueError("metadata table not unique")
        raw=z.read(files[0]);d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python",dtype=str)
        out.update(status="inventory_read",archive_sha256=sha(b),table_sha256=sha(raw),table=preview(d),file_members=z.namelist()[:80])
        lat=one(d.columns,{"latitude","lat","decimallatitude"});lon=one(d.columns,{"longitude","lon","long","decimallongitude"})
        if lat and lon:
            y=pd.to_numeric(d[lat],errors="coerce");x=pd.to_numeric(d[lon],errors="coerce")
            ok=y.between(-90,90)&x.between(-180,180)&~(x.eq(0)&y.eq(0))
            out["coordinate_support"]={"valid_nominal_coordinates":int(ok.sum()),"tropical_latitude_rows":int((ok&y.abs().le(23.5)).sum()),"coordinate_columns":[lat,lon]}
        # All unique column values for low-cardinality fields, no assumed island label.
        out["low_cardinality_fields"]={str(c):d[c].fillna("").value_counts().to_dict() for c in d.columns if d[c].nunique(dropna=False)<=35}
    return out
def ogasawara():
    b=fetch("https://zenodo.org/records/19221853/files/"+OGFILE+"?download=1")
    if md5(b)!=OGMD5:raise ValueError("original workbook MD5 mismatch")
    book=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
    out={"doi":OGASAWARA,"sha256":sha(b),"md5":md5(b),"bytes":len(b),"sheets":{},"status":"workbook_verified"}
    candidates=[]
    for sheet in book.sheet_names:
        d=pd.read_excel(book,sheet_name=sheet,dtype=str)
        out["sheets"][sheet]=preview(d)
        cols={
            "island":one(d.columns,{"island"}),
            "site":one(d.columns,{"invasionalcontext","site","siteid","sitecode"}),
            "forest":one(d.columns,{"foreststatus","forest","habitatcondition"}),
            "anole":one(d.columns,{"anole","anolepresence"}),
            "season":one(d.columns,{"season","samplingperiod"}),
            "plant":one(d.columns,{"plantspecies","plant","plantscientificname"}),
            "visitor":one(d.columns,{"specificidentity","pollinatorspecies","pollinator","visitor"}),
            "count":one(d.columns,{"nint","ninteractions","numberofinteractions"})
        }
        out["sheets"][sheet]["recognized_columns"]=cols
        if all(cols.values()) and len(set(cols.values()))==len(cols):candidates.append((sheet,d,cols))
    if len(candidates)!=1:return out|{"analysis_status":"explicit_schema_review_required","candidate_sheets":len(candidates)}
    name,d,c=candidates[0];x=d[list(c.values())].rename(columns={v:k for k,v in c.items()})
    for k in c:
        if k!="count":x[k]=x[k].fillna("").str.strip()
    x["count"]=pd.to_numeric(x["count"],errors="coerce")
    missing={"","na","n/a","nan","unknown","not reported"}
    ok=x["count"].notna()&x["count"].gt(0)&x["count"].mod(1).eq(0)
    for k in c:
        if k!="count":ok &= ~x[k].str.casefold().isin(missing)
    z=x[ok].copy()
    out["screen"]={"positive_complete_rows":len(z),"excluded_rows":int((~ok).sum()),"islands":z.island.value_counts().to_dict(),"anole_labels":z.anole.value_counts().to_dict(),"forest_labels":z.forest.value_counts().to_dict(),"season_labels":z.season.value_counts().to_dict(),"site_context_labels":z.site.value_counts().to_dict(),"plant_labels":int(z.plant.nunique()),"visitor_labels":int(z.visitor.nunique())}
    # Source labels must explicitly identify presence and absence; no arbitrary 0/1 recode.
    mapping={"present":"present","presence":"present","absent":"absent","absence":"absent","yes":"present","no":"absent"}
    z["exposure"]=z.anole.str.casefold().map(mapping)
    if z.exposure.isna().any() or set(z.exposure)!={"present","absent"}:
        return out|{"analysis_status":"explicit_anole_code_review_required"}
    z["honeybee"]=z.visitor.str.casefold().eq("apis mellifera")
    rec=[]
    # Same island, forest condition, season, and plant label. Pooled source site
    # contexts within exposure; do not call repeated labels independent sites.
    for k,g in z.groupby(["island","forest","season","plant"],sort=True):
        if g.exposure.nunique()!=2:continue
        a=g[g.exposure.eq("absent")];p=g[g.exposure.eq("present")]
        A=set(a.visitor);P=set(p.visitor)
        row={"island":k[0],"absent_labels":len(A),"present_labels":len(P),"shared_labels":len(A&P),
             "partner_jaccard":len(A&P)/len(A|P),
             "absent_honeybee_share":float(a.loc[a.honeybee,"count"].sum()/a["count"].sum()),
             "present_honeybee_share":float(p.loc[p.honeybee,"count"].sum()/p["count"].sum()),
             "absent_site_contexts":a.site.nunique(),"present_site_contexts":p.site.nunique()}
        rec.append(row)
    r=pd.DataFrame(rec)
    out["analysis_status"]="descriptive_only";out["paired_plant_season_forest_island_units"]=len(r)
    out["paired_islands"]=int(r.island.nunique()) if len(r) else 0
    if len(r):
        r["honeybee_share_difference_pp"]=100*(r.present_honeybee_share-r.absent_honeybee_share)
        r["visitor_label_difference"]=r.present_labels-r.absent_labels
        out["by_island"]=r.groupby("island")[["partner_jaccard","honeybee_share_difference_pp","visitor_label_difference"]].agg(["mean","count"]).to_string()
        out["equal_unit_means"]={k:float(r[k].mean()) for k in ("partner_jaccard","honeybee_share_difference_pp","visitor_label_difference")}
        out["equal_island_means"]={k:float(r.groupby("island")[k].mean().mean()) for k in ("partner_jaccard","honeybee_share_difference_pp","visitor_label_difference")}
    out["warning"]="Positive documented visitor labels and interaction counts only. No comparable effort or stable morphospecies cross-site identity established; site context is not an independent replicate. Honeybee share is a compositional observation, not effective pollination or causal displacement. Four islands in one archipelago, no global isolation test."
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    report={}
    for key,fun in [("brito",get_brito),("ogasawara",ogasawara)]:
        try:report[key]=fun()
        except Exception as e:report[key]={"status":"source_unavailable_or_schema_failed","reason":str(e)[:500]}
        print("INTAKE_RESULT",key,json.dumps(report[key],ensure_ascii=False,allow_nan=False),flush=True)
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
if __name__=="__main__":main()
