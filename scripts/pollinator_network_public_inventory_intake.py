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
            "plant":one(d.columns,{"plantspecies","plant","plantscientificname","plantsp"}),
            "visitor":one(d.columns,{"specificidentity","pollinatorspecies","pollinator","visitor","pollsp"}),
            "count":one(d.columns,{"nint","ninteractions","numberofinteractions"})
        }
        out["sheets"][sheet]["recognized_columns"]=cols
        if all(cols.values()) and len(set(cols.values()))==len(cols):candidates.append((sheet,d,cols))
    if len(candidates)!=1:return out|{"analysis_status":"explicit_schema_review_required","candidate_sheets":len(candidates)}
    name,d,c=candidates[0]
    # These columns and underscore-delimited labels were verified in run 46891477264.
    expected={"Island","Invasional Context","Season","Forest_Status","Anole","Plant_sp","Clase","Order","Ord_Fam","Poll_sp","N.Int"}
    if name!="Data interactions" or set(d.columns)!=expected:raise ValueError("reviewed sheet schema changed")
    c.update(order="Order",group="Ord_Fam",class_label="Clase")
    x=d[list(c.values())].rename(columns={v:k for k,v in c.items()})
    for k in c:
        if k!="count":x[k]=x[k].fillna("").str.strip()
    x["count"]=pd.to_numeric(x["count"],errors="coerce")
    missing={"","na","n/a","nan","unknown","not reported"}
    ok=x["count"].notna()&x["count"].gt(0)&x["count"].mod(1).eq(0)
    for k in ("island","site","forest","anole","season","plant","visitor"):
        ok &= ~x[k].str.casefold().isin(missing)
    z=x[ok].copy()
    out["screen"]={"positive_complete_rows":len(z),"excluded_rows":int((~ok).sum()),
                   "interaction_total":int(z["count"].sum()),"raw_numeric_interaction_total":float(x["count"].sum()),
                   "repeated_full_rows":int(z.duplicated().sum()),
                   "islands":z.island.value_counts().to_dict(),"anole_labels":z.anole.value_counts().to_dict(),
                   "forest_labels":z.forest.value_counts().to_dict(),"season_labels":z.season.value_counts().to_dict(),
                   "site_context_labels":z.site.value_counts().to_dict(),"plant_labels":int(z.plant.nunique()),
                   "visitor_labels":int(z.visitor.nunique()),"source_group_labels":z.group.value_counts().to_dict(),
                   "source_order_labels":z.order.value_counts().to_dict(),"class_labels":z.class_label.value_counts().to_dict()}
    # Without an event ID, retain repeated rows as supplied; do not assume duplicates.
    mapping={"present":"present","presence":"present","absent":"absent","absence":"absent","yes":"present","no":"absent"}
    z["exposure"]=z.anole.str.casefold().map(mapping)
    if z.exposure.isna().any() or set(z.exposure)!={"present","absent"}:
        return out|{"analysis_status":"explicit_anole_code_review_required"}
    # Original article excluded Formicidae from primary network analyses.
    # Retain original all-visitor run 46892957882 as a separately preserved sensitivity.
    ants=z.group.str.casefold().eq("formicidae")
    out["ant_exclusion"]={"ant_rows":int(ants.sum()),"ant_interactions":int(z.loc[ants,"count"].sum()),
        "before_interactions":int(z["count"].sum()),"before_plant_labels":int(z.plant.nunique()),
        "before_visitor_labels":int(z.visitor.nunique())}
    z=z.loc[~ants].copy()
    out["ant_exclusion"].update(after_rows=len(z),after_interactions=int(z["count"].sum()),
        after_plant_labels=int(z.plant.nunique()),after_visitor_labels=int(z.visitor.nunique()),
        published_totals_match=(int(z["count"].sum())==4174 and z.plant.nunique()==55 and z.visitor.nunique()==115))
    z["honeybee"]=z.visitor.str.replace("_"," ",regex=False).str.casefold().eq("apis mellifera")
    def partition(r):
        if r.honeybee:return "Apis_mellifera"
        # Source group labels are documented as Apoidea/Wasps etc.
        # Apoidea excluding exact honeybee is NOT asserted to be native bees.
        if r.group.casefold()=="apoidea":return "other_Apoidea"
        if r.group.casefold()=="aves":return "Aves"
        if r.group.casefold()=="wasps":return "Wasps"
        if r.group.casefold()=="reptilia":return "Reptilia"
        for o in ("Diptera","Lepidoptera","Coleoptera","Orthoptera"):
            if r.order.casefold()==o.casefold():return o
        return "other_or_unclassified"
    z["guild"]=z.apply(partition,axis=1)
    guilds=["Apis_mellifera","other_Apoidea","Diptera","Lepidoptera","Coleoptera","Orthoptera","Aves","Wasps","Reptilia","other_or_unclassified"]
    assert z.loc[z.honeybee,"order"].str.casefold().eq("hymenoptera").all()
    out["context_inventory"]=[]
    for k,g in z.groupby(["island","site","forest","exposure"],sort=True):
        out["context_inventory"].append({"island":k[0],"context":k[1],"forest":k[2],"exposure":k[3],
            "rows":len(g),"interactions":int(g["count"].sum()),"plant_labels":int(g.plant.nunique()),
            "visitor_labels":int(g.visitor.nunique()),"seasons":sorted(g.season.unique().tolist()),
            "guild_interactions":{a:int(g.loc[g.guild.eq(a),"count"].sum()) for a in guilds}})
    def named_plant(s):
        v=s.replace("_"," ").split()
        return len(v)==2 and bool(re.fullmatch(r"[A-Z][a-z-]+",v[0])) and bool(re.fullmatch(r"[a-z-]+",v[1])) and v[1] not in {"sp","spp","cf","aff","indet"}
    def rarefied_richness(counts,m):
        from math import comb
        n=int(counts.sum())
        return float(sum(1-(comb(n-int(k),m)/comb(n,m) if n-int(k)>=m else 0) for k in counts))
    def compare(a,p):
        A=a.groupby("visitor")["count"].sum();P=p.groupby("visitor")["count"].sum()
        aset=set(A.index);pset=set(P.index);both=aset&pset
        # Exact labels, not validated species or true loss/gain.
        ap=A/A.sum();pp=P/P.sum();idx=sorted(aset|pset)
        s0=np.array([a.loc[a.guild.eq(k),"count"].sum()/A.sum() for k in guilds])
        s1=np.array([p.loc[p.guild.eq(k),"count"].sum()/P.sum() for k in guilds])
        m=min(int(A.sum()),int(P.sum()))
        ra=rarefied_richness(A,m);rp=rarefied_richness(P,m)
        return {"equal_interaction_subsample":m,"rarefied_absent_labels":ra,"rarefied_present_labels":rp,"rarefied_label_difference":rp-ra,
                "absent_interactions":int(A.sum()),"present_interactions":int(P.sum()),
                "absent_labels":len(A),"present_labels":len(P),"shared_labels":len(both),
                "absent_only_labels":len(aset-pset),"present_only_labels":len(pset-aset),
                "partner_jaccard":len(both)/len(aset|pset),
                "visitor_share_total_variation":float(np.abs(ap.reindex(idx,fill_value=0)-pp.reindex(idx,fill_value=0)).sum()/2),
                "guild_share_total_variation":float(np.abs(s0-s1).sum()/2),
                "guild_absent_pct":dict(zip(guilds,(100*s0).tolist())),
                "guild_present_pct":dict(zip(guilds,(100*s1).tolist())),
                "guild_difference_pp":dict(zip(guilds,(100*(s1-s0)).tolist()))}
    rec=[]
    for k,g in z.groupby(["island","forest","season","plant"],sort=True):
        if g.exposure.nunique()!=2:continue
        a=g[g.exposure.eq("absent")];p=g[g.exposure.eq("present")]
        rec.append({"island":k[0],"forest":k[1],"season":k[2],"plant":k[3],"named_plant":named_plant(k[3]),
                    "absent_contexts":sorted(a.site.unique().tolist()),"present_contexts":sorted(p.site.unique().tolist()),**compare(a,p)})
    def aggregate(r):
        if not r:return {"units":0}
        t=pd.DataFrame(r)
        mean=lambda k:float(t[k].mean())
        gv=pd.DataFrame(t.guild_difference_pp.tolist(),index=t.index)
        gv0=pd.DataFrame(t.guild_absent_pct.tolist(),index=t.index)
        gv1=pd.DataFrame(t.guild_present_pct.tolist(),index=t.index)
        # Equal plant weighting sensitivity: repeated seasons within a plant
        # are not independent replicates.
        gvp=gv.assign(plant=t.plant).groupby("plant").mean()
        return {"units":len(t),"plant_labels":int(t.plant.nunique()),"island_or_island_pair_labels":int(t.island.nunique()),
                "mean_jaccard":mean("partner_jaccard"),"mean_visitor_share_total_variation":mean("visitor_share_total_variation"),
                "mean_guild_share_total_variation":mean("guild_share_total_variation"),
                "mean_absent_labels":mean("absent_labels"),"mean_present_labels":mean("present_labels"),
                "mean_rarefied_absent_labels":mean("rarefied_absent_labels"),"mean_rarefied_present_labels":mean("rarefied_present_labels"),
                "mean_rarefied_label_difference":mean("rarefied_label_difference"),
                "mean_absent_only_labels":mean("absent_only_labels"),"mean_present_only_labels":mean("present_only_labels"),
                "mean_absent_guild_pct":gv0.mean().to_dict(),"mean_present_guild_pct":gv1.mean().to_dict(),
                "mean_guild_difference_pp":gv.mean().to_dict(),"equal_plant_guild_difference_pp":gvp.mean().to_dict(),
                "honeybee_share_increased_units":int((gv.Apis_mellifera>0).sum()),"honeybee_share_decreased_units":int((gv.Apis_mellifera<0).sum()),
                "interactions_absent":int(t.absent_interactions.sum()),"interactions_present":int(t.present_interactions.sum())}
    out["within_island"]={"all":aggregate(rec),"named_plant":aggregate([r for r in rec if r["named_plant"]]),
                          "min5_each":aggregate([r for r in rec if min(r["absent_interactions"],r["present_interactions"])>=5]),
                          "by_island":{i:aggregate([r for r in rec if r["island"]==i]) for i in sorted({r["island"] for r in rec})},
                          "units":rec}
    # Cross-island matched natural-forest comparisons, presented only as
    # distinct context-pair descriptions. Exposure is confounded with island.
    # No pooled cross-island estimate or inference.
    other=[]
    for k,g in z.groupby(["forest","season","plant"],sort=True):
        if k[0].casefold()!="natural":continue
        for (i,si),a in g[g.exposure.eq("absent")].groupby(["island","site"]):
            for (j,sj),p in g[g.exposure.eq("present")].groupby(["island","site"]):
                if i==j:continue
                other.append({"island":str(i)+"__"+str(j),"absent_context":si,"present_context":sj,
                              "season":k[1],"plant":k[2],"named_plant":named_plant(k[2]),**compare(a,p)})
    pairs={}
    for s in sorted({(r["absent_context"],r["present_context"]) for r in other}):
        rows=[r for r in other if (r["absent_context"],r["present_context"])==s]
        pairs["__".join(s)]={"all":aggregate(rows),"min5_each":aggregate([r for r in rows if min(r["absent_interactions"],r["present_interactions"])>=5])}
    out["cross_island_natural_context_pairs"]=pairs
    out["analysis_status"]="descriptive_only"
    out["warning"]="Positive documented visitor labels and interaction counts only. No verified equal per-unit effort (rarefaction equalizes interaction count, not field effort), species identity of morphospecies across contexts, or independent site-level replication (source contexts pool sites). No causal anole effect, pollination effectiveness, demographic compensation, global isolation test or floral trait link. No inferential p-values. Repeated source rows retained in absence of event ID."
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    report={}
    for key,fun in [("ogasawara",ogasawara)]:
        try:report[key]=fun()
        except Exception as e:report[key]={"status":"source_unavailable_or_schema_failed","reason":str(e)[:500]}
        print("INTAKE_RESULT",key,json.dumps(report[key],ensure_ascii=False,allow_nan=False),flush=True)
    (a.out/"receipt.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
if __name__=="__main__":main()
