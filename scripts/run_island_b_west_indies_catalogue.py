"""2012 West Indies catalogue: conservative digital-text review candidates only."""
from __future__ import annotations
import argparse,hashlib,json,re,unicodedata
from collections import Counter,defaultdict
from pathlib import Path
import fitz
import geopandas as gpd
import pandas as pd
from shapely.geometry import Point
from run_island_b_priority_gift_source import priorities
# Public named geographic anchors, independent of the protected cohort.
# Lesser Antilles: https://academic.oup.com/view-large/80942036
# USGS physical island points: OFR 2011-1133, pp. 198-199.
# Areas USVI: https://www.nrcs.usda.gov/state-offices/caribbean-area/nrcs-in-the-caribbean
# Large islands coordinates: 2024 CIA World Factbook; area range from
# https://en.wikipedia.org/wiki/List_of_Caribbean_islands_by_area (screen only).
# Geographic mapping alone never certifies a source's origin scope.
ANCHORS={
"Cuba":(-80,21.5,105806),"Jamaica":(-77.5,18.25,10990),
"Puerto Rico":(-66.5,18.25,8868),"Hispaniola":(-70.5,19,76479),
"Anguilla":(-63.0509,18.2216,90),"Barbados":(-59.5514,13.1556,460),
"Dominica":(-61.3365,15.4259,751),"Grenada":(-61.6667,12.1167,310),
"Martinique":(-60.9988,14.6680,1100),"Montserrat":(-62.1899,16.7376,100),
"Saba":(-63.2312,17.6392,13),"St. Martin":(-63.0538,18.0642,85),
"St. Eustatius":(-62.9765,17.4890,20),"St. Lucia":(-60.9719,13.9003,616),
"St. Croix":(-64.7613,17.7377,85*2.589988),"St. Thomas":(-64.9299,18.3500,32*2.589988),
"St. John":(-64.7533,18.3435,19*2.589988),"Vieques":(-65.4248,18.1281,135),
"Marie Galante":(-61.2626,15.9396,160)}
def norm(s):return " ".join(str(s).replace("\u00ad","").split())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def geo_token(s):return norm(s).strip(" .").casefold()
LOOK={geo_token(k):k for k in ANCHORS}
LOOK["st martin"]="St. Martin";LOOK["st croix"]="St. Croix";LOOK["st thomas"]="St. Thomas";LOOK["st john"]="St. John";LOOK["st eustatius"]="St. Eustatius";LOOK["st lucia"]="St. Lucia"
def split_locations(s):
    # Remove parent group if more detailed children explicitly named.
    # Exact tokens only. Unclosed parentheses cause rejection.
    if s.count("(")!=s.count(")"):return []
    if re.search(r"\b(?:not|except|excluding|possibly|probably|doubtful|questionable|uncertain|reported|misidentified)\b|\?",s,re.I):return []
    # Split top-level tokens on comma or conjunction.
    parts=[];depth=0;buf=""
    for t in re.split(r"([(),]|\band\b)",s,flags=re.I):
        if t=="(":depth+=1
        if t==")":depth-=1
        if depth==0 and (t=="," or t.casefold()=="and"):
            parts.append(buf);buf=""
        else:buf+=t
    parts.append(buf)
    out=[]
    for x in parts:
        if "(" in x:
            z=re.fullmatch(r"[^()]*\(([^()]*)\)\s*\.?",x.strip())
            if z:out.extend(split_locations(z[1]))
        elif geo_token(x) in LOOK:out.append(LOOK[geo_token(x)])
    return out
def status_clauses(s):
    if re.search(r"\b(?:not|except|excluding|possibly|probably|doubtful|questionable|uncertain|misidentified)\b|\?",s,re.I):return []
    ms=list(re.finditer(r"\b(native to|endemic to|exotic in|cultivated in)\b",s,re.I))
    out=[]
    for i,m in enumerate(ms):
        state=m[1].casefold()
        if state=="cultivated in":continue
        body=s[m.end():ms[i+1].start() if i+1<len(ms) else len(s)].strip(" ;,")
        for place in split_locations(body):
            out.append((place,"introduced" if state=="exotic in" else "native"))
    return out

def test():
    assert set(status_clauses("Exotic in Virgin Islands (St. Thomas), Lesser Antilles (Dominica, Barbados); native to Africa."))=={("St. Thomas","introduced"),("Dominica","introduced"),("Barbados","introduced")}
    assert status_clauses("Native to Puerto Rico (Vieques).")==[("Vieques","native")]
    assert not status_clauses("Cultivated in Cuba; native to Asia.")
    assert not status_clauses("Native to Bahamas and Lesser Antilles.")
    assert not status_clauses("Native to Cuba, possibly Jamaica.")

def lines_on_page(page):
    out=[[],[]];mid=page.rect.width/2
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines",[]):
            sp=l["spans"];text=norm("".join(s["text"] for s in sp))
            if not text:continue
            x0,y0,x1,y1=l["bbox"]
            if y0<30 or y1>page.rect.height-25:continue
            if x0<mid-3 and x1>mid+3:continue
            # Recognize the actual provider's Sabon-BoldItalic accepted-name style.
            lead=""
            for s in sp:
                f=s["font"].lower();v=s["text"]
                if not v.strip():
                    if lead:lead+=v
                    continue
                bold=bool(s["flags"]&16) or "bold" in f or "demi" in f
                italic=bool(s["flags"]&2) or "italic" in f or "oblique" in f
                if not (bold and italic and "sabon-bolditalic" in f):break
                lead+=v
            lead=norm(lead)
            out[int(x0>=mid)].append((y0,x0,text,lead))
    return [sorted(x,key=lambda v:(v[0],v[1])) for x in out]

HEAD=re.compile(r"^([A-Z][a-z-]+ [a-z][a-z-]+)(?:\s|$)")
FIELD=re.compile(r"^(?:Distribution|References?|Common Names?|Note|Notes|Type|Types)\s*:",re.I)
RANK=re.compile(r"\b(?:subsp\.|ssp\.|var\.|forma|f\.)\s+[a-z]",re.I)
PUBLIC_TEST={"Hypericum nitidum":("Cuba","native"),"Hypericum perforatum":("Cuba","introduced"),"Barleria repens":("St. Thomas","introduced")}
def read_pdf(pdf):
    doc=fitz.open(pdf)
    assert len(doc)==1221 and sha(pdf)=="14f844558530245bcfe67a3b1bde2bbc3f75820b1b60ccc0ee4d7e62d5ce042e"
    front=" ".join(doc[i].get_text() for i in range(min(10,len(doc))))
    if "Catalogue of Seed Plants of the West Indies" not in front or "Acevedo" not in front:
        raise ValueError("wrong_document")
    counts=Counter();res=defaultdict(set);examples={};pages_by_record={}
    # Printed page 1 occurs after the front matter; locate using the running
    # printed page number or first catalogue entries. Use Distribution only
    # and exclude the appendix, which has checklist names but no Distribution.
    for pn,page in enumerate(doc):
        if pn<20 or pn>=1000:continue
        for col in lines_on_page(page):
            heads=[]
            for i,(_,_,txt,bold) in enumerate(col):
                m=HEAD.match(bold)
                if m and "=" not in txt and not RANK.search(txt) and not re.search(r"\b(?:sensu|non|auct\.)\b",txt,re.I):
                    # Bold prefix must start with a full binomial.
                    heads.append((i,m[1]))
            for j,(i,name) in enumerate(heads):
                end=heads[j+1][0] if j+1<len(heads) else len(col)
                block=[x[2] for x in col[i:end]]
                dist=[k for k,t in enumerate(block) if t.startswith("Distribution:")]
                refs=[k for k,t in enumerate(block) if re.match(r"^References?:",t)]
                counts["accepted_heading_candidates"]+=1
                if len(dist)!=1 or len(refs)!=1 or refs[0]<=dist[0]:continue
                k=dist[0];stop=next((a for a in range(k+1,len(block)) if FIELD.match(block[a])),len(block))
                if stop>refs[0]:continue
                distribution=norm(" ".join(block[k:stop]).removeprefix("Distribution:"))
                if not distribution or len(distribution)>2500:continue
                # The accepted heading and explicit distribution are both required;
                # final human review will inspect the source page and taxonomy.
                counts["same_column_distribution_and_reference"]+=1
                st=set(status_clauses(distribution))
                for a in st:res[name].add(a)
                if st:counts["explicit_named_island_treatments"]+=1
                if name in PUBLIC_TEST:
                    examples[name]=list(sorted(st))
                    pages_by_record[name]=pn+1
    ok={k:tuple(v) in res.get(k,set()) for k,v in PUBLIC_TEST.items()}
    return res,dict(page_count=len(doc),layout_counts=dict(counts),public_example_checks=ok,
                    public_example_pdf_pages=pages_by_record,source_sha256=sha(pdf),source_bytes=pdf.stat().st_size)

def run(root,pdf,polygons,out):
    test()
    q,u,f,priority=priorities(root)
    geo=gpd.read_file(polygons).to_crs(4326)
    assert geo.island_id.is_unique and len(geo)==8265 and set(f.island_id)<=set(geo.island_id)
    mapping={}
    for place,(lon,lat,area) in ANCHORS.items():
        hit=geo[geo.geometry.contains(Point(lon,lat))]
        if len(hit)==1 and .75<=float(hit.area_km2.iloc[0])/area<=1.25:
            mapping[place]=hit.island_id.iloc[0]
    assert len(set(mapping.values()))==len(mapping)
    pmap={i:pl for pl,i in mapping.items()}
    entries,receipt=read_pdf(pdf)
    result=dict(status="catalogue_candidate_intake_only",priority=priority,source=receipt,
        anchors_checked=len(ANCHORS),anchors_passed=len(mapping),
        priority_islands_geographically_screened=int(q.key.isin(mapping.values()).sum()),
        priority_quota_in_named_geographic_screen=int(q.loc[q.key.isin(mapping.values()),"cost"].sum()),
        source_layout_gate=all(receipt["public_example_checks"].values()),new_origin_labels_promoted=0,
        source_overlap_with_GIFT_unknown=True,no_new_effect_fit=True)
    if result["source_layout_gate"]:
        positives=[];conflicts=0
        for row in u.itertuples():
            pl=pmap.get(row.island_id)
            if pl is None:continue
            values={v for place,v in entries.get(row.accepted_species,set()) if place==pl}
            if len(values)>1:conflicts+=1;continue
            if len(values)==1:positives.append((row.island_id,next(iter(values)),pd.notna(row.n_status_rows)))
        pos=pd.DataFrame(positives,columns=["key","status","old_source"])
        z=q.copy();z["possible"]=z.key.map(pos.groupby("key").size()).fillna(0).astype(int)
        known_same=known_disagree=0
        for row in f[f.origin_status.ne("unresolved")&f.island_id.isin(mapping.values())].itertuples():
            values={v for place,v in entries.get(row.accepted_species,set()) if place==pmap[row.island_id]}
            if len(values)==1:
                if row.origin_status in values:known_same+=1
                else:known_disagree+=1
        result.update(review_candidates=int(len(pos)),candidate_status_counts={str(k):int(v) for k,v in pos.status.value_counts().items()},
           candidates_with_existing_source=int(pos.old_source.sum()),candidates_without_existing_source=int((~pos.old_source.astype(bool)).sum()),
           conflicting_candidate_rows=conflicts,quota_coverage_upper_bound=int(z[["cost","possible"]].min(axis=1).sum()),
           priority_islands_whose_quota_could_be_met=int(z.possible.ge(z.cost).sum()),
           known_labels_agree=known_same,known_labels_disagree=known_disagree)
    else:result["reason"]="Public example layout checks incomplete; no candidate counts asserted."
    result["limits"]="Source geography may include offshore islets. Printed catalogue taxonomy is historical; no physical-island origin label or independent replication established. Only review candidates, not adopted data. No raw source or protected identity export."
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    assert not any('"'+k+'"' in txt for k in ("island_id","accepted_species","entity_ID","list_ID","ref_ID","spatial_block","longitude","latitude"))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(txt+"\n")
    print("West Indies catalogue source-layout and anonymous review-candidate audit completed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","pdf","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.root,a.pdf,a.polygons,a.output)
    except Exception as e:raise SystemExit("Catalogue audit stopped: "+type(e).__name__) from None
