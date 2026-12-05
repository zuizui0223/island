"""Public indexed species-description acquisition; protected target crosswalk only in custody."""
from __future__ import annotations
import argparse,hashlib,json,re,time,urllib.parse,urllib.robotparser
from pathlib import Path
from collections import Counter,defaultdict
import pandas as pd
import requests
from bs4 import BeautifulSoup
from run_island_b_checklist_join import hawaii_data,geography,val
from run_island_b_native_status_frame import INPUTS
from run_island_b_axis_neighborhood import _complete_direct,_by_genus,strict_direct_928_flora,TRAITS

INDEX="https://naturalhistory2.si.edu/botany/hawaiianflora/allthelist2.htm"
AGENT="IslandBResearch"
UA="IslandBResearch/1.0 (bounded scholarly flora retrieval)"
FORMS={
"campanulate":"bell_campanulate","bell-shaped":"bell_campanulate",
"tubular":"tubular","tube-shaped":"tubular",
"funnelform":"funnel_trumpet","funnel-shaped":"funnel_trumpet","trumpet-shaped":"funnel_trumpet","infundibuliform":"funnel_trumpet",
"rotate":"open_radial","star-shaped":"open_radial","salverform":"salverform","salver-shaped":"salverform","hypocrateriform":"salverform",
"urceolate":"urn_urceolate","urn-shaped":"urn_urceolate","bilabiate":"bilabiate","two-lipped":"bilabiate","2-lipped":"bilabiate","papilionaceous":"papilionaceous"
}
PAT="|".join(re.escape(s) for s in sorted(FORMS,key=len,reverse=True))
# Only direct whole-flower subject and simple explicit predicate. An arbitrary tube/tepal shape is not whole form.
FORM=re.compile(r"\b(?:corollas?|flowers?|perianths?)\s*(?:(?:are|is|usually|broadly|narrowly|shortly)\s+|[, :–-]\s*){0,4}(?P<term>"+PAT+r")\b",re.I)
BLOCK=re.compile(r"\b(?:or|rarely|sometimes|occasionally|variable|cultivars?|hybrid|unlike|compared|not|never|bud|fruiting|male|female|staminate|pistillate|florets?)\b",re.I)

def candidate(desc):
    # Look for every explicitly stated form term, including competing ones.
    allvals={FORMS[m.group(0).lower()] for m in re.finditer(r"\b(?:"+PAT+r")\b",desc,re.I)}
    matches=list(FORM.finditer(desc))
    if not matches:return None,"no_direct_grammar"
    vals={FORMS[m["term"].lower()] for m in matches}
    if len(vals)!=1 or allvals!=vals:return None,"multiple_or_ambiguous_shape_terms"
    m=matches[0]
    s=max(desc.rfind(";",0,m.start()),desc.rfind(".",0,m.start()),desc.rfind("\n",0,m.start()))+1
    ends=[x for x in (desc.find(";",m.end()),desc.find(".",m.end()),desc.find("\n",m.end())) if x>=0]
    e=min(ends) if ends else len(desc)
    clause=desc[s:e].strip()
    if BLOCK.search(clause):return None,"variation_or_comparative_context"
    return (next(iter(vals)),clause),"pending_manual_review"

def selftest():
    assert candidate("Corolla campanulate, white.")[0][0]=="bell_campanulate"
    assert candidate("Flowers small; calyx campanulate.")[0] is None
    assert candidate("Corolla tubular or campanulate.")[0] is None
    assert candidate("Corolla not tubular.")[0] is None
    assert candidate("Corolla tubular; lobes rotate.")[0] is None

def targets(root,folder,polygons):
    for p,h in INPUTS.items():
        assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    l=pd.read_csv(root/"fixed/source/current/evidence/direct_only_trait_ledger.csv.gz",
                  usecols=["accepted_species","trait_name","normalized_value","evidence_scope","evidence_quality"])
    f=pd.read_csv(root/"fixed/canonical/input/chapter1_status_flora.csv.gz",usecols=["island_id","accepted_species","origin_status"])
    ori,g=strict_direct_928_flora(l,f);triple=_complete_direct(l);assert len(triple)==2234 and g["n_original_eligible_islands"]==928
    axes=tuple(TRAITS)
    good=l[l.trait_name.isin(axes)&l.evidence_scope.eq("species_direct")&l.evidence_quality.isin(["high","medium"])&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains("|",regex=False)]
    assert not good.duplicated(["accepted_species","trait_name"]).any()
    a={s:set(x.trait_name) for s,x in good.groupby("accepted_species")}
    assert {s for s,v in a.items() if len(v)==3}==set(triple.index)
    multi=l[l.trait_name.eq("floral_form")&l.evidence_scope.eq("species_direct")&l.normalized_value.astype(str).str.contains("|",regex=False)]
    multiform=set(multi.accepted_species)
    ca,hr=hawaii_data(folder/"hawaii.xlsx");geo,mapped,_=geography(root,polygons,hr["island_codebook_verified"])
    assert set(ori.island_id).issubset(set(geo.island_id))
    mapped={c:i for c,i in mapped.items() if i in set(ori.island_id)};assert len(mapped)==6
    per={}
    for c,i in mapped.items():
        v=set(ca.loc[ca.code.eq(c)&ca.candidate.isin(["native_strict","archipelago_native_present"]),"accepted_species"])
        per[c]=v&set(f.loc[f.island_id.eq(i),"accepted_species"])
    ns=set().union(*per.values())
    missing={(s,next(iter(set(axes)-a[s]))) for s in ns if len(a.get(s,set()))==2}
    assert Counter(t for _,t in missing)=={"floral_form":49,"floral_symmetry":18,"flower_primary_color":9}
    return {s for s,t in missing if t=="floral_form"},multiform

class Fetch:
    def __init__(self):
        self.s=requests.Session();self.s.headers["User-Agent"]=UA;self.n=0;self.rp={}
    def get(self,u):
        p=urllib.parse.urlsplit(u)
        if p.scheme!="https" or p.netloc!="naturalhistory2.si.edu":return None,"not_provider_index"
        origin=p.scheme+"://"+p.netloc
        if origin not in self.rp:
            rp=urllib.robotparser.RobotFileParser()
            try:
                r=self.s.get(origin+"/robots.txt",timeout=20)
                if r.status_code==200:rp.parse(r.text.splitlines())
                elif r.status_code==404:rp.allow_all=True
                else:return None,"robots_unavailable"
            except requests.RequestException:return None,"robots_unavailable"
            self.rp[origin]=rp
        if not self.rp[origin].can_fetch(AGENT,u):return None,"robots_disallow"
        if self.n>=50:return None,"request_budget"
        self.n+=1;time.sleep(1.25)
        try:
            r=self.s.get(u,timeout=22,allow_redirects=True)
            if r.status_code!=200:return None,"http_"+str(r.status_code)
            if urllib.parse.urlsplit(r.url).netloc!="naturalhistory2.si.edu":return None,"off_provider_redirect"
            if len(r.content)>5_000_000:return None,"response_cap"
            return r,"ok"
        except requests.RequestException:return None,"network_error"

def find_description(soup,sp):
    # Exact public indexed name must also occur in a species-level heading or record title.
    # The older site's detail layout may not provide a labeled morphological description.
    labels=[val(t.get_text(" ",strip=True)) for t in soup.find_all(["h1","h2","h3","h4","title","b","strong"])]
    name_ok=any(x==sp or x.startswith(sp+" ") for x in labels)
    if not name_ok:return None,"identity_not_verified"
    for t in soup.find_all(["h1","h2","h3","h4","b","strong","th","td"]):
        a=val(t.get_text(" ",strip=True))
        if a.casefold().rstrip(":") not in ("description","flowers","flower description","morphology"):continue
        # Label plus separate body cell/paragraph. Never inspect whole-page/specimen text.
        sib=t.find_next_sibling()
        if sib is None and t.parent.name in ("td","tr","p"):
            sib=t.parent.find_next_sibling()
        if sib is None:continue
        txt=val(sib.get_text(" ",strip=True))
        if len(txt)>=15 and len(txt)<=15000 and re.search(r"\b(corollas?|flowers?|perianths?)\b",txt,re.I):
            if re.search(r"\b(?:collector|specimen record|locality|synonyms)\b",txt,re.I):continue
            return txt,"ok"
    return None,"no_delimited_description"

def run(root,folder,polygons,out):
    selftest();ts,multi=targets(root,folder,polygons)
    f=Fetch();idx,why=f.get(INDEX)
    rec={"status":"form_acquisition_review_only","target_cells":49,"baseline_verified":True,"source_index":INDEX,
         "index_fetch":why,"new_traits_promoted":0,"new_roster_rows":0,"new_native_labels":0}
    counts=Counter();forms=Counter();packet=[]
    if idx is None:
        counts["index_unavailable"]=len(ts)
    else:
        rec["index_sha256"]=hashlib.sha256(idx.content).hexdigest()
        links=defaultdict(set)
        soup=BeautifulSoup(idx.content,"html.parser")
        for tag in soup.find_all("a",href=True):
            sp=val(tag.get_text(" ",strip=True))
            if sp in ts:links[sp].add(urllib.parse.urljoin(INDEX,tag["href"]))
        rec["exact_index_names"]=len(links)
        for sp in sorted(ts):
            if sp in multi:counts["existing_multistate_not_collapsed"]+=1;continue
            if sp not in links:counts["no_exact_index_name"]+=1;continue
            if len(links[sp])!=1:counts["ambiguous_index_links"]+=1;continue
            u=next(iter(links[sp]));r,why=f.get(u)
            if r is None:counts[why]+=1;continue
            desc,why=find_description(BeautifulSoup(r.content,"html.parser"),sp)
            if desc is None:counts[why]+=1;continue
            c,why=candidate(desc);counts[why]+=1
            if c:
                state,excerpt=c;forms[state]+=1
                packet.append(dict(name=sp,axis="floral_form",state=state,source=u,
                    page_sha256=hashlib.sha256(r.content).hexdigest(),excerpt=excerpt,status="manual_review_required"))
    assert sum(counts.values())==49
    rec.update(outcome_counts=dict(counts),candidate_form_counts=dict(forms),review_candidates=len(packet),
               detail_requests=max(f.n-1,0),review_packet_scope="ephemeral source custody; deterministic re-acquisition required for private manual review; no public candidate identities")
    # Acknowledge that the packet has not been durably stored or promoted. No raw candidate upload.
    rec["private_packet_sha256"]=hashlib.sha256(json.dumps(packet,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(rec,indent=2,sort_keys=True)+"\n")
    print("Frozen form target coverage and review-only evidence audit completed")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    try:run(a.root,a.folder,a.polygons,a.output)
    except Exception as e:raise SystemExit("Form acquisition stopped: "+type(e).__name__) from None
