"""Bishop Museum public native catalogue and species-level Flowers-section retrieval.
No protected species names submitted to a search box or API; only observed public detail URLs.
"""
from __future__ import annotations
import argparse,hashlib,json,re,time,urllib.parse,urllib.robotparser,os
from pathlib import Path
from collections import Counter,defaultdict
import requests
from bs4 import BeautifulSoup
from playwright.sync_api import sync_playwright,TimeoutError as PWTimeout
from run_island_b_hawaii_form_acquisition import targets,FORMS,PAT,candidate
from run_island_b_checklist_join import val

START="https://www.plantsofhawaii.org/content?page=1"
HOSTS={"plantsofhawaii.org","www.plantsofhawaii.org"}
UA="IslandBResearch/1.0 (bounded scholarly flora retrieval)"
def provider(u):
    p=urllib.parse.urlsplit(u)
    return p.scheme=="https" and p.netloc in HOSTS
def canonical(u):
    p=urllib.parse.urlsplit(u)
    return urllib.parse.unquote(p.path).rstrip("/")
def hash_(b):return hashlib.sha256(b).hexdigest()

def form_candidate(txt):
    # More inclusive review-only grammar, still strict about whole floral organ and unique state.
    all_terms={FORMS[m.group(0).lower()] for m in re.finditer(r"\b(?:"+PAT+r")\b",txt,re.I)}
    if len(all_terms)!=1:return None,"no_unique_shape_term"
    m=re.search(r"\b(?:corollas?|flowers?|perianths?)\b(?P<bridge>[^;.!?]{0,75}?)\b(?P<term>"+PAT+r")\b",txt,re.I)
    if m is None:return None,"no_direct_whole_flower_grammar"
    bridge=m["bridge"]
    if re.search(r"\b(?:tubes?|lobes?|petals?|sepals?|calyx|calyces|pedicels?|peduncles?|bracts?|anthers?|filaments?|stamens?|styles?|ovary|ovaries|hypanthium|involucre|inflorescences?)\b",bridge,re.I):
        return None,"subordinate_organ_context"
    left=max(txt.rfind(";",0,m.start()),txt.rfind(".",0,m.start()))+1
    ends=[x for x in (txt.find(";",m.end()),txt.find(".",m.end())) if x>=0]
    clause=txt[left:min(ends) if ends else len(txt)].strip()
    if re.search(r"\b(?:or|rarely|sometimes|occasionally|variable|cultivars?|hybrid|unlike|compared|not|never|bud|fruiting|male|female|staminate|pistillate|florets?)\b",clause,re.I):
        return None,"variation_or_comparison"
    return (FORMS[m["term"].lower()],clause),"pending_manual_review"

def extract(html,sp):
    q=BeautifulSoup(html,"html.parser")
    names=[val(t.get_text(" ",strip=True)) for t in q.find_all(["h1","h2","h3","h4"])]
    if sp not in names:return None,"identity_not_verified"
    # The actual Bishop species pages display an explicit accepted-name heading.
    if not any(x.casefold().strip(".")=="this name is accepted" for x in names):
        return None,"accepted_name_not_verified"
    txt=q.get_text("\n",strip=True)
    # Restrict to the delimited Description section, before other site content.
    a=re.search(r"(?im)^\s*Description\s*$",txt)
    if not a:return None,"no_description_section"
    end=re.search(r"(?im)^\s*(?:Historical Distribution|Images|Synonyms|Accepted Subtaxa|Uses and Culture|Natural History|Specimens|Occurrences|Bibliography)\s*$",txt[a.end():])
    chunk=txt[a.end():a.end()+end.start()] if end else txt[a.end():]
    start=re.search(r"(?im)^\s*Flowers\s*:\s*",chunk)
    if not start:return None,"no_flowers_section"
    rest=chunk[start.end():]
    stop=re.search(r"(?im)^\s*(?:Fruit|Ploidy|Habitat|Elevation Range|Seeds|Other|References|Notes)\s*:\s*",rest)
    if not stop:return None,"flower_section_boundary_not_verified"
    desc=val(rest[:stop.start()])
    if len(desc)<10 or len(desc)>18000:return None,"empty_or_ambiguous_flower_section"
    return desc,"ok"

def robots(session):
    rp=urllib.robotparser.RobotFileParser()
    try:
        x=session.get("https://www.plantsofhawaii.org/robots.txt",timeout=25)
        if x.status_code==200:rp.parse(x.text.splitlines())
        elif x.status_code==404:rp.allow_all=True
        else:return None
    except requests.RequestException:return None
    return rp

def index_html(page):
    # Catalogue cards: exact headings in the same small enclosing card as an observed /detail/ link.
    html=page.content();s=BeautifulSoup(html,"html.parser");d=defaultdict(set);urls=set()
    for a in s.find_all("a",href=True):
        u=urllib.parse.urljoin(page.url,a["href"])
        if not provider(u) or "/detail/" not in urllib.parse.urlsplit(u).path:continue
        urls.add(canonical(u))
        # Candidate labels are only the anchor text itself or exact heading in a compact parent.
        labels=[val(a.get_text(" ",strip=True))]
        for child in a.find_all(["h1","h2","h3","h4","h5","strong"]):labels.append(val(child.get_text(" ",strip=True)))
        cur=a.parent
        for _ in range(4):
            if cur is None:break
            uu={canonical(urllib.parse.urljoin(page.url,x["href"])) for x in cur.find_all("a",href=True) if "/detail/" in x["href"]}
            if len(uu)>1:break
            labels.extend(val(t.get_text(" ",strip=True)) for t in cur.find_all(["h1","h2","h3","h4","h5","strong","i","em"]))
            cur=cur.parent
        for name in labels:
            if re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",name):d[name].add(u)
    return d,urls

def selftest():
    assert form_candidate("Corolla creamy white, campanulate, 5-lobed.")[0][0]=="bell_campanulate"
    assert form_candidate("Corolla tube tubular.")[0] is None
    assert form_candidate("Flowers tubular or campanulate.")[0] is None
    test="<h1>Genus species</h1><h4>This name is accepted</h4><h1>Description</h1><p>Flowers: Corolla tubular.</p><p>Fruit: dry.</p>"
    assert extract(test,"Genus species")[0]=="Corolla tubular."
    assert extract(test,"Other species")[0] is None

def run(root,folder,polygons,out,private=None):
    selftest();ts,multi=targets(root,folder,polygons);assert len(ts)==49
    counts=Counter();states=Counter();packet=[];links=defaultdict(set)
    s=requests.Session();s.headers["User-Agent"]=UA
    rp=robots(s)
    rec=dict(status="bishop_form_review_only",target_cells=49,new_traits_promoted=0,
             new_roster_rows=0,new_native_labels=0,source=START,baseline_verified=True,
             catalogue_filter="unfiltered_public_index",catalogue_pages=0)
    if rp is None or not rp.can_fetch("IslandBResearch",START):
        counts["robots_unavailable_or_disallow"]=49
    else:
        seen=set();all_detail=set();limit=80;page=None
        with sync_playwright() as p:
            browser=p.chromium.launch(headless=True)
            ctx=browser.new_context(user_agent=UA);page=ctx.new_page()
            try:
                response=page.goto(START,wait_until="domcontentloaded",timeout=60000)
                rec["index_http"]=response.status if response else None
                # Use actual visible native-state checkboxes when available; do not issue private name queries.
                try:
                    n=page.get_by_label("Endemic",exact=True);i=page.get_by_label("Indigenous",exact=True)
                    if n.count()==1 and i.count()==1 and n.is_visible() and i.is_visible():
                        n.check(timeout=10000);i.check(timeout=10000)
                        btns=page.get_by_role("button",name="Search",exact=True)
                        visible=[btns.nth(j) for j in range(btns.count()) if btns.nth(j).is_visible()]
                        if len(visible)==1:
                            visible[0].click(timeout=12000)
                            try:page.wait_for_load_state("networkidle",timeout=10000)
                            except PWTimeout:pass
                            rec["catalogue_filter"]="native_filter_requested_not_used_as_origin_evidence"
                except Exception:
                    rec["catalogue_filter"]="public_index_filter_unverified"
                for j in range(limit):
                    d,urls=index_html(page)
                    # Repeated empty/identical result content ends traversal instead of guessing pages.
                    sig=hash_("|".join(sorted(urls)).encode())
                    if not urls or sig in seen:
                        rec["catalogue_stop"]="empty_or_repeated_page";break
                    seen.add(sig);all_detail|=urls
                    for sp,u in d.items():
                        if sp in ts:links[sp]|=u
                    rec["catalogue_pages"]=j+1
                    if set(links)>=ts:
                        rec["catalogue_stop"]="all_targets_indexed";break
                    # Only follow a link actually exposed by provider pagination.
                    soup=BeautifulSoup(page.content(),"html.parser")
                    nexts=[]
                    for a in soup.find_all("a",href=True):
                        label=val(a.get_text(" ",strip=True)).casefold()
                        rel=[str(x).casefold() for x in a.get("rel",[])]
                        aria=val(a.get("aria-label","")).casefold()
                        u=urllib.parse.urljoin(page.url,a["href"])
                        if provider(u) and ("next" in rel or aria in ("next","next page") or label in ("next","next »","next ›","›","»")) and urllib.parse.urlsplit(u).path=="/content":
                            nexts.append(u)
                    nexts=sorted(set(nexts))
                    if len(nexts)!=1:
                        rec["catalogue_stop"]="no_unambiguous_provider_next_link";break
                    u=nexts[0]
                    if not rp.can_fetch("IslandBResearch",u):
                        rec["catalogue_stop"]="robots_disallow_next";break
                    time.sleep(1.25)
                    rr=page.goto(u,wait_until="domcontentloaded",timeout=60000)
                    if rr is None or rr.status!=200:
                        rec["catalogue_stop"]="pagination_http_failure";break
                else:rec["catalogue_stop"]="bounded_page_limit"
            except Exception as e:rec["catalogue_stop"]=type(e).__name__
            finally:ctx.close();browser.close()
        rec["public_detail_links_seen"]=len(all_detail)
        rec["exact_catalogue_names"]=len(links)
        # Link aliases in www/non-www are same canonical public record.
        for sp in sorted(ts):
            if sp in multi:counts["existing_multistate_not_collapsed"]+=1;continue
            us=links.get(sp,set())
            if not us:counts["no_exact_catalogue_name"]+=1;continue
            if len({canonical(u) for u in us})!=1:counts["ambiguous_catalogue_link"]+=1;continue
            u=sorted(us)[0]
            if not rp.can_fetch("IslandBResearch",u):counts["robots_disallow_detail"]+=1;continue
            try:
                time.sleep(1.5);x=s.get(u,timeout=30,allow_redirects=True)
                if x.status_code!=200 or not provider(x.url):counts["detail_http_or_redirect_failure"]+=1;continue
                desc,why=extract(x.content,sp)
                if desc is None:counts[why]+=1;continue
                c,why=form_candidate(desc);counts[why]+=1
                if c:
                    state,clause=c;states[state]+=1
                    packet.append(dict(species=sp,trait="floral_form",value=state,source=x.url,page_sha256=hash_(x.content),source_excerpt=clause,status="pending_manual_review"))
            except requests.RequestException:counts["detail_network_error"]+=1
    assert sum(counts.values())==49
    rec.update(outcome_counts=dict(counts),candidate_form_counts=dict(states),review_candidates=len(packet),
               packet_sha256=hash_(json.dumps(packet,ensure_ascii=False,sort_keys=True).encode()),
               packet_saved_privately=False)
    if private:
        # Only explicit local offline path, never in GitHub Actions or an output/repository tree.
        if os.environ.get("GITHUB_ACTIONS")=="true":raise ValueError("private packet export prohibited in CI")
        dest=private.resolve()
        if dest.is_relative_to(Path.cwd().resolve()) or dest.is_relative_to(out.parent.resolve()):
            raise ValueError("choose a private path outside the repository and aggregate output")
        dest.parent.mkdir(parents=True,exist_ok=True)
        fd=os.open(dest,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o600)
        with os.fdopen(fd,"w",encoding="utf-8") as f:json.dump(packet,f,ensure_ascii=False,indent=2)
        rec["packet_saved_privately"]=True
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(rec,sort_keys=True,indent=2,allow_nan=False)+"\n")
    print("Bishop source acquisition audit complete; all candidates pending review")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","folder","polygons","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--private-review",type=Path)
    a=p.parse_args()
    try:run(a.root,a.folder,a.polygons,a.output,a.private_review)
    except Exception as e:raise SystemExit("Bishop acquisition stopped: "+type(e).__name__) from None
