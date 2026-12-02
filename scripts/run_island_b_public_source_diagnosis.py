"""Diagnose actual public source layouts; never read protected source or submit target names."""
import argparse,hashlib,json,re,urllib.parse,requests
from pathlib import Path
from bs4 import BeautifulSoup
from playwright.sync_api import sync_playwright,TimeoutError as PWTimeout
SMITH="https://naturalhistory2.si.edu/botany/hawaiianflora/allthelist2.htm"
BISH="https://www.plantsofhawaii.org/content?page=1"
DCSR="https://www.dutchcaribbeanspecies.org/linnaeus_ng/app/views/search/nsr_search_extended.php"
UA="IslandBResearch/1.0 (bounded public source structure audit)"
def norm(x):return " ".join(str(x).split())
def get(s,u):
    try:
        r=s.get(u,timeout=25);return r,dict(http=r.status_code,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest(),host=urllib.parse.urlparse(r.url).netloc)
    except requests.RequestException as e:return None,dict(error_type=type(e).__name__)
def shortpath(u):
    p=urllib.parse.urlparse(u);return p.path
def schema(soup):
    return dict(forms=[dict(method=x.get("method"),action_path=shortpath(x.get("action","")),inputs=[dict(tag=t.name,id=t.get("id"),name=t.get("name"),type=t.get("type")) for t in x.find_all(["input","select","button"])][:60]) for x in soup.find_all("form")][:10],
        external_script_paths=[shortpath(x["src"]) for x in soup.find_all("script",src=True)][:80],
        detail_link_count=sum("/detail/" in x.get("href","") for x in soup.find_all("a",href=True)),
        index_title=norm(soup.title.get_text(" ",strip=True)) if soup.title else None)
def smith(s):
    r,m=get(s,SMITH)
    if r is None or r.status_code!=200:return dict(index=m)
    soup=BeautifulSoup(r.content,"html.parser")
    out={"index":m,"examples":[]}
    # Public index examples chosen independently of the protected target cohort.
    for name in ("Ilex anomala","Scaevola coriacea"):
        links={urllib.parse.urljoin(SMITH,a["href"]) for a in soup.find_all("a",href=True) if norm(a.get_text(" ",strip=True))==name}
        if len(links)!=1:out["examples"].append({"public_example":name,"index_matches":len(links)});continue
        rr,d=get(s,next(iter(links)))
        x=dict(public_example=name,receipt=d)
        if rr is not None and rr.status_code==200:
            q=BeautifulSoup(rr.content,"html.parser")
            txt=norm(q.get_text(" ",strip=True))
            # Structural matches only. Do not copy descriptions.
            x.update(title=norm(q.title.get_text(" ",strip=True)) if q.title else None,
                visible_characters=len(txt),exact_name_in_visible_text=name.casefold() in txt.casefold(),
                error_signatures=[t for t in ("error occurred","access denied","captcha","request blocked","service unavailable","not found") if t in txt.casefold()],
                name_elements=[dict(tag=t.name,parent=t.parent.name if t.parent else None,exact=norm(t.get_text(" ",strip=True))==name) for t in q.find_all(["b","strong","i","em","font","h1","h2","h3","td","span","p"]) if norm(t.get_text(" ",strip=True))==name or (norm(t.get_text(" ",strip=True)).startswith(name+" ") and len(norm(t.get_text(" ",strip=True)))<=120)][:25],
                labeled_description_count=sum(norm(t.get_text(" ",strip=True)).casefold().rstrip(":") in ("description","flowers","flower description","morphology") for t in q.find_all(["b","strong","font","h1","h2","h3","h4","td","th","span","p"])),
                morphology_terms_in_visible_text=bool(re.search(r"\b(corollas?|perianths?|petals?|flowers?)\b",txt,re.I)),
                description_link_paths=[shortpath(urllib.parse.urljoin(rr.url,a["href"])) for a in q.find_all("a",href=True) if re.search(r"description|morphology|flower",a.get_text(" ",strip=True),re.I)][:12])
        out["examples"].append(x)
    return out
def browser_structure(b,url,kind):
    ctx=b.new_context(user_agent=UA)
    try:
        page=ctx.new_page();resp=page.goto(url,timeout=60000,wait_until="domcontentloaded")
        try:page.wait_for_load_state("networkidle",timeout=10000)
        except PWTimeout:pass
        info=dict(http=resp.status if resp else None,frames=[])
        for f in page.frames:
            details=f.evaluate("""kind=>{
              const attrs=e=>({tag:e.tagName,id:e.id||null,name:e.getAttribute('name'),type:e.getAttribute('type'),class:typeof e.className==='string'?e.className:null,visible:!!e.getClientRects().length,role:e.getAttribute('role'),ariaLabel:e.getAttribute('aria-label')});
              let sel=document.querySelector('#trait-21');
              let near=sel&&sel.parentElement?Array.from(sel.parentElement.children).map(attrs):[];
              let found=sel?{...attrs(sel),options:Array.from(sel.options).filter(o=>/^(Indigenous|Introduced)/.test(o.textContent.trim())).length,near}:null;
              let controls=Array.from(document.querySelectorAll('button,input,select,[role=combobox],[role=listbox]')).map(attrs).slice(0,100);
              let links=Array.from(document.querySelectorAll('a[href]')).filter(a=>/export.*csv/i.test(a.textContent)||/\\/detail\\//.test(a.getAttribute('href'))).map(a=>({kind:/\\/detail\\//.test(a.getAttribute('href'))?'detail':'export',path:new URL(a.href,location.href).pathname,visible:!!a.getClientRects().length}));
              return {select:found,controls,detailLinks:links.filter(a=>a.kind==='detail').length,exportControls:links.filter(a=>a.kind==='export').slice(0,4),bodyChars:document.body?.innerText?.length||0,forms:document.forms.length}
            }""",kind)
            info["frames"].append(dict(path=shortpath(f.url),**details))
        return info
    except Exception as e:return {"error":type(e).__name__}
    finally:ctx.close()
def main(out):
    s=requests.Session();s.headers["User-Agent"]=UA
    sm=smith(s);br,bm=get(s,BISH);dr,dm=get(s,DCSR)
    x=dict(status="public_source_diagnosis",smithsonian=sm,bishop_html=bm,dcsr_html=dm)
    if br is not None and br.status_code==200:x["bishop_schema"]=schema(BeautifulSoup(br.content,"html.parser"))
    if dr is not None and dr.status_code==200:
        soup=BeautifulSoup(dr.content,"html.parser");x["dcsr_schema"]=schema(soup)
        sel=soup.select_one("#trait-21")
        if sel:
            x["dcsr_select"]=dict(attributes={k:v for k,v in sel.attrs.items() if k in ("id","name","class","onchange","style")},
                 parent_tag=sel.parent.name,parent_class=sel.parent.get("class"),sibling_tags=[dict(tag=t.name,id=t.get("id"),class_=t.get("class")) for t in sel.parent.find_all(recursive=False)][:15])
    with sync_playwright() as p:
        b=p.chromium.launch(headless=True);x["dcsr_browser"]=browser_structure(b,DCSR,"dcsr");x["bishop_browser"]=browser_structure(b,BISH,"bishop");b.close()
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(x,ensure_ascii=False,indent=2,sort_keys=True)+"\n")
    print("Public source layout receipt only; no private inputs")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);main(p.parse_args().output)
