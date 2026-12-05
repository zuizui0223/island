"""Use only the official public DCSR interface and documented CSV export."""
import argparse,csv,hashlib,io,json,re,time
from pathlib import Path
from urllib.parse import urlparse,parse_qs
from playwright.sync_api import sync_playwright,TimeoutError as PWTimeout
PORTAL="https://www.dutchcaribbeanspecies.org/linnaeus_ng/app/views/search/nsr_search_extended.php"
PILOT=(("Aruba","Indigenous","227"),("Aruba","Introduced","228"),("Bonaire","Indigenous","230"),("Bonaire","Introduced","231"))
def digest(s):return hashlib.sha256(s).hexdigest()
def norm(s):return " ".join(s.split())
def export_one(browser,unit,state,opt):
    receipt=dict(public_unit=unit,status_filter=state,observed_option=opt,verified=False)
    ctx=browser.new_context(accept_downloads=True,user_agent="IslandBResearch/1.0 (public checklist export audit)")
    try:
        page=ctx.new_page()
        r=page.goto(PORTAL,wait_until="domcontentloaded",timeout=60000)
        receipt["initial_http"]=r.status if r else None
        sel=page.locator("#trait-21")
        sel.wait_for(state="attached",timeout=20000)
        receipt["select_initially_visible"]=sel.is_visible()
        if not sel.is_visible():
            # The previous layout audit showed the whole filter panel collapsed.
            for label in ("Filter search","Presence and distribution"):
                if sel.is_visible():break
                matches=page.get_by_text(label,exact=True)
                visible=[matches.nth(i) for i in range(matches.count()) if matches.nth(i).is_visible()]
                if len(visible)==1:
                    visible[0].click(timeout=10000)
                    page.wait_for_timeout(400)
        receipt["select_visible_after_opening"]=sel.is_visible()
        expected=state+" ("+("1" if state=="Indigenous" else "2")+") - "+unit
        actual=norm(sel.locator("option[value='"+opt+"']").inner_text())
        receipt["provider_label"]=actual
        if actual!=expected:receipt["reason"]="provider_option_changed";return receipt
        exp=page.get_by_role("link",name=re.compile("Export \\(as CSV\\)",re.I))
        oldhref=exp.get_attribute("href");oldurl=page.url
        # Select the actual exposed form option, letting the site's own event handler apply it.
        # Hidden custom-select widgets are not forced.
        if not sel.is_visible():
            receipt["reason"]="custom_select_requires_visible_ui";return receipt
        sel.select_option(value=opt,timeout=20000)
        try:page.wait_for_load_state("networkidle",timeout=15000)
        except PWTimeout:pass
        # Require a visible applied filter label outside the options and changed export state.
        # The selected option alone is insufficient evidence that the server filter applied.
        selected=False
        for _ in range(10):
            href=exp.get_attribute("href")
            body=page.locator("body").inner_text()
            visible=page.get_by_text(expected,exact=False)
            candidates=visible.evaluate_all("(xs)=>xs.filter(x=>!['OPTION','SELECT'].includes(x.tagName)&&x.getClientRects().length>0&&x.textContent.trim().length<150).length")
            selected=candidates>0
            changed=(href!=oldhref or page.url!=oldurl)
            if selected and changed:break
            time.sleep(1)
        receipt.update(applied_label_visible=selected,export_state_changed=changed)
        # Only record public parameter names, never session secrets.
        receipt["filter_parameter_names"]=sorted(parse_qs(urlparse(page.url).query).keys())
        receipt["export_parameter_names"]=sorted(parse_qs(urlparse(href or "").query).keys())
        receipt["selected_option_in_actual_url"]=any(opt in v for v in parse_qs(urlparse(page.url).query).values())
        receipt["selected_option_in_actual_export"]=any(opt in v for v in parse_qs(urlparse(href or "").query).values())
        if not (selected and changed):receipt["reason"]="applied_filter_not_verified";return receipt
        # Extract a result count only from an explicitly labeled results count.
        matches=re.findall(r"(?i)(?:search results|results found|number of results|total results)\s*[:(]?\s*([0-9][0-9, .]*)",body)
        ns={int(re.sub(r"[^0-9]","",m)) for m in matches if re.sub(r"[^0-9]","",m)}
        total=next(iter(ns)) if len(ns)==1 else None
        receipt["explicit_result_count"]=total
        if total is not None and total>5000:receipt["reason"]="provider_export_cap";return receipt
        with page.expect_download(timeout=60000) as info:exp.click(timeout=15000)
        dl=info.value;path=Path(dl.path());b=path.read_bytes()
        receipt.update(download_bytes=len(b),csv_sha256=digest(b))
        if len(b)>15_000_000:receipt["reason"]="bounded_file_cap";return receipt
        txt=None
        for enc in ("utf-8-sig","utf-16","cp1252"):
            try:
                q=b.decode(enc)
                if "\t" in q and "\x00" not in q:txt=q;receipt["encoding"]=enc;break
            except UnicodeError:pass
        if txt is None or txt.lstrip().lower().startswith(("<html","<!doctype")):receipt["reason"]="not_provider_tsv";return receipt
        rows=list(csv.reader(io.StringIO(txt),delimiter="\t"))
        if not rows or len(rows[0])!=3 or any(len(x)!=3 for x in rows[1:] if any(x)):
            receipt["reason"]="unexpected_csv_schema";return receipt
        header=[norm(x) for x in rows[0]];nr=sum(any(x) for x in rows[1:])
        receipt.update(header=header,data_rows=nr)
        # No completeness claim if result count is not explicit, or cap reached.
        if nr>=5000 or total is None or total!=nr:
            receipt["reason"]="download_received_completeness_unverified";return receipt
        receipt["verified"]=True;receipt["reason"]="official_filter_export_receipt_only"
        return receipt
    except Exception as e:
        receipt["reason"]=type(e).__name__;return receipt
    finally:ctx.close()
def main(out):
    with sync_playwright() as p:
        b=p.chromium.launch(headless=True)
        rs=[export_one(b,*x) for x in PILOT];b.close()
    result=dict(status="official_filter_export_pilot",slots=rs,no_protected_queries=True,
       no_status_promoted=True,verified_exports=sum(x["verified"] for x in rs))
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print("Official filtered-export audit complete; inspect verified count")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);main(p.parse_args().output)
