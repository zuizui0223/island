"""Inspect only public example font/style and line geometry, not protected data."""
import fitz, argparse,hashlib,json,re
from pathlib import Path
from collections import Counter
EXAMPLES=("Hypericum nitidum","Hypericum perforatum","Barleria repens")
def bibliography_layout(d):
    """Public-only discovery of bibliography layout, without protected target numbers.
    Numeric strings are candidates, not validated bibliography entries."""
    patterns={
        "dot":re.compile(r"^([1-9][0-9]{0,4})\.\s*([A-Za-zÀ-ž].*)$"),
        "right_paren":re.compile(r"^([1-9][0-9]{0,4})\)\s*([A-Za-zÀ-ž].*)$"),
        "square_brackets":re.compile(r"^\[([1-9][0-9]{0,4})\]\s*([A-Za-zÀ-ž].*)$"),
        "bare_space":re.compile(r"^([1-9][0-9]{0,4})\s+([A-Za-zÀ-ž].*)$"),
    }
    # Existing authenticated catalogue treatment pages end at physical 975.
    # Inspect every remaining public page; do not assume bibliography boundaries.
    heading=re.compile(r"^(?:references(?:\s+cited)?|literature cited|bibliography|index(?: to .*)?)\s*[:.]?$",re.I)
    headings=[];by_format={k:[] for k in patterns};pages={}
    for pn in range(975,len(d)):
        page=d[pn];mid=page.rect.width/2;lines=[]
        for b in page.get_text("dict")["blocks"]:
            for ln in b.get("lines",[]):
                spans=ln["spans"]
                t=" ".join("".join(x["text"] for x in spans).split())
                if not t:continue
                x0,y0,x1,y1=ln["bbox"]
                if heading.fullmatch(t):
                    headings.append(dict(pdf_page=pn+1,heading=t[:80],bbox=ln["bbox"]))
                if y0<30 or y1>page.rect.height-25:continue
                col=0 if x0<mid else 1
                lines.append((col,y0,x0,t,spans))
        lines.sort(key=lambda a:(a[0],a[1],a[2]))
        ct=Counter()
        for col,y,x,t,spans in lines:
            for mode,pat in patterns.items():
                m=pat.fullmatch(t)
                if m:
                    by_format[mode].append(dict(pdf_page=pn+1,column=col,number=int(m[1]),leading_font=spans[0]["font"],leading_flags=spans[0]["flags"],x=round(x,2),y=round(y,2)))
                    ct[mode]+=1
        if ct:pages[str(pn+1)]=dict(ct)
    summary={}
    for mode,rows in by_format.items():
        best=[];current=[]
        for row in rows:
            if current and row["number"]!=current[-1]["number"]+1:
                if len(current)>len(best):best=current
                current=[]
            current.append(row)
        if len(current)>len(best):best=current
        summary[mode]=dict(candidate_lines=len(rows),distinct_numbers=len({r["number"] for r in rows}),
            longest_consecutive_run=len(best),consecutive_run_start=best[0] if best else None,
            consecutive_run_end=best[-1] if best else None,first_public_layout_rows=rows[:8],
            leading_styles=[dict(font=k[0],flags=k[1],count=v) for k,v in Counter((r["leading_font"],r["leading_flags"]) for r in rows).most_common(8)])
    return dict(scanned_physical_pages=[976,len(d)],public_section_headings=headings,formats=summary,page_counts=pages,
        status="layout_candidates_only_not_bibliography_identity",protected_pairs_used=False,
        primary_sources_read=False,origin_labels_adopted=0)

def run(pdf,out):
    d=fitz.open(pdf);examples={k:[] for k in EXAMPLES};fonts=Counter();text_pages=0;chars=0
    for pn,p in enumerate(d):
        if pn<20 or pn>=1000:continue
        dd=p.get_text("dict");n=0
        for b in dd["blocks"]:
            for ln in b.get("lines",[]):
                spans=ln["spans"];s=" ".join("".join(x["text"] for x in spans).split());n+=len(s)
                for x in spans:fonts[(x["font"],x["flags"])]+=1
                for key in EXAMPLES:
                    if key.casefold() not in s.casefold():continue
                    rec=dict(pdf_page=pn+1,page_width=p.rect.width,line_bbox=ln["bbox"],span_styles=[dict(font=x["font"],flags=x["flags"],chars=len(x["text"]),starts_full_public_name=x["text"].strip().startswith(key),contains_public_name=key in x["text"],starts_public_genus=x["text"].strip().startswith(key.split()[0]),starts_public_epithet=x["text"].strip().startswith(key.split()[1])) for x in spans])
                    # inspect the immediately following physical line(s), with only field flags, no text
                    rec["line_starts_exact_public_name"]=s.startswith(key)
                    examples[key].append(rec)
        if n:text_pages+=1;chars+=n
    result=dict(status="public_font_layout_diagnosis",pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),page_count=len(d),text_pages=text_pages,total_extracted_characters=chars,
        font_styles=[dict(font=k[0],flags=k[1],count=v) for k,v in fonts.most_common(30)],public_examples=examples)
    assert len(d)==1221 and result["pdf_sha256"]=="14f844558530245bcfe67a3b1bde2bbc3f75820b1b60ccc0ee4d7e62d5ce042e"
    result["bibliography_layout"]=bibliography_layout(d)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--pdf",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args();run(a.pdf,a.output)
