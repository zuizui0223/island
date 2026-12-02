"""Inspect only public example font/style and line geometry, not protected data."""
import fitz, argparse,hashlib,json,re
from pathlib import Path
from collections import Counter
EXAMPLES=("Hypericum nitidum","Hypericum perforatum","Barleria repens")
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
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--pdf",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args();run(a.pdf,a.output)
