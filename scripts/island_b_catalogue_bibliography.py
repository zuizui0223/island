"""Parse the complete public catalogue bibliography, not protected target records.

2012 edition, printed xiii–xxv, physical 15–27. Verify source bytes and
numbering before returning an in-memory number-to-bibliography index.
Public CLI emits an aggregate receipt only. Do not upload source text.
"""
from __future__ import annotations
import argparse, hashlib, json, re, unicodedata
from pathlib import Path
from collections import Counter

PDF_SHA="14f844558530245bcfe67a3b1bde2bbc3f75820b1b60ccc0ee4d7e62d5ce042e"
FIRST_PAGE,LAST_PAGE=15,27
N=649
START=re.compile(r"^\s*([1-9][0-9]{0,2})\.\s*(.*)$")
HEADER=re.compile(r"^(?:[ivxlcdm]+\s*[•·]?\s*smithsonian contributions to botany|smithsonian contributions to botany\s*[•·]?\s*[ivxlcdm]+|number\s+98\s*[•·]?\s*[ivxlcdm]+|[ivxlcdm]+)$",re.I)
HEADING=re.compile(r"^References Cited in the Catalogue\s*$",re.I)

def norm(text):
    return " ".join(str(text).replace("\u00ad","").split())

def fold(text):
    return "".join(c for c in unicodedata.normalize("NFKD",str(text)).casefold() if not unicodedata.combining(c))

ANCHORS={1:("howard","1974","lesser antilles"),2:("adams","1972","jamaica"),
         3:("leon","1946","cuba"),4:("proctor","1984","cayman"),
         5:("barker","1930","haiti"),6:("liogier","1982","puerto rico"),
         36:("grisebach","1859","british west indian"),
         645:("collections","herbarium","london"),649:("archila","2011","sudamerlycaste")}

def is_header(s):
    # Remove common running header forms only, not reference content.
    compact=re.sub(r"\s+"," ",s.strip())
    if HEADER.fullmatch(compact) or HEADING.fullmatch(compact):
        return True
    squashed=re.sub(r"[\s•·]+","",fold(compact))
    return bool(re.fullmatch(r"(?:[ivxlcdm]*smithsoniancontributionstobotany[ivxlcdm]*|number98[ivxlcdm]+)",squashed))

def marker_margin(physical_page,column):
    # Authenticated geometry receipt (run 47247842602) independently
    # established every actual number starts at these alternating margins.
    return (54.0 if physical_page%2 else 36.0)+273.0*column

def physical_lines(page,mode,with_marker=False):
    physical_page=page.number+1
    def emit(col,x,text):
        if not with_marker:return text
        return (text,abs(x-marker_margin(physical_page,col))<=0.5)
    raw=[]
    for b in page.get_text("dict")["blocks"]:
        for ln in b.get("lines",[]):
            text=norm("".join(sp["text"] for sp in ln["spans"]))
            if not text or is_header(text):continue
            x0,y0,x1,y1=ln["bbox"]
            if y1<12 or y0>page.rect.height-12:continue
            raw.append((int(x0>=page.rect.width/2),y0,x0,text))
    if mode=="native":
        return [emit(r[0],r[2],r[3]) for r in raw]
    raw.sort(key=lambda r:(r[0],r[1],r[2]))
    if mode=="column_lines":
        return [emit(r[0],r[2],r[3]) for r in raw]
    # Split numbers and author text can occur in separate PDF blocks.
    # Group close baselines only within each column, then order by x.
    groups=[]
    for row in raw:
        if groups and row[0]==groups[-1][0][0] and abs(row[1]-groups[-1][0][1])<=1.6:
            groups[-1].append(row)
        else:groups.append([row])
    return [emit(g[0][0],min(r[2] for r in g),norm(" ".join(r[3] for r in sorted(g,key=lambda r:r[2])))) for g in groups]

def assemble(page_lines,expected_count=N,diagnostic=None):
    index={};seq=[];active=None;numeric_continuations=[]
    for pn,lines in page_lines:
        for raw in lines:
            # Fixtures may use plain strings; production always passes
            # a geometry-derived boundary indicator with the source text.
            text,at_margin=raw if isinstance(raw,tuple) else (raw,True)
            line=norm(text)
            if not line or is_header(line):continue
            candidate=START.fullmatch(line)
            if candidate and not at_margin and 1<=int(candidate[1])<=expected_count:
                numeric_continuations.append((pn,int(candidate[1])))
            m=candidate if at_margin else None
            if m:
                n=int(m[1])
                if not seq and n!=1:continue
                if n<1 or n>expected_count:
                    if active is not None:index[active]["parts"].append(line)
                    continue
                seq.append(n)
                if n in index:raise ValueError("duplicate bibliography number")
                active=n;index[n]={"page":pn,"parts":[m[2]]}
            elif active is not None:index[active]["parts"].append(line)
    if seq!=list(range(1,expected_count+1)):
        raise ValueError("bibliography numbering is not exactly consecutive")
    out={n:{"page":v["page"],"citation":norm(" ".join(v["parts"]))} for n,v in index.items()}
    if any(len(v["citation"])<10 for v in out.values()):raise ValueError("empty or truncated bibliography entry")
    if diagnostic is not None:diagnostic["numeric_continuations"]=numeric_continuations
    return out

def fixture():
    good=assemble([(15,["References Cited in the Catalogue","1. Howard bibliography","continued line","2.","Adams bibliography"]),(16,["NUMBER 98 • xiv","3. Leon bibliography"])],3)
    assert good[1]["citation"]=="Howard bibliography continued line"
    assert good[2]["citation"]=="Adams bibliography" and good[3]["page"]==16
    trace={}
    fixed=assemble([(15,[("1. Howard bibliography",True),("2. continuation citation",False),("2. Adams bibliography",True),("3. Leon bibliography",True)])],3,trace)
    assert fixed[1]["citation"].endswith("2. continuation citation")
    assert trace["numeric_continuations"]==[(15,2)]
    assert marker_margin(19,1)==327 and marker_margin(24,1)==309
    for lines in (["1. Howard bibliography","3. Leon bibliography"],["1. Howard bibliography","2. Adams bibliography","2. Duplicate bibliography","3. Leon bibliography"],["1. Howard bibliography","3. Leon bibliography","2. Adams bibliography"]):
        try:assemble([(15,lines)],3)
        except ValueError:pass
        else:raise AssertionError("invalid numbering accepted")

def extract_index(pdf):
    import fitz
    fixture()
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=PDF_SHA:raise ValueError("wrong catalogue bytes")
    with fitz.open(pdf) as d:
        if len(d)!=1221:raise ValueError("wrong page count")
        front=norm(d[FIRST_PAGE-1].get_text())
        if "references cited in the catalogue" not in front.casefold():
            raise ValueError("bibliography heading missing on physical page 15")
        successes={};diagnostics={}
        for mode in ("column_baselines","column_lines","native"):
            pages=[(p,physical_lines(d[p-1],mode,with_marker=True)) for p in range(FIRST_PAGE,LAST_PAGE+1)]
            try:
                trace={}
                idx=assemble(pages,diagnostic=trace)
                # The two known numeric continuations are retained in
                # citation text, never dropped or counted as new entries.
                if trace["numeric_continuations"]!=[(19,263),(24,231)]:
                    raise ValueError("numeric continuation geometry differs from authenticated diagnostic")
                def compact(t):return re.sub(r"[^a-z0-9]+","",fold(t))
                checks={str(n):all(compact(t) in compact(idx[n]["citation"]) for t in words) for n,words in ANCHORS.items()}
                diagnostics[mode]={"numbering_complete":True,"anchors":checks,"numeric_continuations_retained":len(trace["numeric_continuations"])}
                if all(checks.values()):successes[mode]=idx
            except ValueError as e:
                diagnostics[mode]={"numbering_complete":False,"reason":str(e)}
        if not successes:
            # The diagnostic is public-only; never print linked target identities.
            raise ValueError("no extraction mode passed full numbering and anchor checks: "+json.dumps(diagnostics,sort_keys=True))
        mode=next(iter(successes))
        idx=successes[mode]
        # Multiple complete modes may differ in continuation wrapping.
        # Require exact start pages and agreement on each citation's normalized
        # alphanumeric text before considering them interchangeable.
        def canonical(v):return re.sub(r"[^a-z0-9]+","",fold(v["citation"]))
        agreement={m:sum(idx[n]["page"]==z[n]["page"] and canonical(idx[n])==canonical(z[n]) for n in idx) for m,z in successes.items()}
        # Do not select an ambiguous conflicting full extraction for protected joins.
        if any(v!=N for v in agreement.values()):
            raise ValueError("complete extraction modes disagree: "+json.dumps(agreement,sort_keys=True))
        payload=json.dumps(idx,ensure_ascii=False,sort_keys=True,separators=(",",":")).encode()
        receipt=dict(status="public_bibliography_index_verified",pdf_sha256=PDF_SHA,
            printed_pages=["xiii","xxv"],physical_pages=[FIRST_PAGE,LAST_PAGE],
            reference_count=len(idx),unique_numbers=len(set(idx)),complete_consecutive_numbering=True,
            geometry_diagnostic_run=47247842602,numeric_continuations_retained=2,
            anchor_checks=diagnostics[mode]["anchors"],selected_mode=mode,mode_diagnostics=diagnostics,
            complete_mode_agreement=agreement,index_sha256=hashlib.sha256(payload).hexdigest(),
            entry_start_page_counts={str(k):v for k,v in sorted(Counter(x["page"] for x in idx.values()).items())},
            protected_pairs_used=False,bibliography_text_exported=False,primary_reference_content_read=False,new_origin_labels=0)
        return idx,receipt

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--pdf",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--test-only",action="store_true")
    a=p.parse_args()
    fixture()
    if a.test_only:print("Bibliography parser fixture checks passed");return
    if a.pdf is None or a.output is None:p.error("--pdf and --output required")
    _,receipt=extract_index(a.pdf)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print("Complete public bibliography numbering verified; no primary reference content or protected identities exported")

if __name__=="__main__":main()
