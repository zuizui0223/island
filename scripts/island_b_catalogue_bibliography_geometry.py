"""Public-only diagnosis of the failed numbered bibliography extraction.

Read the exact pinned PDF, not the biological roster. All reported number
positions are for the complete public bibliography, never protected target
numbers. No citation text is exported. Do not select entries by forcing a
1..649 sequence. Diagnose the geometric difference between real hanging
indent markers and numeric continuations first.
"""
import argparse, hashlib, json, re, sys
from pathlib import Path
from collections import Counter, defaultdict
import fitz
from island_b_catalogue_bibliography import PDF_SHA,FIRST_PAGE,LAST_PAGE,N,START,norm,is_header,physical_lines,ANCHORS,fold

def text_rows(page):
    rows=[]
    for b in page.get_text("rawdict")["blocks"]:
        for line in b.get("lines",[]):
            chars=[]
            for span in line["spans"]:
                for c in span.get("chars",[]):
                    chars.append((c["c"],*c["bbox"],span["font"],span["flags"],span["size"]))
            text="".join(c[0] for c in chars)
            if not norm(text) or is_header(norm(text)):continue
            x0,y0,x1,y1=line["bbox"]
            if y1<12 or y0>page.rect.height-12:continue
            # Only public layout metadata; no source text enters output.
            m=re.match(r"^\s*([1-9][0-9]{0,2})\.",text)
            marker=None
            if m and int(m[1])<=N:
                end=m.end()
                nonspace=[j for j in range(m.start(),end) if not chars[j][0].isspace()]
                first,last=chars[nonspace[0]],chars[nonspace[-1]]
                rest=text[end:].strip()
                marker=dict(number=int(m[1]),marker_x0=round(first[1],2),
                    marker_x1=round(last[3],2),marker_font=first[5],marker_flags=first[6],
                    marker_size=round(first[7],2),rest_shape=("empty" if not rest else
                    "letter" if rest[0].isalpha() else "digit" if rest[0].isdigit() else "punctuation"))
            rows.append(dict(column=int(x0>=page.rect.width/2),y=round(y0,2),x=round(x0,2),
                x1=round(x1,2),marker=marker))
    return sorted(rows,key=lambda r:(r["column"],r["y"],r["x"]))

def candidate_sequence(lines):
    seq=[]
    for pn,items in lines:
        for raw in items:
            m=START.fullmatch(norm(raw))
            if m and 1<=int(m[1])<=N:
                n=int(m[1])
                if seq or n==1:seq.append((pn,n))
    counts=Counter(n for _,n in seq)
    return dict(count=len(seq),distinct=len(counts),
        duplicates=[dict(number=n,occurrences=c,pages=[p for p,x in seq if x==n]) for n,c in sorted(counts.items()) if c>1],
        missing=[n for n in range(1,N+1) if n not in counts],
        first_discontinuities=[dict(previous=a[1],next=b[1],page=b[0]) for a,b in zip(seq,seq[1:]) if b[1]!=a[1]+1][:40],
        prefix=[n for _,n in seq[:12]],suffix=[n for _,n in seq[-12:]])

def run(pdf,out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!=PDF_SHA:raise ValueError("wrong source bytes")
    with fitz.open(pdf) as d:
        assert len(d)==1221
        # Inspect the same fixed pages. The raw line marker statistics are
        # independent of text parser output.
        panels=[];by_number=defaultdict(list)
        for pn in range(FIRST_PAGE,LAST_PAGE+1):
            page=d[pn-1];rows=text_rows(page)
            for col in (0,1):
                z=[r for r in rows if r["column"]==col]
                m=[dict(r["marker"],y=r["y"],line_x0=r["x"]) for r in z if r["marker"]]
                if not m:continue
                for row in m:
                    by_number[row["number"]].append(dict(row,page=pn,column=col))
                # 0.5-point bins show which number-marker edge is aligned.
                def hist(key):
                    return [dict(coordinate=k,count=v) for k,v in Counter(round(r[key]*2)/2 for r in m).most_common(12)]
                panels.append(dict(page=pn,column=col,page_width=page.rect.width,
                    numeric_start_candidates=len(m),number_x0_bins=hist("marker_x0"),number_x1_bins=hist("marker_x1"),
                    font_size_styles=[dict(font=k[0],flags=k[1],size=k[2],count=v) for k,v in Counter((r["marker_font"],r["marker_flags"],r["marker_size"]) for r in m).most_common(8)],
                    continuation_line_x0_bins=[dict(coordinate=k,count=v) for k,v in Counter(round(r["x"]*2)/2 for r in z if not r["marker"]).most_common(12)],
                    candidates=m))
        sequences={mode:candidate_sequence([(p,physical_lines(d[p-1],mode)) for p in range(FIRST_PAGE,LAST_PAGE+1)]) for mode in ("column_baselines","column_lines","native")}
        # Every raw marker duplicate and all nine public anchor positions,
        # with font and geometric details only, no authors/titles.
        result=dict(status="public_geometry_diagnostic_only",pdf_sha256=PDF_SHA,
            physical_pages=[FIRST_PAGE,LAST_PAGE],raw_distinct_numbers=len(by_number),
            raw_marker_count=sum(len(v) for v in by_number.values()),
            raw_duplicate_markers={str(n):v for n,v in sorted(by_number.items()) if len(v)>1},
            raw_missing_numbers=[n for n in range(1,N+1) if n not in by_number],
            public_anchor_geometry={str(n):by_number.get(n,[]) for n in ANCHORS},
            extraction_sequences=sequences,panels=panels,
            protected_pairs_used=False,source_text_exported=False,origin_labels_adopted=0)
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"raw_marker_count":result["raw_marker_count"],"raw_distinct_numbers":result["raw_distinct_numbers"],
        "mode_summary":{k:{z:v[z] for z in ("count","distinct","duplicates","missing","first_discontinuities")} for k,v in sequences.items()}},sort_keys=True))
    print("Public number-marker geometry diagnostic complete; no biological inputs or source text exported.")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--pdf",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();run(a.pdf,a.output)
