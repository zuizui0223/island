"""Conservative WFO headings, accepted-name attribution, no trait-label input."""
import collections, unicodedata,re
from segment import namehash,HEADING,AUTHOR,extract
def segments_wfo(text,known,mapping,ambiguous):
    text=unicodedata.normalize("NFKC",text).replace("\r\n","\n").replace("\r","\n")
    boundaries=[];active_genus=None
    for m in HEADING.finditer(text):
        g,e=m["genus"],m["epithet"]
        explicit=len(g.rstrip("."))>1
        full=g+" "+e if explicit else active_genus+" "+e if active_genus and active_genus[0]==g[0] else ""
        nh=namehash(full) if full else None
        tail=text[m.end():text.find("\n",m.end()) if "\n" in text[m.end():] else len(text)]
        strong=bool(m["num"] or AUTHOR.match(tail))
        syntax=bool(strong or not tail.strip() or re.match(r"^\s*[:.—]",tail))
        canonical=mapping.get(nh)
        # WFO ambiguity blocks attribution even if a literal Wang match exists.
        if nh and nh not in ambiguous and (nh in known or (canonical and syntax)):
            target=canonical or nh
            kind=("synonym" if target!=nh else "literal")+"_"+("full" if explicit else "abbreviated")
            boundaries.append((m.start(),m.end(),target,kind))
            if explicit:active_genus=g
        elif strong or nh in ambiguous or canonical:
            boundaries.append((m.start(),m.end(),None,"unresolved"))
            active_genus=None
    out=[];counts=collections.Counter()
    for i,(a,b,nh,kind) in enumerate(boundaries):
        counts[kind]+=1
        if nh is None:continue
        body=text[b:boundaries[i+1][0] if i+1<len(boundaries) else len(text)]
        if len(body)>4500:counts["oversize"]+=1;continue
        for trait,state in extract(body):out.append((nh,trait,state,kind))
    return sorted(set(out)),dict(counts)
def tests():
    a,b,c=map(namehash,["Rosa canina","Rosa vetusta","Rosa ambigua"])
    text="1. Rosa vetusta L.\nFlowers pink.\n2. Rosa ambigua L.\nFlowers yellow.\n3. Rosa canina L.\nFlowers white."
    rows,counts=segments_wfo(text,{a},{a:a,b:a},{c})
    assert (a,"flower_primary_color","red_pink","synonym_full") in rows
    assert (a,"flower_primary_color","white","literal_full") in rows
    assert not any(r[2]=="yellow_orange" for r in rows)
if __name__=="__main__":tests();print("Synonym and ambiguity tests passed")
