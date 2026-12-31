"""Extract source-linked explicit species statements from previous Europe PMC queue.
Only fulltext abstract/results/conclusion statements, one matched binomial, explicit
past/present factual assertion. Provisional evidence, not automatic High/Medium.
"""
import collections as C,concurrent.futures as F,hashlib,json,pathlib,re,sys,time,xml.etree.ElementTree as ET
import requests,pandas as pd
P=pathlib.Path
PAT=[("self_incompatibility","SC",r"(?:was|is|were|are|proved to be|was found to be|were found to be)\s+(?:fully\s+|highly\s+)?self[- ]compatible\b"),
("self_incompatibility","SI",r"(?:was|is|were|are|proved to be|was found to be|were found to be)\s+(?:fully\s+|strictly\s+|strongly\s+)?self[- ]incompatible\b"),
("autonomous_selfing_capacity","autonomous",r"(?:was|is|were|are)\s+(?:capable of|able to undergo)\s+autonomous self[- ]pollination\b|(?:showed|exhibited|achieved)\s+(?:spontaneous|autonomous) self[- ]pollination\b"),
("autonomous_selfing_capacity","absent",r"(?:was|is|were|are)\s+(?:incapable of|unable to undergo)\s+autonomous self[- ]pollination\b|(?:did not|failed to)\s+(?:set|produce)\s+(?:any\s+)?(?:fruit|fruits|seed|seeds)\s+(?:under|after|following)\s+autonomous self[- ]pollination\b")]
BAN=re.compile(r"\b(?:if|whether|hypothesized|hypothesise|expected|predicted|potentially|probably|may|might|could|suggested|assumed|reported previously|previous studies|known to be|unlike|whereas|however|partially|mixed|variation|variable|not\s+self[- ]compatible|not\s+self[- ]incompatible)\b",re.I)
SPEC=re.compile(r"\b([A-Z][a-z][a-z-]+\s+[a-z][a-z-]+)\b")
def txt(node):return " ".join("".join(node.itertext()).split())
def assertions(text,names):
    out=[]
    for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z])",text):
        if len(sent)>1600 or BAN.search(sent):continue
        hits={names[m.group(1).casefold()] for m in SPEC.finditer(sent) if m.group(1).casefold() in names}
        if len(hits)!=1:continue
        n=next(iter(hits))
        for t,v,pat in PAT:
            # Limit subject-to-predicate span; reject lists and relative multi-clause statements.
            m=re.search(r"\b"+re.escape(n)+r"\b\s*(?:\([^)]{0,60}\)\s*)?(?:,?\s*(?:the species|the study species|plants|individuals)\s*)?(?:"+pat+r")",sent,re.I)
            if m:out.append((n,t,v,sent))
    return out
def pmc_s3(pmc):
    from urllib.parse import quote
    base="https://pmc-oa-opendata.s3.amazonaws.com/"
    r=requests.get(base,params={"list-type":"2","prefix":pmc},timeout=(8,15));r.raise_for_status()
    keys=[x.text for x in ET.fromstring(r.content).findall(".//{*}Contents/{*}Key") if x.text]
    keys=[k for k in keys if re.fullmatch(re.escape(pmc)+r"(?:\.\d+)?\.(?:nxml|xml)",k.rsplit("/",1)[-1],re.I)]
    if not keys:return None,"s3_no_article_xml"
    # OA bucket versioned object; choose latest available article XML.
    k=sorted(keys,key=lambda x:tuple(int(v) for v in re.findall(r"\d+",x)),reverse=True)[0]
    r=requests.get(base+quote(k,safe="/"),timeout=(8,25));r.raise_for_status()
    return r.content,"s3_retrieved"
def one(a,names):
    pmc=a.get("pmcid");doi=a.get("doi")
    if not pmc:return [],"no_pmc"
    try:
        raw,route=pmc_s3(pmc)
        if raw is None:return [],route
        root=ET.fromstring(raw);rawsha=hashlib.sha256(raw).hexdigest();sections=[]
        for ab in root.findall(".//abstract"):
            sections.append(("abstract",txt(ab)))
        for sec in root.findall(".//body//sec"):
            title=txt(sec.find("title")) if sec.find("title") is not None else ""
            typ=sec.get("sec-type","")
            if re.search(r"\b(results?|conclusions?|findings?)\b",title+" "+typ,re.I) and not re.search(r"method|discussion",title,re.I):
                sections += [(title or typ,txt(p)) for p in sec.findall("./p")]
        out=[]
        for section,text in sections:
            for n,t,v,sent in assertions(text,names):
                out.append(dict(species=n,trait=t,state=v,pmcid=pmc,doi=doi,section=section,source_sha256=rawsha,evidence=sent,evidence_sha256=hashlib.sha256(sent.encode()).hexdigest()))
        return out,route
    except (requests.RequestException,ET.ParseError) as e:return [],"failed:"+type(e).__name__+(":"+str(e.response.status_code) if isinstance(e,requests.HTTPError) and e.response is not None else "")
def main():
    out,work,queue=map(P,sys.argv[1:4]);allrows=json.loads((work/"source_sets.json").read_text())
    roster=pd.read_csv("data/v2/staging/traits/direct_llm_pilot/20260807_europe_pmc_reproduction_integrated/strict_species_axis_coverage.csv.gz",usecols=["accepted_species"],dtype=str)
    names={n.casefold():n for n in roster.accepted_species.unique()}
    papers=json.loads(queue.read_text())["records"]
    papers=[a for a in papers if a.get("pmcid")]
    # High-relevance titles first; still examine the entire PMC queue.
    papers.sort(key=lambda a:not bool(re.search(r"breeding system|mating system|self.compatib|self.incompatib|self.pollination|reproduct|pollination",a.get("title") or "",re.I)))
    seen=set();papers=[a for a in papers if not(a["pmcid"] in seen or seen.add(a["pmcid"]))]
    # Repair batch: prioritize relevant titles naming a species in the fixed roster.
    # Keep the queue size separately; never imply all articles were downloaded.
    import html
    total_queue=len(papers)
    def priority(a):
        title=html.unescape(a.get("title") or "")
        exact=any(m.group(1).casefold() in names for m in SPEC.finditer(title))
        relevant=bool(re.search(r"breeding system|mating system|self.compatib|self.incompatib|self.pollination|reproduct|pollination",title,re.I))
        return (not (exact and relevant),not exact,not relevant)
    papers.sort(key=priority)
    papers=papers[:120]
    evidence=[];status=C.Counter()
    with F.ThreadPoolExecutor(max_workers=8) as ex:
        for i,(ev,st) in enumerate(ex.map(lambda a:one(a,names),papers)):
            evidence.extend(ev);status[st]+=1
            if (i+1)%100==0:print("PMC",i+1,len(papers),"evidence",len(evidence),flush=True)
            time.sleep(.05)
    unique={(e["species"],e["trait"],e["state"],e["pmcid"],e["evidence_sha256"]):e for e in evidence}; evidence=list(unique.values())
    web=C.defaultdict(set)
    for e in evidence:web[(e["species"],e["trait"])].add(e["state"])
    manual=[]
    for path in sorted(P("results/db2_public_expansion_20261231").glob("reviewed_reproductive_trial*.json")):
        for e in json.loads(path.read_text())["records"]:
            assert e["species"].casefold() in names and e["doi"]
            manual.append(e)
    index={(a["species"],a["trait"]):a for a in allrows}
    for (n,t),v in web.items():
        a=index.setdefault((n,t),dict(species=n,trait=t,sets=[],sources=[]))
        a["sources"].append("new_PMC_explicit")
        for x in sorted(v):
            if [x] not in a["sets"]:a["sets"].append([x])
    for e in manual:
        n,t,v=e["species"],e["trait"],e["state"]
        a=index.setdefault((n,t),dict(species=n,trait=t,sets=[],sources=[]))
        a["sources"].append("reviewed DOI "+e["doi"])
        if [v] not in a["sets"]:a["sets"].append([v])
    merged=list(index.values())
    (work/"source_sets_web.json").write_text(json.dumps(merged))
    (work/"web_evidence.json").write_text(json.dumps({"automatic":evidence,"manual":manual}))
    states=[dict(accepted_species=a["species"],trait_name=a["trait"],canonical_signature="|".join(a["sets"][0]),resolved_for_primary=True) for a in merged if len(a["sets"])==1]
    (work/"states.json").write_text(json.dumps(states))
    result={"status":"provisional_explicit_source_statements","queue_pmc":total_queue,"attempted":len(papers),"manual_reviewed_records":len(manual),"retrieval":dict(status),"evidence_rows":len(evidence),"papers_with_evidence":len({e["pmcid"] for e in evidence}),"species":len({e["species"] for e in evidence}),"atomic_keys":len(web),"conflicts":sum(len(v)>1 for v in web.values()),"traits":dict(C.Counter(t for n,t in web))}
    (out/"web_extraction_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)
if __name__=="__main__":main()
