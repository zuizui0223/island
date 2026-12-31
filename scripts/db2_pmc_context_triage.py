"""Full OA corpus evidence triage, not binary trait assignment.
Exact explicit labels and quantitative candidates are separate, owner encrypted."""
import collections as C, concurrent.futures as F, hashlib, html, json, pathlib, re, sys, xml.etree.ElementTree as ET
import pandas as pd, requests
from db2_pmc_s3_recovery import pmc_s3, assertions, txt, SPEC
P=pathlib.Path
ASSAY=re.compile(r"\b(?:bag(?:ged|ging|s)?|pollinator[- ]exclusion|pollinator[- ]excluded|exclos\w*|emasculat\w*|hand[- ]pollinat\w*|self[- ]pollinat\w*|cross[- ]pollinat\w*|autogam\w*|geitonogam\w*|xenogam\w*|self[- ]fertil\w*|autonomous self(?:ing|[- ]pollination)|spontaneous autogamy|hand[- ]self(?:ed|ing|[- ]pollination)|self[- ]pollinated|self[- ]compatib\w*|self[- ]incompatib\w*|outcrossing rate|selfing rate|multilocus outcrossing)\b",re.I)
OUTCOME=re.compile(r"\b(?:fruit[- ]set|seed[- ]set|fruit(?:s)?|seed(?:s)?|outcrossing|selfing|compatib\w*|fertil\w*)\b",re.I)
NUM=re.compile(r"\d+(?:\.\d+)?\s*%|\b\d+(?:\.\d+)?\b|\b\d+(?:\.\d+)?\s*(?:out of|of)\s*\d+|\b(?:no|zero)\s+(?:fruits?|seeds?)\b",re.I)
def matches(t,names):
    return {names[m.group(1).casefold()] for m in re.finditer(r"(?=\b([A-Z][a-z][a-z-]+\s+[a-z][a-z-]+)\b)",t) if m.group(1).casefold() in names}
def sections_of(root):
    """Inherit Results status through nested JATS sections, preserve tables and adjacent context."""
    for ab in root.findall(".//abstract"):
        yield "abstract",txt(ab)
    body=root.find(".//body")
    if body is None:return
    def walk(node,heading="",eligible=False):
        for ch in node:
            if ch.tag=="sec":
                title=ch.find("title")
                h=(txt(title) if title is not None else "")+" "+ch.get("sec-type","")
                yes=bool(re.search(r"result|finding|conclusion|reproductive|breeding system|mating system|pollination experiment|fruit.set|seed.set|self.compatib|self.incompatib",h,re.I))
                no=bool(re.search(r"method|introduction|background|discussion|reference|acknowledg",h,re.I))
                yield from walk(ch,(heading+" / "+h).strip(),(eligible or yes) and not no)
            elif ch.tag in ("p","table-wrap","fig") and (eligible or node is body):
                yield heading or "body",txt(ch)
    yield from walk(body)
def review(a,names):
    pmc=a["pmcid"]
    try:
        raw,route=pmc_s3(pmc)
        if raw is None:return route,[],[]
        root=ET.fromstring(raw);sha=hashlib.sha256(raw).hexdigest()
        title=" ".join(txt(t) for t in root.findall(".//article-title")[:1])
        title_hits=matches(title,names)
        out=[];strict=[]
        sections=list(sections_of(root))
        for h,t in sections:
            for n,trait,v,sentence in assertions(t,names):
                strict.append(dict(species=n,trait=trait,state=v,pmcid=pmc,doi=a.get("doi"),section=h,source_sha256=sha,evidence_sha256=hashlib.sha256(sentence.encode()).hexdigest(),excerpt=sentence[:500]))
            sentences=re.split(r"(?<=[.!?])\s+(?=[A-Z])",t)
            for i,sent in enumerate(sentences):
                if not (ASSAY.search(sent) or OUTCOME.search(sent)):continue
                context=" ".join(sentences[max(0,i-1):i+2])
                if not(ASSAY.search(context) and OUTCOME.search(context) and (NUM.search(context) or re.search(r"self.compatib|self.incompatib|no fruit|no seed|failed to|did not",context,re.I))):continue
                hits=matches(context,names)
                if not hits and len(title_hits)==1:hits=title_hits;binding="single_species_title_candidate"
                else:binding="exact_context_binomial"
                if len(hits)!=1:continue
                out.append(dict(species=next(iter(hits)),pmcid=pmc,doi=a.get("doi"),section=h,binding=binding,source_sha256=sha,evidence_sha256=hashlib.sha256(context.encode()).hexdigest(),excerpt=context[:2000],status="review_required_not_state"))
        out=list({r["evidence_sha256"]:r for r in out}.values())
        out.sort(key=lambda r:(not bool(ASSAY.search(r["excerpt"]) and OUTCOME.search(r["excerpt"]) and NUM.search(r["excerpt"])),r["section"]!="abstract"))
        return route,strict,out[:40]
    except (requests.RequestException,ET.ParseError) as e:
        return "failed:"+type(e).__name__+(":"+str(e.response.status_code) if isinstance(e,requests.HTTPError) and e.response is not None else ""),[],[]
def main():
    queue,out,work=map(P,sys.argv[1:4]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
    roster=pd.read_csv("data/v2/staging/traits/direct_llm_pilot/20260807_europe_pmc_reproduction_integrated/strict_species_axis_coverage.csv.gz",usecols=["accepted_species"],dtype=str)
    names={n.casefold():n for n in roster.accepted_species.unique()}
    by={a["pmcid"]:a for a in json.loads(queue.read_text())["records"] if a.get("pmcid")}
    status=C.Counter();strict=[];review_rows=[]
    with F.ThreadPoolExecutor(max_workers=8) as ex:
        for i,(st,s,c) in enumerate(ex.map(lambda a:review(a,names),by.values())):
            status[st]+=1;strict.extend(s);review_rows.extend(c)
            if (i+1)%100==0:print(i+1,len(by),len(strict),len(review_rows),flush=True)
    def unique(v):return list({(r["pmcid"],r["species"],r["evidence_sha256"],r.get("trait","")):r for r in v}.values())
    strict=unique(strict);review_rows=unique(review_rows)
    (work/"full_pmc_candidates.json").write_text(json.dumps({"strict":strict,"quantitative_review":review_rows}))
    receipt={"queue":len(by),"retrieval":dict(status),"strict_rows":len(strict),"strict_species":len({x["species"] for x in strict}),"review_rows":len(review_rows),"review_species":len({x["species"] for x in review_rows}),"review_papers":len({x["pmcid"] for x in review_rows}),"status":"quantitative_candidates_require_review_before_merge"}
    (out/"full_pmc_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n");print(receipt,flush=True)
if __name__=="__main__":main()
