"""Full OA corpus evidence triage, not binary trait assignment.
Exact explicit labels and quantitative candidates are separate, owner encrypted."""
import collections as C, concurrent.futures as F, hashlib, html, json, pathlib, re, sys, xml.etree.ElementTree as ET
import pandas as pd, requests
from db2_pmc_s3_recovery import pmc_s3, assertions, txt, SPEC
P=pathlib.Path
ASSAY=re.compile(r"\b(?:bag(?:ged|ging)|pollinator exclusion|autonomous self(?:ing|[- ]pollination)|spontaneous autogamy|hand[- ]self(?:ed|ing|[- ]pollination)|self[- ]pollinated|self[- ]compatib\w*|self[- ]incompatib\w*|outcrossing rate|selfing rate|multilocus outcrossing)\b",re.I)
OUTCOME=re.compile(r"\b(?:fruit[- ]set|seed[- ]set|fruit(?:s)?|seed(?:s)?|outcrossing|selfing|compatib\w*|fertil\w*)\b",re.I)
NUM=re.compile(r"\d+(?:\.\d+)?\s*%|\b\d+(?:\.\d+)?\s*(?:out of|of)\s*\d+|\b(?:no|zero)\s+(?:fruits?|seeds?)\b",re.I)
def matches(t,names):
    return {names[m.group(1).casefold()] for m in SPEC.finditer(t) if m.group(1).casefold() in names}
def review(a,names):
    pmc=a["pmcid"]
    try:
        raw,route=pmc_s3(pmc)
        if raw is None:return route,[],[]
        root=ET.fromstring(raw);sha=hashlib.sha256(raw).hexdigest()
        title=" ".join(txt(t) for t in root.findall(".//article-title")[:1])
        title_hits=matches(title,names)
        out=[];strict=[]
        sections=[("abstract",txt(x)) for x in root.findall(".//abstract")]
        for sec in root.findall(".//body//sec"):
            t=sec.find("title");h=txt(t) if t is not None else sec.get("sec-type","")
            if re.search(r"result|finding|conclusion",h,re.I) and not re.search(r"method|discussion",h,re.I):
                sections.extend((h,txt(p)) for p in sec.findall("./p"))
                sections.extend((h+" table",txt(p)) for p in sec.findall("./table-wrap"))
        for h,t in sections:
            for n,trait,v,sentence in assertions(t,names):
                strict.append(dict(species=n,trait=trait,state=v,pmcid=pmc,doi=a.get("doi"),section=h,source_sha256=sha,evidence_sha256=hashlib.sha256(sentence.encode()).hexdigest(),excerpt=sentence[:500]))
            for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z])",t):
                if not(ASSAY.search(sent) and OUTCOME.search(sent) and NUM.search(sent)):continue
                hits=matches(sent,names)
                if len(hits)!=1 and not hits and len(title_hits)==1:hits=title_hits;binding="single_species_title_candidate"
                else:binding="exact_sentence_binomial"
                if len(hits)!=1:continue
                # Always a review candidate, even with title binding.
                out.append(dict(species=next(iter(hits)),pmcid=pmc,doi=a.get("doi"),section=h,binding=binding,source_sha256=sha,evidence_sha256=hashlib.sha256(sent.encode()).hexdigest(),excerpt=sent[:600],status="review_required_not_state"))
        return route,strict,out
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
