"""Targeted 1000-taxon audit: strict names + literature + targeted flora text.
No trait admission from a search hit alone; candidate text stays encrypted."""
import csv,hashlib,io,json,re,pathlib,sys,threading,time,zipfile,concurrent.futures as cf,urllib.parse,urllib.robotparser
import requests
from bs4 import BeautifulSoup
P=pathlib.Path; dest=P('audit'); dest.mkdir(exist_ok=True); raw=P('private_sources'); raw.mkdir(exist_ok=True)
names=P('config/db2_v8_priority_1000.txt').read_text().splitlines()
assert len(names)==len(set(names))==1000
assert hashlib.sha256(P('config/db2_v8_priority_1000.txt').read_bytes()).hexdigest()=='07943cdcf2a35077adbd5b38a3ecb2eecaeb8f95bae057f45ee1ea501e570e5d'
UA='Island trait reproducibility research audit/1.0'
locks={};next_time={}; lock=threading.Lock()
def get(url,params=None,timeout=30,delay=.25):
    host=urllib.parse.urlparse(url).netloc
    with lock:
        if host not in locks:locks[host]=threading.Lock()
        l=locks[host]
    with l:
        now=time.monotonic();time.sleep(max(0,next_time.get(host,0)-now));next_time[host]=time.monotonic()+delay
    return requests.get(url,params=params,timeout=(12,timeout),headers={'User-Agent':UA})
def canonical(t):return ' '.join(t.split()[:2]) if t else ''
def gbif(n):
    result={'name':n,'aliases':[n]}
    try:
        r=get('https://api.gbif.org/v1/species/match',{'name':n,'kingdom':'Plantae','strict':'true'});result['match_status']=r.status_code;r.raise_for_status();m=r.json()
        result['match']={k:m.get(k) for k in ['usageKey','acceptedUsageKey','canonicalName','matchType','confidence','rank','status','kingdom']}
        if m.get('matchType')!='EXACT' or m.get('confidence',0)!=100 or m.get('rank')!='SPECIES' or m.get('canonicalName')!=n:return result
        k=m.get('acceptedUsageKey',m.get('usageKey'))
        if not k:return result
        b=get(f'https://api.gbif.org/v1/species/{k}');b.raise_for_status();a=b.json()
        if a.get('taxonomicStatus')!='ACCEPTED' or a.get('rank')!='SPECIES' or a.get('kingdom')!='Plantae':return result
        result['accepted_key']=k;result['accepted_name']=a.get('canonicalName')
        result['aliases'].append(a.get('canonicalName',''))
        s=get(f'https://api.gbif.org/v1/species/{k}/synonyms',{'limit':100});result['synonym_status']=s.status_code;s.raise_for_status()
        # Species rank only; preserve all names as provenance, query at most 5 aliases.
        for x in s.json().get('results',[]):
            if x.get('rank')=='SPECIES' and x.get('taxonomicStatus') in ['SYNONYM','HOMOTYPIC_SYNONYM','HETEROTYPIC_SYNONYM'] and x.get('canonicalName'):
                result['aliases'].append(x['canonicalName'])
        result['aliases']=list(dict.fromkeys(x for x in result['aliases'] if re.fullmatch(r'[A-Z][A-Za-z-]+ [a-z-]+',x)))
    except Exception as e:result['error']=str(e)
    return result
KEY=r'(?:self[- ](?:incompatib\w*|compatib\w*|fertil\w*|steril\w*|pollinat\w*)|autonom\w*\s+(?:self\w*|autogam\w*)|spontaneous\s+self\w*|autogam\w*|bagged\s+flowers|bagging|pollinator exclusion|auto[- ]fertil\w*)'
def sentences(t):return re.split(r'(?<=[.!?])\s+(?=[A-Z])|\n+',t)
def evidence(t,aliases):
    return [s[:600] for s in sentences(t) if re.search(KEY,s,re.I) and any(re.search(r'\b'+re.escape(n)+r'\b',s,re.I) for n in aliases)][:12]
def literature(a):
    n=a['name'];aliases=a['aliases'][:5];out={'name':n,'aliases_queried':aliases,'hits':[]}
    try:
        q='('+' OR '.join('"'+x+'"' for x in aliases)+') AND ("self-compatible" OR "self-incompatible" OR "self-pollination" OR "autonomous selfing" OR "self-fertility" OR "breeding system" OR autogamy OR "pollinator exclusion")'
        r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',{'query':q,'format':'json','resultType':'core','pageSize':20});out['status']=r.status_code;r.raise_for_status();j=r.json();out['hit_count']=j.get('hitCount',0)
        for x in j.get('resultList',{}).get('result',[]):
            title=x.get('title','');ab=BeautifulSoup(x.get('abstractText','') or '', 'html.parser').get_text(' ',strip=True)
            ev=evidence(title+'. '+ab,aliases)
            # retain paper metadata even if the abstract gives no decisive sentence
            out['hits'].append({'title':title,'doi':x.get('doi'),'pmcid':x.get('pmcid'),'id':x.get('id'),'source':x.get('source'),'evidence':ev,'abstract':ab[:5000]})
    except Exception as e:out['error']=str(e)
    return out
def flora():
    target=set(names); counts={}; rows=[]
    try:
        u='https://zenodo.org/api/records/20027402/files/ro-crate.zip/content';path=P('/tmp/flora.zip')
        md=hashlib.md5()
        with requests.get(u,stream=True,timeout=(30,180),headers={'User-Agent':UA}) as rr:
            rr.raise_for_status()
            with path.open('wb') as f:
                for b in rr.iter_content(1<<20):f.write(b);md.update(b)
        assert md.hexdigest()=='e2b6abdf52669faf552654484cfa4fe9'
        with zipfile.ZipFile(path) as z:
            labels={r['file_path']:r['confidence'] for r in csv.DictReader(io.StringIO(z.read('ConfidenceLabel.tsv').decode('utf-8-sig')),delimiter='\t')}
            with zipfile.ZipFile(io.BytesIO(z.read('Flore_WebFileSpecies.zip'))) as f:
                for x in f.infolist():
                    if x.is_dir() or not x.filename.endswith('.txt'):continue
                    n=P(x.filename).stem.replace('_',' ');n=n[:1].upper()+n[1:]
                    if n not in target:continue
                    region=x.filename.split('/')[0];label=labels.get(x.filename,'unknown')
                    counts[region]=counts.get(region,0)+1
                    if 'Wikipedia' in region or label not in ['High','Medium'] or x.file_size>500000:continue
                    t=f.read(x).decode('utf-8',errors='replace');lines=[l.strip() for l in t.splitlines() if l.strip()]
                    if not lines:continue
                    # focal taxon must appear as leading treatment heading, not incidental mention.
                    headings=lines[:3]; valid=any(re.match(r'^(?:\d+\.\s*)?'+re.escape(n)+r'(?:\s|$)',l,re.I) for l in headings)
                    if not valid:continue
                    patt=KEY+r'|auto[- ]?incompatib\w*|auto[- ]?compatib\w*|autof[ée]cond\w*|autopollinis\w*|autopoliniza\w*|autofecunda\w*|autogam\w*|自家和合|自家不和合|自動自家受粉|自花授粉|自交不亲和|自交亲和|самоопыл\w*|самонесовмест\w*'
                    for s in sentences(t):
                        if re.search(patt,s,re.I):
                            rows.append({'name':n,'source':region,'path':x.filename,'label':label,'evidence':s[:850],'sha256':hashlib.sha256(f.read(x)).hexdigest(),'url':next((l for l in headings if l.startswith('http')),'https://doi.org/10.5281/zenodo.20027402')})
        return {'status':'ok','matched_region_files':counts,'candidate_rows':len(rows),'candidate_species':len({x['name'] for x in rows})},rows
    except Exception as e:return {'status':'error','error':str(e),'matched_region_files':counts},rows
if sys.argv[1]=='flora':
    stats,rows=flora();(raw/'flora_candidates.json').write_text(json.dumps(rows,ensure_ascii=False));summary=stats
else:
    shard=int(sys.argv[1]);sub=names[shard*100:(shard+1)*100];assert len(sub)==100
    with cf.ThreadPoolExecutor(max_workers=6) as e:
        tax=list(e.map(gbif,sub));lit=list(e.map(literature,tax))
    (raw/'tax.json').write_text(json.dumps(tax,ensure_ascii=False));(raw/'literature.json').write_text(json.dumps(lit,ensure_ascii=False))
    summary={'shard':shard,'targets':len(sub),'taxon_exact':sum('accepted_key' in t for t in tax),'synonym_queries':sum(len(x['aliases_queried'])>1 for x in lit),'literature_requests_ok':sum(x.get('status')==200 for x in lit),'literature_hit_species':sum(bool(x['hits']) for x in lit),'papers':sum(len(x['hits']) for x in lit),'candidate_evidence_species':sum(any(h['evidence'] for h in x['hits']) for x in lit)}
(dest/'receipt.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
