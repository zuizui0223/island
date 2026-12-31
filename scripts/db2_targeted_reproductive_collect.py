"""Targeted Europe PMC abstract evidence acquisition, no trait classification."""
import concurrent.futures as cf, hashlib,json,pathlib,re,sys,time
import requests
from bs4 import BeautifulSoup
P=pathlib.Path
target,receipt,work=map(P,sys.argv[1:]); receipt.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
names=target.read_text().splitlines();assert len(names)==len(set(names))==500
url='https://www.ebi.ac.uk/europepmc/webservices/rest/search'
terms=['self-compatible','self-incompatible','self compatibility','self incompatibility','self-pollination','autonomous selfing','autogamy','self-fertile','self-sterile','pollinator exclusion','bagged flowers','breeding system','mating system','apomixis','cleistogamy','outcrossing rate']
pattern=re.compile(r'self[- ](?:compatib|incompatib|pollinat|fertil|steril)|autonomous self|autogam|apomix|cleistogam|outcrossing rate|pollinator exclusion|bagged flower|breeding system|mating system',re.I)
def batch(names):
    q='('+' OR '.join('TITLE_ABS:"'+n+'"' for n in names)+') AND ('+' OR '.join('TITLE_ABS:"'+t+'"' for t in terms)+')'
    cursor='*';rows=[];err=None;hit=None
    for page in range(5):
        for attempt in range(3):
            try:
                r=requests.get(url,params=dict(query=q,format='json',resultType='core',pageSize=100,cursorMark=cursor),timeout=55);r.raise_for_status();j=r.json();break
            except Exception as e:
                err=str(e);time.sleep(1+attempt)
        else:return {'names':len(names),'error':err,'hits':hit,'retrieved':len(rows)},rows
        hit=j.get('hitCount',0); vals=j.get('resultList',{}).get('result',[]);rows.extend(vals)
        nxt=j.get('nextCursorMark')
        if not vals or not nxt or nxt==cursor or len(rows)>=hit:break
        cursor=nxt
    return {'names':len(names),'hits':hit,'retrieved':len(rows),'truncated':len(rows)<hit},rows
groups=[names[i:i+10] for i in range(0,len(names),10)]
with cf.ThreadPoolExecutor(max_workers=5) as pool:results=list(pool.map(batch,groups))
papers={};candidates=[]
def clean(x):return BeautifulSoup(str(x or ''),'html.parser').get_text(' ',strip=True)
for report,rows in results:
    for r in rows:
        id=r.get('source','')+':'+r.get('id','');papers[id]=r
for id,r in papers.items():
    title=clean(r.get('title'));ab=clean(r.get('abstractText'));txt=title+' '+ab
    if not pattern.search(txt):continue
    matches=[n for n in names if re.search(r'(?<![\w-])'+re.escape(n)+r'(?![\w-])',txt,re.I)]
    for n in matches:
        candidates.append(dict(species=n,title=title,abstract=ab,doi=r.get('doi'),pmcid=r.get('pmcid'),id=id,year=r.get('pubYear'),journal=r.get('journalTitle'),is_open_access=r.get('isOpenAccess')))
(work/'targeted_candidates.json').write_text(json.dumps(candidates,ensure_ascii=False))
report={'target_count':len(names),'batches':[x[0] for x in results],'unique_papers':len(papers),'candidate_species_papers':len(candidates),'candidate_species':len({x['species'] for x in candidates}),'candidate_papers':len({x['id'] for x in candidates}),'status':'literature candidates only; exact species and biological evidence require review','candidate_sha256':hashlib.sha256((work/'targeted_candidates.json').read_bytes()).hexdigest()}
(receipt/'targeted_census.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
