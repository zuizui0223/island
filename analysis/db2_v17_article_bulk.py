"""Article-first Europe PMC retrieval. One search per concept, not one search per plant.
Only OA articles and row-attributed exact roster names admitted to candidate ledger.
No automatic trait classification, no private owner inputs.
"""
import collections as C,concurrent.futures as F,csv,gzip,hashlib,json,pathlib as P,re,threading,time,requests
from lxml import etree as E
O=P.Path('db2_v17_articles');O.mkdir(exist_ok=True)
B='https://www.ebi.ac.uk/europepmc/webservices/rest'
ids=set(P.Path('config/db2_frozen_h1_islands.txt').read_text().splitlines());names=set()
with gzip.open('data/v2/staging/gbif/collected/island_species_occurrences.csv.gz','rt') as f:
 for r in csv.DictReader(f):
  if r['island_id'] in ids:names.add(r['species'])
assert len(ids)==4379 and len(names)>50000
old=set()
for p in P.Path('config').glob('db2*pmc*targets*.json'):
 try:
  for a in json.loads(p.read_text()):
   if isinstance(a,dict) and a.get('pmcid'):old.add(a['pmcid'])
 except (ValueError,TypeError):pass
QUERIES=[
 'OPEN_ACCESS:Y AND (TITLE_ABS:"self-incompatibility" OR TITLE_ABS:"self-compatibility" OR TITLE_ABS:"breeding system" OR TITLE_ABS:"autofertility" OR TITLE_ABS:"autonomous selfing") AND (TITLE_ABS:plant OR TITLE_ABS:flower OR TITLE_ABS:pollination OR TITLE_ABS:angiosperm)',
 'OPEN_ACCESS:Y AND (TITLE_ABS:"corolla tube" OR TITLE_ABS:"floral tube" OR TITLE_ABS:"flower tube" OR TITLE_ABS:"floral morphology") AND (TITLE_ABS:species OR TITLE_ABS:pollination OR TITLE_ABS:flower)',
]
HEAD=re.compile(r'breeding system|self[- ](?:compatib|incompatib|fertil|pollinat|steril)|autonomous|autogam|bagged|pollinator exclusion|corolla tube|floral tube|tube (?:depth|length)|(?:corolla|flower) (?:shape|symmetry)',re.I)
BINOM=re.compile(r'\b[A-Z][a-z]{2,}\s+[a-z][a-z-]{2,}\b')
def focal(s):return sorted({m.group() for m in BINOM.finditer(s)} & names)
def plain(e):return ' '.join(' '.join(e.itertext()).split())
def get(url,**kw):
 for trial in range(3):
  try:
   r=requests.get(url,timeout=(10,50),**kw)
   if r.status_code not in (429,500,502,503,504):return r
  except requests.RequestException:pass
  time.sleep(2**trial)
 return None
articles={};searches=[]
for q in QUERIES:
 cursor='*';hits=None;n=0
 while n<3500:
  r=get(B+'/search',params={'query':q,'format':'json','resultType':'core','pageSize':500,'cursorMark':cursor})
  if r is None or r.status_code!=200:raise RuntimeError('Europe PMC discovery failed')
  j=r.json();hits=j['hitCount'];results=j['resultList']['result'];n+=len(results)
  for a in results:
   p=a.get('pmcid')
   if p and p not in old:articles[p]=a
  new=j.get('nextCursorMark')
  if not results or not new or new==cursor:break
  cursor=new
 searches.append(dict(query=q,hits=hits,screened=n))
def score(a):
 s=(a.get('title') or '')+' '+(a.get('abstractText') or '')
 return (int(bool(re.search(r'\b(?:comparative|multiple species|across species|species of|congeners|meta-analysis|database|dataset|\d+ species)\b',s,re.I)))*5+min(len(focal(s)),5)*2+int(bool(HEAD.search(a.get('title',''))))*2)
targets=sorted(articles.values(),key=lambda a:(-score(a),a['pmcid']))[:1600]
lock=threading.Lock();last=0.
def scan(a):
 global last
 p=a['pmcid'];out={'pmcid':p,'doi':a.get('doi'),'title':a.get('title'),'status':'unavailable','tables':[],'paragraphs':[]}
 try:
  with lock:
   time.sleep(max(0,last+.40-time.monotonic()));last=time.monotonic()
  r=get(f'{B}/{p}/fullTextXML')
  if r is None:return out
  out['status']=r.status_code
  if r.status_code!=200:return out
  out['sha256']=hashlib.sha256(r.content).hexdigest()
  root=E.fromstring(r.content,parser=E.XMLParser(resolve_entities=False,no_network=True))
  for t in root.xpath('//*[local-name()="body"]//*[local-name()="table-wrap"]'):
   cap=' '.join(map(plain,t.xpath('./*[local-name()="caption" or local-name()="label" or local-name()="table-wrap-foot"]')))
   rows=[[plain(c) for c in r.xpath('./*[local-name()="td" or local-name()="th"]')] for r in t.xpath('.//*[local-name()="tr"]')]
   if not rows or not HEAD.search(cap+' '+' '.join(' '.join(r) for r in rows[:4])):continue
   # Row-level full binomial match; never copy a genus assignment to species.
   matches=[{'row_index':i,'names':focal(' '.join(r)),'cells':r} for i,r in enumerate(rows) if focal(' '.join(r))]
   if not matches:continue
   out['tables'].append(dict(id=t.get('id'),caption=cap,headers=rows[:4],matches=matches))
  for t in root.xpath('//*[local-name()="body"]//*[local-name()="p"]'):
   s=plain(t);f=focal(s)
   if f and HEAD.search(s):
    out['paragraphs'].append(dict(names=f,text=s[:3000],section=next((plain(v) for v in t.xpath('ancestor::*[local-name()="sec"][1]/*[local-name()="title"]')),'')))
 except Exception as e:out['error']=str(e)[:200]
 return out
stats=C.Counter();species=set()
with gzip.open(O/'candidates.jsonl.gz','wt',encoding='utf8') as w,F.ThreadPoolExecutor(max_workers=8) as e:
 for r in e.map(scan,targets):
  stats['status_'+str(r['status'])]+=1
  if r.get('sha256'):stats['xml_retrieved']+=1
  if r['paragraphs'] or r['tables']:
   stats['articles_with_hits']+=1;stats['tables']+=len(r['tables']);stats['paragraphs']+=len(r['paragraphs'])
   for t in r['tables']:
    for m in t['matches']:species.update(m['names']);stats['matched_rows']+=1
   for t in r['paragraphs']:species.update(t['names'])
   w.write(json.dumps(r,ensure_ascii=False)+'\n')
receipt=dict(searches=searches,excluded_prior_pmcids=len(old),unique_eligible=len(articles),requested=len(targets),roster_species=len(names),stats=dict(stats),candidate_species=len(species),policy='OA JATS XML; exact row/paragraph species, no trait encoding before source review')
(O/'summary.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
