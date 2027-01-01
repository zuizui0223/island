"""Download candidate OA full text; extract row-labelled experimental evidence for review.
No automatic trait assignment from text hits; archive evidence encrypted."""
import collections, concurrent.futures as cf, hashlib, json, pathlib as P, re, sys, time, threading
import requests
from lxml import etree as E
D=P.Path('audit');D.mkdir(exist_ok=True);R=P.Path('private_sources');R.mkdir(exist_ok=True)
a=json.loads(P.Path('config/db2_v9_pmc_targets.json').read_text()); assert len(a)==707
sh=int(sys.argv[1]); a=a[sh::8]
PAT=re.compile(r'\b(?:self[- ]?(?:compatib\w*|incompatib\w*|pollinat\w*|fertil\w*|steril\w*|ing)|autogam\w*|autonom\w*\s+(?:self\w*|pollinat\w*)|bag(?:ged|ging)|pollinator[- ]exclusion|hand[- ]pollinat\w*|cross[- ]pollinat\w*|geitonogam\w*|xenogam\w*|apomix\w*|fruit[- ]set|seed[- ]set)\b',re.I)
STRONG=re.compile(r'\b(?:self[- ]?(?:compatib\w*|incompatib\w*|pollinat\w*|fertil\w*|steril\w*)|autogam\w*|autonom\w*\s+(?:self\w*|pollinat\w*)|bag(?:ged|ging)|pollinator[- ]exclusion|hand[- ]pollinat\w*|geitonogam\w*|xenogam\w*|apomix\w*)\b',re.I)
def txt(e): return ' '.join(' '.join(e.itertext()).split())
lock=threading.Lock(); last=0
def fetch(x):
 global last
 p=x['pmcid']; out={'pmcid':p,'targets':x['targets'],'status':'unknown','paragraphs':[],'tables':[]}
 try:
  with lock:
   time.sleep(max(0,last+.35-time.monotonic()));last=time.monotonic()
  r=requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{p}/fullTextXML',timeout=(10,45),headers={'User-Agent':'Island research evidence extraction/1.0'});out['status']=r.status_code
  if r.status_code in (429,500,502,503,504):
   time.sleep(1.5)
   r=requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{p}/fullTextXML',timeout=(10,45),headers={'User-Agent':'Island research evidence extraction/1.0'});out['status']=r.status_code
  if r.status_code!=200:return out
  root=E.fromstring(r.content,parser=E.XMLParser(resolve_entities=False,no_network=True))
  out['sha256']=hashlib.sha256(r.content).hexdigest()
  title=' '.join(root.xpath('/*[local-name()="article"]/*[local-name()="front"]/*[local-name()="article-meta"]/*[local-name()="title-group"]/*[local-name()="article-title"]//text()'));out['title']=title[:500]
  out['doi']=' '.join(root.xpath('/*[local-name()="article"]/*[local-name()="front"]/*[local-name()="article-meta"]/*[local-name()="article-id"][@pub-id-type="doi"]/text()')[:1])
  def focal(t):
   return [n for n,aliases in x['targets'].items() if any(re.search(r'(?<!\w)'+re.escape(z)+r'(?!\w)',t,re.I) for z in aliases)]
  tf=focal(title)
  abstract=' '.join(root.xpath('/*[local-name()="article"]/*[local-name()="front"]/*[local-name()="article-meta"]/*[local-name()="abstract"]//text()'))
  af=focal(abstract); context=tf or af
  out['focal_title']=tf;out['focal_abstract']=af
  for e in root.xpath('//*[local-name()="body"]//*[local-name()="p"]'):
   t=txt(e)
   if not STRONG.search(t):continue
   names=focal(t)
   if not names and len(context)!=1:continue
   # If exact focal species appears only in title, retain paragraph for human attribution.
   out['paragraphs'].append({'section':next((txt(v) for v in e.xpath('ancestor::*[local-name()="sec"][1]/*[local-name()="title"]')),''),'targets':names or context,'exact_in_paragraph':bool(names),'text':t[:3000]})
  for e in root.xpath('/*[local-name()="article"]/*[local-name()="body"]//*[local-name()="table-wrap"]'):
   t=txt(e)
   if not STRONG.search(t):continue
   names=focal(t)
   if not names and len(context)!=1:continue
   rows=[[txt(c) for c in row.xpath('./*[local-name()="td" or local-name()="th"]')] for row in e.xpath('.//*[local-name()="tr"]')]
   out['tables'].append({'id':e.get('id'),'targets':names or context,'exact_in_table':bool(names),'caption':' '.join(txt(c) for c in e.xpath('./*[local-name()="caption" or local-name()="label"]'))[:3000],'rows':rows[:400],'footnotes':' '.join(txt(c) for c in e.xpath('./*[local-name()="table-wrap-foot"]'))[:3000]})
  return out
 except Exception as e:out['error']=str(e)[:300];return out
with cf.ThreadPoolExecutor(max_workers=5) as e: data=list(e.map(fetch,a))
(R/'fulltext.json').write_text(json.dumps(data,ensure_ascii=False))
s={'shard':sh,'requested':len(a),'xml_ok':sum(x['status']==200 and 'sha256' in x for x in data),'paragraph_hits':sum(len(x['paragraphs']) for x in data),'table_hits':sum(len(x['tables']) for x in data),'papers_evidence':sum(bool(x['paragraphs'] or x['tables']) for x in data),'statuses':dict(collections.Counter(map(lambda x:str(x['status']),data)))}
(D/'receipt.json').write_text(json.dumps(s,indent=2)); print(s)
