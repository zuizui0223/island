import requests, pathlib as P, concurrent.futures as C, re, hashlib, json,time
from bs4 import BeautifulSoup
R=P.Path('private_sources');R.mkdir(exist_ok=True);O=P.Path('audit');O.mkdir(exist_ok=True)
base='https://gobotany.nativeplanttrust.org'
headers={'User-Agent':'Island floral trait academic research/1.0'}
n=set(json.loads(P.Path('config/db2_v12_public_priority_names.json').read_text()))
s=requests.get(base+'/sitemap.txt',headers=headers,timeout=30);s.raise_for_status()
urls={}
for u in s.text.splitlines():
 m=re.fullmatch(r'https?://gobotany.nativeplanttrust.org/species/([a-z-]+)/([a-z-]+)/?',u.strip())
 if m:
  name=m[1].capitalize()+' '+m[2]
  if name in n:urls[name]=u.strip()
def fetch(item):
 name,url=item
 try:
  r=requests.get(url,headers=headers,timeout=(10,25));time.sleep(.5)
  if not r.ok:return dict(species=name,status=r.status_code)
  soup=BeautifulSoup(r.content,'html.parser');h=soup.find('h1')
  if not h or not re.match(re.escape(name)+r'\b',h.get_text(' ',strip=True)):return dict(species=name,status=r.status_code,identity='mismatch')
  data={}
  for dt in soup.find_all('dt'):
   dd=dt.find_next_sibling('dd');label=dt.get_text(' ',strip=True)
   if not dd or label not in {'Flower symmetry','Perianth shape','Fusion of sepals and petals','Hypanthium','Nectar spur','Corolla morphology','Flower length','Cleistogamous flowers','Petal appearance','Petal number','Flower reproductive parts'}:continue
   data[label]=[x.get_text(' ',strip=True) for x in dd.find_all('li')] or [dd.get_text(' ',strip=True)]
  return dict(species=name,status=r.status_code,identity='exact',url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),fields=data)
 except Exception as e:return dict(species=name,error=str(e))
with C.ThreadPoolExecutor(max_workers=4) as ex:rows=list(ex.map(fetch,sorted(urls.items())))
(R/'gobotany.json').write_text(json.dumps(rows));(O/'receipt.json').write_text(json.dumps(dict(matched_sitemap=len(urls),exact=sum(r.get('identity')=='exact' for r in rows),queried=len(rows)),indent=2))
