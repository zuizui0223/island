"""Acquire public source metadata/files, never map whole corolla length to tube depth."""
import requests, pathlib, re, json, hashlib, time, urllib.parse
from bs4 import BeautifulSoup
out=pathlib.Path('source_receipt');out.mkdir(exist_ok=True)
data=out/'files';data.mkdir(exist_ok=True)
urls=[
'https://www.dnr.state.mn.us/eco/mbs/plant-lists.html',
'https://www.dnr.state.mn.us/pollinator_resources_tables/index.html',
'https://files.dnr.state.mn.us/eco/mcbs/pollinators/pollination-guide-white-paper.pdf',
'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.wstqjq2pf',
'https://datadryad.org/api/v2/datasets/doi%3A10.7291%2FD1CQ4S',
'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.k6djh9wgp',
'https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.0k6djhbb8'
]
s=requests.Session();s.headers['User-Agent']='Island floral traits scholarly source audit/1.0'
receipt=[];seen=set()
def fetch(url,depth=0):
 if url in seen or len(seen)>90:return
 seen.add(url); row={'url':url,'depth':depth}
 try:
  r=s.get(url,timeout=(15,60));row.update(status=r.status_code,final_url=r.url,content_type=r.headers.get('Content-Type',''),bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest())
  if r.ok:
   name=f'{len(seen):03d}_{urllib.parse.urlparse(r.url).path.rsplit("/",1)[-1] or "page"}'
   name=re.sub(r'[^a-zA-Z0-9._-]','_',name)[:110]
   if len(r.content)<80_000_000:(data/name).write_bytes(r.content);row['file']=name
   if depth<2 and 'html' in row['content_type']:
    soup=BeautifulSoup(r.text,'html.parser')
    for a in soup.select('a[href]'):
     u=urllib.parse.urljoin(r.url,a['href']);t=(a.get_text(' ',strip=True)+' '+u).lower()
     if ('pollin' in t or 'mntaxa' in t or 'plant checklist' in t) and ('dnr.state.mn.us' in u or 'mndnr.gov' in u):
      if re.search(r'\.(xlsx?|csv|zip|pdf)(\?|$)',u,re.I) or ('pollination' in t and depth==0):fetch(u,depth+1)
   if depth<2 and 'json' in row['content_type']:
    j=r.json()
    for k,v in j.get('_links',{}).items():
     if k in ('stash:versions','stash:files','stash:version') and isinstance(v,dict) and v.get('href'):fetch(urllib.parse.urljoin(r.url,v['href']),depth+1)
    for v in j.get('_embedded',{}).get('stash:files',[]):
     for k,l in v.get('_links',{}).items():
      if 'download' in k and isinstance(l,dict) and l.get('href'):fetch(urllib.parse.urljoin(r.url,l['href']),depth+1)
 except Exception as e:row['error']=str(e)
 receipt.append(row);print(url,row.get('status'),row.get('bytes'),flush=True)
for url in urls:fetch(url)
(out/'manifest.json').write_text(json.dumps(receipt,indent=2))
