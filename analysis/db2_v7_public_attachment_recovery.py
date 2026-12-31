"""Resolve stable public file links instead of repeating blocked dataset archive calls."""
import requests,pathlib,json,hashlib,concurrent.futures as cf
from bs4 import BeautifulSoup
P=pathlib.Path; out=P('audit');out.mkdir(exist_ok=True);raw=P('private_sources');raw.mkdir(exist_ok=True)
def fetch(name,url):
 try:
  r=requests.get(url,timeout=(15,45),headers={'User-Agent':'Island DB source audit/1.0'});b=r.content
  z={'url':r.url,'status':r.status_code,'bytes':len(b),'type':r.headers.get('Content-Type'),'sha256':hashlib.sha256(b).hexdigest()}
  if r.ok:(raw/name).write_bytes(b)
  return z
 except Exception as e:return {'url':url,'error':str(e)}
def oup():
 z={'page':fetch('lord.minimal.html','https://oup.silverchair-cdn.com/article-minimal/1800409')}
 p=raw/'lord.minimal.html'
 if p.exists():
  links=BeautifulSoup(p.read_bytes(),'html.parser').find_all('a',href=True)
  urls=list(dict.fromkeys(a['href'] for a in links if 'plv095' in a['href'].lower() and ('supp' in a['href'].lower() or '.xls' in a['href'].lower() or '.doc' in a['href'].lower())))
  z['attachments']=[fetch('lord_attachment_'+str(i),requests.compat.urljoin(z['page']['url'],u)) for i,u in enumerate(urls)]
 return z
def dryad(v):
 z={'list':fetch(v+'.files.json',f'https://datadryad.org/api/v2/versions/{v}/files')}
 p=raw/(v+'.files.json')
 if p.exists():
  try:
   j=json.loads(p.read_text());files=j.get('_embedded',{}).get('stash:files',[]);z['files']=[]
   for i,f in enumerate(files):
    if not any(f.get('path','').lower().endswith(x) for x in ('.csv','.txt','.xlsx','.xls','.tsv')):continue
    link=f.get('_links',{}).get('stash:download',{}).get('href')
    if not link:continue
    ident=f.get('_links',{}).get('self',{}).get('href','').split('/')[-1]
    # Public dataset download links only. Do not use credentials or bypass a login wall.
    q=fetch(v+'_'+str(i)+'_'+P(f['path']).name,requests.compat.urljoin('https://datadryad.org',link))
    z['files'].append({'path':f['path'],'id':ident,'download':q})
  except Exception as e:z['error']=str(e)
 return z
with cf.ThreadPoolExecutor(max_workers=6) as e:
 fs={'lord_oup':e.submit(oup),'nz_pdf':e.submit(fetch,'newstrom_robertson_2005.pdf','https://ref.coastalrestorationtrust.org.nz/site/assets/files/4992/progress_in_understanding_pollination_systems_in_new_zealand.pdf')}
 fs.update({v:e.submit(dryad,v) for v in ('16072','5786','7624')})
 audit={k:f.result() for k,f in fs.items()}
(out/'audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
