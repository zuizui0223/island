"""Retrieve published quantitative reproduction sources, without generating proxy traits."""
import hashlib, json, pathlib, re, shutil, sys, urllib.parse, zipfile
import requests
from bs4 import BeautifulSoup
out=pathlib.Path(sys.argv[1]); work=pathlib.Path(sys.argv[2])
out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
s=requests.Session();s.headers['User-Agent']='island-reproduction-source-audit/1.0 (academic reproducibility)'
audit={}
def take(key,url,filename, validator=None):
    entry={'url':url}
    audit.setdefault(key,[]).append(entry)
    try:
        r=s.get(url,timeout=40);r.raise_for_status()
        b=r.content
        if b.lstrip().startswith((b'<!DOCTYPE html',b'<html',b'<!doctype html')):raise ValueError('HTML instead of data')
        if validator and not validator(b):raise ValueError('unexpected file format')
        (work/filename).write_bytes(b)
        entry.update(status='retrieved',filename=filename,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        return True
    except Exception as e:entry.update(status='not_retrieved',error=str(e)[:400]);return False
def local(key,path):
    p=pathlib.Path(path)
    if p.is_file():
        b=p.read_bytes();(work/p.name).write_bytes(b)
        audit.setdefault(key,[]).append(dict(status='retrieved',filename=p.name,repository_path=path,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
    else:audit.setdefault(key,[]).append(dict(status='missing',repository_path=path))
local('goodwillie_2005','data/v2/external/traits/goodwillie_2005/mixed_mating_outcrossing_rate_database_normalized.csv')
take('rodger_2021','https://api.figshare.com/v2/file/download/28041726','S3_pc_publish.csv',lambda b:b.count(b',')>100)
take('razanajatovo_2016','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5095580/supplementaryFiles','razanajatovo_supp.zip',lambda b:b.startswith(b'PK'))
commit='e1f6dc237ae58234738ef4ae98d7a98e7ea37f5a'
try:
    url=f'https://api.github.com/repos/elenacicada/interesting_flowers/git/trees/{commit}?recursive=1'
    r=s.get(url,timeout=40);r.raise_for_status()
    hits=[x['path'] for x in r.json()['tree'] if x['type']=='blob' and re.search(r'(Input_Data_MS|Output_Data_MS|readme)',x['path'],re.I)]
    for i,p in enumerate(hits):
        take('meyer_2026',f'https://raw.githubusercontent.com/elenacicada/interesting_flowers/{commit}/'+urllib.parse.quote(p),f'meyer_{i}_'+pathlib.Path(p).name)
except Exception as e:audit.setdefault('meyer_2026',[]).append(dict(status='tree_failed',error=str(e)))
url='https://www.frontiersin.org/journals/ecology-and-evolution/articles/10.3389/fevo.2018.00038/full'
try:
    r=s.get(url,timeout=40);r.raise_for_status(); soup=BeautifulSoup(r.text,'html.parser')
    urls=set()
    for a in soup.find_all('a',href=True):
        href=a['href']; label=a.get_text(' ',strip=True)
        if re.search(r'(s00[5-9]|Data Sheet S1|supplementary.*\.(?:zip|xlsx|csv))',href+' '+label,re.I):
            u=urllib.parse.urljoin(url,href)
            if re.search(r'\.(zip|xlsx|csv|xls|txt)(?:\?|$)',u,re.I):urls.add(u)
    for u in re.findall(r'https?[^"\s<>]+?\.(?:zip|xlsx|csv|xls)(?=["\s<>])',r.text):
        if '00038' in u:urls.add(u.replace('&amp;','&'))
    audit['whitehead_discovery']={'urls':sorted(urls)}
    for i,u in enumerate(sorted(urls)):
        take('whitehead_2018',u,f'whitehead_{i}_'+pathlib.Path(urllib.parse.urlparse(u).path).name)
except Exception as e:audit['whitehead_discovery']={'error':str(e)}
# Published data page search (public API), only exact article title.
try:
    r=s.post('https://api.figshare.com/v2/articles/search',json={'search_for':'Plant Mating Systems Often Vary Widely Among Populations','limit':50},timeout=40);r.raise_for_status()
    for art in r.json():
        if 'plant mating systems often vary widely among populations' not in art['title'].lower():continue
        rr=s.get(f"https://api.figshare.com/v2/articles/{art['id']}",timeout=40);rr.raise_for_status()
        for f in rr.json().get('files',[]):
            if re.search(r'\.(zip|xlsx|csv|xls|txt)$',f['name'],re.I):take('whitehead_2018',f['downloadUrl'],f"whitehead_figshare_{f['id']}_"+pathlib.Path(f['name']).name)
except Exception as e:audit['whitehead_figshare_error']=str(e)
(out/'quantitative_source_receipt.json').write_text(json.dumps(audit,indent=2))
print(json.dumps(audit,indent=2))
