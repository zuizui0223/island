"""Retrieve public A-Islands files only after exact licence check.
No private inputs, focal IDs, or biological joins."""
import hashlib,json,re,urllib.request,sys
from pathlib import Path
from urllib.parse import urlparse
out=Path(sys.argv[1]);out.mkdir()
def get(url):
 assert urlparse(url).scheme=='https' and urlparse(url).hostname=='zenodo.org'
 req=urllib.request.Request(url,headers={'User-Agent':'Island-B academic source audit/1.0','Accept':'*/*'})
 with urllib.request.urlopen(req,timeout=90) as f:return f.read(100_000_001)
def digest(b):return hashlib.sha256(b).hexdigest()
# DOI from original data paper. Concept DOI may resolve to a newer version.
url='https://zenodo.org/api/records/10775809'
try: raw=get(url)
except Exception:
 with urllib.request.urlopen('https://doi.org/10.5281/zenodo.10775809',timeout=90) as f:
  resolved=f.geturl()
 assert urlparse(resolved).hostname=='zenodo.org'
 rid=re.search(r'/records?/(\d+)',resolved).group(1)
 raw=get('https://zenodo.org/api/records/'+rid)
m=json.loads(raw); md=m['metadata'];lic=md.get('license',{})
lic=lic.get('id','') if isinstance(lic,dict) else lic
print('A_ISLANDS_RECORD',json.dumps({'id':m.get('id'),'doi':m.get('doi'),'conceptdoi':m.get('conceptdoi'),'title':md.get('title'),'version':md.get('version'),'license':lic,'files':[(f['key'],f['size']) for f in m.get('files',[])]}),flush=True)
assert 'a-islands' in md['title'].lower() or ('island' in md['title'].lower() and 'austral' in md['title'].lower())
assert lic.lower() in ('cc-by-4.0','cc0-1.0'), 'no verified compatible dataset licence'
assert m.get('files')
(out/'record.json').write_bytes(raw)
files=[]
for f in m['files']:
 name=f['key'];assert Path(name).name==name and f['size']<=100_000_000
 url=f['links'].get('self') or f['links'].get('download')
 b=get(url);assert len(b)==f['size']
 alg,h=f['checksum'].split(':',1);assert hashlib.new(alg,b).hexdigest()==h
 (out/name).write_bytes(b)
 files.append({'name':name,'bytes':len(b),'sha256':digest(b),'provider_checksum':f['checksum']})
receipt={'record_id':m['id'],'doi':m['doi'],'conceptdoi':m.get('conceptdoi'),'version':md.get('version'),'title':md['title'],'license':lic,'record_sha256':digest(raw),'files':files,'focal_keys_sent':False,'private_source_opened':False}
(out/'intake_receipt.json').write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
print('A_ISLANDS_INTAKE',json.dumps(receipt),flush=True)
