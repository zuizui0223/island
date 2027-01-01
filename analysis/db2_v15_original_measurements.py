"""Retrieve explicit floral measurements and their original data dictionaries; no private data."""
import requests,pathlib,json,hashlib,concurrent.futures
out=pathlib.Path('source_receipt');out.mkdir(exist_ok=True);f=out/'files';f.mkdir(exist_ok=True)
def fetch(name,url,md5=None):
 a={'name':name,'url':url}
 try:
  r=requests.get(url,timeout=(15,70),headers={'User-Agent':'Academic floral source audit/1.0'})
  h=hashlib.md5(r.content).hexdigest();a.update(status=r.status_code,bytes=len(r.content),md5=h,sha256=hashlib.sha256(r.content).hexdigest(),verified=(h==md5 if md5 else None))
  if r.ok and (not md5 or h==md5) and len(r.content)<80000000:(f/name).write_bytes(r.content)
 except Exception as e:a['error']=str(e)
 print(a,flush=True);return a
rows=[];tasks=[]
for name,aid in [('ishii',25303339),('pedicularis',3554112)]:
 n=name+'_meta.json';rows.append(fetch(n,f'https://api.figshare.com/v2/articles/{aid}'))
 if not (f/n).exists():continue
 x=json.loads((f/n).read_text())
 for v in x.get('files',[]):
  u=v.get('downloadUrl') or v.get('download_url');nm=pathlib.Path(v['name']).name
  if u:tasks.append((name+'_'+nm,u,v.get('computed_md5') or v.get('supplied_md5')))
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:rows+=list(ex.map(lambda t:fetch(*t),tasks))
(out/'manifest.json').write_text(json.dumps(rows,indent=2))
