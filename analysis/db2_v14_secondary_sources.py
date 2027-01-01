"""Public manuscript supplements, verified hashes, no private flora uploaded."""
import requests,pathlib,json,hashlib,urllib.parse,concurrent.futures
out=pathlib.Path('source_receipt');out.mkdir(exist_ok=True);files=out/'files';files.mkdir(exist_ok=True)
rows=[]
tasks=[
('dryad_silene_readme','https://datadryad.org/api/v2/files/1628855/download','c6b304c290fd768fb36f8e796a14533361ff88ae8431b6eb4ef82f5d4a08dc40'),
('dryad_silene.csv','https://datadryad.org/api/v2/files/1628856/download','fa955337e3b4d85cab471677be93817568adbe82595fd7e5164402e82d10d42b'),
('dryad_garden.csv','https://datadryad.org/api/v2/files/2393702/download','5a189a1dd78f9285cbf4fb06b8d4c2a939201c18e1d297b8e2b736c95296d8d2'),
('dryad_garden_readme','https://datadryad.org/api/v2/files/2393706/download','0624d690c24965f1f3ba4c908760a882066fe79acf0d81c2ad48baaef81efebf'),
('keasar_meta.json','https://zenodo.org/api/records/17157828',None),
('keasar_wiley.csv','https://bsapubs.onlinelibrary.wiley.com/doi/suppl/10.1002/ajb2.70125/supinfo/ajb270125-sup-0001-Appendix-S1-Flower-traits1.csv',None),
('pedicularis_meta.json','https://api.figshare.com/v2/articles/3554112',None),
('flores_7084355.json','https://zenodo.org/api/records/7084355',None),
('flores_6963646.json','https://zenodo.org/api/records/6963646',None)]
def fetch(task):
 n,u,sha=task;r={'name':n,'url':u}
 try:
  x=requests.get(u,headers={'User-Agent':'Scholarly trait data retrieval/1.0'},timeout=(15,65));h=hashlib.sha256(x.content).hexdigest();r.update(status=x.status_code,size=len(x.content),sha256=h,verified=(sha==h if sha else None),type=x.headers.get('Content-Type'),final_url=x.url)
  if x.ok and (not sha or sha==h) and len(x.content)<80000000:(files/n).write_bytes(x.content)
 except Exception as e:r['error']=str(e)
 print(n,r.get('status'),r.get('size'),flush=True);return r
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:rows=list(ex.map(fetch,tasks))
more=[]
for n in ['keasar_meta.json','flores_7084355.json','flores_6963646.json','pedicularis_meta.json']:
 f=files/n
 if not f.exists():continue
 try:
  a=json.loads(f.read_text())
  for item in a.get('files',[]):
   name=item.get('key') or item.get('name');u=item.get('downloadUrl') or item.get('links',{}).get('self')
   if name and u and item.get('size',0)<80000000:
    more.append((n.split('.')[0]+'_'+pathlib.Path(name).name,u,None))
 except Exception:pass
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:rows+=list(ex.map(fetch,more))
(out/'manifest.json').write_text(json.dumps(rows,indent=2))
