import requests,pathlib as P,json,hashlib
R=P.Path('private_sources');R.mkdir(exist_ok=True);O=P.Path('audit');O.mkdir(exist_ok=True);a={}
for u in ['https://data.mendeley.com/public-api/datasets/wpv6jx3yc4/files?version=1','https://api.mendeley.com/datasets/wpv6jx3yc4/versions/1']:
 try:
  r=requests.get(u,timeout=30);a[u]=dict(status=r.status_code,bytes=len(r.content))
  if not r.ok:continue
  j=r.json();(R/'metadata.json').write_text(json.dumps(j))
  if isinstance(j,dict):j=j.get('files',[])
  for f in j:
   url=f.get('content_details',{}).get('download_url') or f.get('download_url')
   if not url:continue
   name=P.Path(f.get('filename',f.get('name',f.get('id','data')))).name
   q=requests.get(url,timeout=45);a[name]=dict(status=q.status_code,bytes=len(q.content),sha256=hashlib.sha256(q.content).hexdigest())
   if q.ok:(R/name).write_bytes(q.content)
  if len(list(R.iterdir()))>1:break
 except Exception as e:a[u]={'error':str(e)}
(O/'receipt.json').write_text(json.dumps(a,indent=2))
