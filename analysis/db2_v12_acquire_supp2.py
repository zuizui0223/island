import requests,pathlib as P,json,hashlib,concurrent.futures as C,zipfile
R=P.Path('private_sources');R.mkdir(exist_ok=True);O=P.Path('audit');O.mkdir(exist_ok=True)
urls={
'qinghai_data':'https://ars.els-cdn.com/content/image/1-s2.0-S2468265923000513-mmc2.xlsx',
'qinghai_pmc_data':'https://pmc.ncbi.nlm.nih.gov/articles/PMC10435910/bin/mmc2.xlsx',
'mendeley_root':'https://data.mendeley.com/public-api/datasets/wpv6jx3yc4/files?folder_id=root&version=1',
'mendeley_metadata':'https://data.mendeley.com/public-api/datasets/wpv6jx3yc4',
'mendeley_zip':'https://data.mendeley.com/public-files/datasets/wpv6jx3yc4/files/download-all',
}
def get(item):
 k,u=item
 try:
  r=requests.get(u,timeout=(10,45)); b=r.content
  if r.ok:(R/(k+'.bin')).write_bytes(b)
  return k,dict(status=r.status_code,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),ct=r.headers.get('Content-Type'),zip=bool(r.ok and zipfile.is_zipfile(R/(k+'.bin'))))
 except Exception as e:return k,dict(error=str(e))
with C.ThreadPoolExecutor(max_workers=5) as e:a=dict(e.map(get,urls.items()))
(O/'receipt.json').write_text(json.dumps(a,indent=2))
