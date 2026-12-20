"""Acquire publicly archived paired effectiveness data; do not assume missing means zero."""
import urllib.request,urllib.error,hashlib,json,time,concurrent.futures
from pathlib import Path
P=Path('h4eff_public');P.mkdir(exist_ok=True)
FILES={
 'PageNicholson2021_SVE-visit-regression_data.csv':(['https://ndownloader.figshare.com/files/30155367','https://figshare.com/ndownloader/files/30155367','https://api.figshare.com/v2/file/download/30155367'],'dc493fa8966cd4fda26f692bdbda1038'),
 'PageNicholson2021_meta-data.docx':(['https://ndownloader.figshare.com/files/30332925'],'fa0f064c52945c9d084476a044a99e41'),
 'Ballantyne2015.csv':(['https://datadryad.org/api/v2/files/40730/download','https://datadryad.org/stash/downloads/file_stream/40730'],None),
 'Ballantyne2015_README.txt':(['https://datadryad.org/api/v2/files/40731/download','https://datadryad.org/stash/downloads/file_stream/40731'],None),
 'Gallagher2020_visits.xlsx':(['https://datadryad.org/api/v2/files/341732/download','https://datadryad.org/stash/downloads/file_stream/341732'],None),
 'Gallagher2020_effectiveness.xlsx':(['https://datadryad.org/api/v2/files/341734/download','https://datadryad.org/stash/downloads/file_stream/341734'],None),
 'Foldesi2020.csv':(['https://datadryad.org/api/v2/files/478779/download','https://datadryad.org/stash/downloads/file_stream/478779'],None)
}
def acquire(it):
 name,(urls,md5)=it;errors=[]
 for i,url in enumerate(urls):
  try:
   req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 research dataset retrieval'})
   with urllib.request.urlopen(req,timeout=90) as r:b=r.read()
   if md5 and hashlib.md5(b).hexdigest()!=md5:raise ValueError('MD5 mismatch')
   if b[:1000].lower().lstrip().startswith((b'<html',b'<!doctype',b'<?xml',b'{')):raise ValueError('unexpected response')
   if name.endswith(('.xlsx','.docx')) and not b.startswith(b'PK'):raise ValueError('not an office archive')
   if len(b)<100:raise ValueError('short response')
   (P/name).write_bytes(b)
   return dict(name=name,source=url,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),status='ok')
  except Exception as e:errors.append(str(e))
 return dict(name=name,status='failed',errors=errors)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=7) as e:r=list(e.map(acquire,FILES.items()))
 (P/'acquisition.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
