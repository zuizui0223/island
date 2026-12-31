"""Acquire openly published floral trait records only (not restricted occurrence data)."""
import requests,pathlib as P,sys,json,hashlib
out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
rec={'doi':'10.5281/zenodo.17428714','files':[]}
try:
 r=requests.get('https://zenodo.org/api/records/17428714',timeout=60);r.raise_for_status();j=r.json()
 rec['metadata']={k:j.get('metadata',{}).get(k) for k in ('title','doi','version','license','access_right','publication_date')}
 for f in j.get('files',[]):
  key=f.get('key',''); url=f.get('links',{}).get('self'); row={'key':key,'size':f.get('size'),'checksum':f.get('checksum')}
  if P.Path(key).suffix.lower() in ('.csv','.xlsx','.xls','.tsv','.txt','.md','.zip','.rds','.rdata') and url and f.get('size',0)<100_000_000:
   d=requests.get(url,timeout=100);d.raise_for_status();b=d.content
   (work/P.Path(key).name).write_bytes(b);row.update(status='retrieved',bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
  rec['files'].append(row)
 rec['status']='retrieved'
except Exception as e:rec.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
(out/'madidi_source_receipt.json').write_text(json.dumps(rec,indent=2));print(rec)
