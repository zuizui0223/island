"""Check public release and sizes for Turenne et al. flora corpus; no protected access."""
import json,pathlib,sys,requests
out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
report={}
for record in ['18863867','20027402']:
 d={'record':record,'url':'https://zenodo.org/api/records/'+record}
 try:
  r=requests.get(d['url'],timeout=45);d['http_status']=r.status_code;r.raise_for_status()
  j=r.json();m=j.get('metadata',{})
  d.update(title=m.get('title'),version=m.get('version'),access_right=m.get('access_right'),embargo_date=m.get('embargo_date'),license=m.get('license'),files=[{k:f.get(k) for k in ('key','size','checksum')} for f in j.get('files',[])])
 except Exception as e:d['error']=type(e).__name__+': '+str(e)[:300]
 report[record]=d
(out/'large_flora_availability.json').write_text(json.dumps(report,indent=2));print(report)
