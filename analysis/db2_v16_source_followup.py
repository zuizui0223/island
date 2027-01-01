"""V16 source acquisition. Public versioned archives, checksums, schema profiles; no inferred trait promotion."""
import pathlib as P, requests, json, hashlib, re, zipfile, io, concurrent.futures, time, sys
import pandas as pd
from urllib.parse import quote
W=P.Path('source_receipt');W.mkdir(exist_ok=True);F=W/'files';F.mkdir(exist_ok=True)
GROUP=sys.argv[1]
Z={'reproductive':{'orchids_2025':18208949},'symmetry':{'global_symmetry':6547106}}
D={}
MAX=180_000_000
S=requests.Session();S.headers['User-Agent']='Island floral traits public academic data acquisition/1.0'
def get(u,**kw):
 for i in range(2):
  try:
   r=S.get(u,timeout=(15,90),**kw)
   if r.status_code==429 or r.status_code>=500:
    if i==0:time.sleep(4);continue
   return r
  except requests.RequestException:
   if i:raise
def fetch(label,name,u,size=None,checksum=None):
 rec=dict(source=label,name=name,url=u,expected_bytes=size,expected_checksum=checksum)
 path=F/(label+'__'+P.Path(name).name)
 try:
  if size and size>MAX:raise ValueError('per-file byte budget')
  h=hashlib.md5();sha=hashlib.sha256();n=0
  with get(u,stream=True) as r:
   rec['http_status']=r.status_code;r.raise_for_status()
   with path.open('wb') as f:
    for b in r.iter_content(1024*1024):
     n+=len(b)
     if n>MAX:raise ValueError('download budget')
     f.write(b);h.update(b);sha.update(b)
  if size is not None and n!=size:raise ValueError('size mismatch')
  if checksum and checksum.lower().removeprefix('md5:')!=h.hexdigest():raise ValueError('MD5 mismatch')
  rec.update(bytes=n,md5=h.hexdigest(),sha256=sha.hexdigest(),status='obtained')
 except Exception as e:
  path.unlink(missing_ok=True);rec.update(status='blocked',error=str(e)[:300])
 print(rec,flush=True);return rec
def metadata(label,u):
 r=get(u);r.raise_for_status();x=r.json();(W/(label+'_metadata.json')).write_text(json.dumps(x,indent=2));return x
def zen(label,ident):
 x=metadata(label,f'https://zenodo.org/api/records/{ident}');m=x.get('metadata',{});tasks=[]
 for f in x.get('files',[]):
  name=f['key']
  # v7 zip contains raw values, source IDs and dictionary, not observed means only.
  if label=='austraits_v7' and name!='austraits-7.0.0.zip':continue
  if not re.search(r'\.(zip|csv|tsv|xlsx?|txt|docx?|pdf|json|gz|rds|rdata)$',name,re.I):continue
  if label=='global_symmetry' and re.search(r'phylo|tree|map|shp|raster|geograph|\.rds$',name,re.I):continue
  u=f.get('links',{}).get('self');tasks.append((label,name,u,f.get('size'),f.get('checksum')))
 return dict(label=label,doi=m.get('doi'),license=m.get('license'),title=m.get('title'),listed=len(x.get('files',[])),files=[fetch(*t) for t in tasks])
def dry(label,doi):
 x=metadata(label,'https://datadryad.org/api/v2/datasets/'+quote('doi:'+doi,safe=''));v=x.get('_links',{}).get('stash:version',{}).get('href');base='https://datadryad.org';res={}
 if v:
  v=v if v.startswith('http') else base+v
  y=metadata(label+'_version',v);link=y.get('_links',{}).get('stash:files',{}).get('href')
  if link:res=metadata(label+'_files',link if link.startswith('http') else base+link)
 rows=[]
 for f in res.get('_embedded',{}).get('stash:files',[]):
  n=f.get('path') or f.get('filename') or ''
  if not re.search(r'\.(csv|tsv|xlsx?|txt|zip|pdf|docx?)$',n,re.I):continue
  u=f.get('_links',{}).get('stash:download',{}).get('href')
  if u:rows.append(fetch(label,n,u if u.startswith('http') else base+u,f.get('size'),None))
 return dict(label=label,doi=doi,title=x.get('title'),files=rows,status='file_list_returned' if rows else 'no_download_links')
def task(label,ident,typ):
 try:return zen(label,ident) if typ=='zen' else dry(label,ident)
 except Exception as e:return dict(label=label,status='blocked',error=str(e)[:300])
jobs=[(k,v,'zen') for k,v in Z.get(GROUP,{}).items()]+[(k,v,'dry') for k,v in D.get(GROUP,{}).items()]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:res=list(ex.map(lambda s:task(*s),jobs))
if GROUP=='reproductive':
 try:
  base='https://api.github.com/repos/elenacicada/interesting_flowers'
  h=metadata('meyer_head',base+'/commits/main')['sha']
  t=metadata('meyer_tree',base+'/git/trees/'+h+'?recursive=1')
  rows=[]
  for x in t.get('tree',[]):
   n=x['path']
   if x['type']=='blob' and re.search(r'(input|data|readme|source).*(xlsx?|csv|tsv|txt|md)$',n,re.I) and (x.get('size') or 0)<MAX:
    rows.append(fetch('meyer',P.Path(n).name,'https://raw.githubusercontent.com/elenacicada/interesting_flowers/'+h+'/'+quote(n),x.get('size')))
  res.append(dict(label='meyer_mating_systems',doi='10.5061/dryad.cc2fqz6hr',commit=h,files=rows))
 except Exception as e:res.append(dict(label='meyer_mating_systems',status='blocked',error=str(e)))
 for pmc in ['PMC11805948','PMC12396629']:
  label=pmc
  rows=[fetch(label,'fullTextXML.xml',f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML'),fetch(label,'supplementaryFiles.zip',f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles')]
  res.append(dict(label=label,files=rows))
# Schema preview only; complete data are separately archived for species-level review.
def preview_table(f,fn):
 try:
  if fn.lower().endswith(('.xlsx','.xls')):
   a=pd.ExcelFile(f);return [{'sheet':s,'columns':list(map(str,a.parse(s,nrows=3,header=None).iloc[0].to_list()))} for s in a.sheet_names[:80]]
  if fn.lower().endswith(('.csv','.tsv','.txt')):
   a=pd.read_csv(f,sep=None,engine='python',nrows=3,encoding_errors='replace');return {'columns':list(map(str,a.columns))}
 except Exception as e:return {'error':str(e)[:180]}
 return None
profiles=[]
for f in F.iterdir():
 try:
  if zipfile.is_zipfile(f) and not f.name.lower().endswith('.xlsx'):
   with zipfile.ZipFile(f) as z:
    files=[{'name':x.filename,'bytes':x.file_size} for x in z.infolist()]
    profiles.append(dict(name=f.name,members=files[:1000],members_total=len(files)))
  else:profiles.append(dict(name=f.name,profile=preview_table(f,f.name)))
 except Exception as e:profiles.append(dict(name=f.name,error=str(e)[:200]))
(W/'manifest.json').write_text(json.dumps(dict(group=GROUP,sources=res,profiles=profiles),indent=2,default=str))
