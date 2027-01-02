"""V18 source-first supplementary table retrieval for OA comparative papers.
No private owner input; exact row evidence only, never assigns trait labels.
"""
import collections as C, concurrent.futures as F, csv,gzip,hashlib,io,json,pathlib as P,re,threading,time,zipfile,requests,sys
from openpyxl import load_workbook
O=P.Path('db2_v18_supplement');O.mkdir(exist_ok=True)
B='https://www.ebi.ac.uk/europepmc/webservices/rest'
ids=set(P.Path('config/db2_frozen_h1_islands.txt').read_text().splitlines());names=set()
with gzip.open('data/v2/staging/gbif/collected/island_species_occurrences.csv.gz','rt') as f:
 for r in csv.DictReader(f):
  if r['island_id'] in ids:names.add(r['species'])
assert len(ids)==4379 and len(names)>50000
targets=json.loads(P.Path('config/db2_v18_supplement_targets.json').read_text())
HEAD=re.compile(r'self[-_ ]?(?:compatib|incompatib|fertil|pollinat|steril|ing)|breeding system|autonom|autogam|bagging|bagged|cross[-_ ]pollinat|pollinator exclusion|corolla|floral tube|tube (?:depth|length)|flower (?:shape|symmetry)',re.I)
BIN=re.compile(r'\b[A-Z][a-z]{2,}\s+[a-z][a-z-]{2,}\b')
def focal(s):return sorted({m.group() for m in BIN.finditer(s)} & names)
lock=threading.Lock();last=0
def get(p):
 global last
 with lock:
  time.sleep(max(0,last+.40-time.monotonic()));last=time.monotonic()
 try:
  with requests.get(f'{B}/{p}/supplementaryFiles',timeout=(10,65),stream=True) as r:
   if r.status_code!=200:return r.status_code,None
   b=bytearray()
   for piece in r.iter_content(1<<20):
    b.extend(piece)
    if len(b)>60_000_000:return 'byte_cap',None
   return 200,bytes(b)
 except requests.RequestException:return 'unavailable',None
def tables(data,name):
 if name.lower().endswith('.xlsx'):
  w=load_workbook(io.BytesIO(data),read_only=True,data_only=True)
  for s in w:
   if s.max_row and s.max_row>100000:continue
   yield s.title,[[str(v) if v is not None else '' for v in row[:100]] for row in s.iter_rows(values_only=True)]
 elif name.lower().endswith(('.csv','.tsv','.txt')):
  t=data.decode('utf-8-sig',errors='replace')
  if '\ufffd' in t:return
  try:d=csv.Sniffer().sniff(t[:12000],delimiters=',\t;')
  except csv.Error:return
  yield 'delimited',list(csv.reader(io.StringIO(t),d))[:100000]
def extract(rows,filename,sheet):
 headers=rows[:12];header=' '.join(' '.join(row) for row in headers)
 if not HEAD.search(filename+' '+sheet+' '+header):return None
 matches=[]
 for i,row in enumerate(rows):
  ns=focal(' '.join(row))
  if ns:matches.append(dict(row_index=i+1,names=ns,cells=row[:100]))
 if matches:return dict(sheet=sheet,headers=headers,matches=matches[:5000],matched_count=len(matches))
def scan(a):
 p=a['pmcid'];status,b=get(p)
 out=dict(pmcid=p,doi=a.get('doi'),title=a.get('title'),status=status,files=[],tables=[])
 if b is None:return out
 out['archive_sha256']=hashlib.sha256(b).hexdigest()
 try:
  z=zipfile.ZipFile(io.BytesIO(b))
  for info in z.infolist():
   n=info.filename
   if info.is_dir() or info.file_size>25_000_000 or not n.lower().endswith(('.xlsx','.csv','.tsv','.txt')):continue
   d=z.read(info);sha=hashlib.sha256(d).hexdigest()
   out['files'].append(dict(name=n,size=info.file_size,sha256=sha))
   try:
    for s,rows in tables(d,n):
     h=extract(rows,n,s)
     if h:out['tables'].append(dict(file=n,file_sha256=sha,**h))
   except Exception as e:out['files'][-1]['error']=type(e).__name__
 except Exception as e:out['error']=type(e).__name__
 return out
stats=C.Counter();species=set()
with gzip.open(O/'candidates.jsonl.gz','wt',encoding='utf8') as w,F.ThreadPoolExecutor(max_workers=7) as pool:
 for r in pool.map(scan,targets):
  stats['http_'+str(r['status'])]+=1;stats['spreadsheet_files']+=len(r['files']);stats['tables']+=len(r['tables'])
  if r['tables']:stats['papers_with_tables']+=1
  for t in r['tables']:
   stats['matched_rows']+=t['matched_count']
   for row in t['matches']:species.update(row['names'])
  w.write(json.dumps(r,ensure_ascii=False)+'\n')
s=dict(requested=len(targets),roster_species=len(names),stats=dict(stats),candidate_species=len(species),policy='Original supplement tables, no automatic trait-state encoding.')
(O/'summary.json').write_text(json.dumps(s,indent=2));print(json.dumps(s,indent=2))
