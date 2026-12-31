"""Harvest World Flora Online region-flora DwCA species descriptions.
Extract only explicit, organ-attributed numeric or categorical morphology.
No taxon-name inference, genus-level propagation, or flower length as tube depth.
"""
import csv, collections as C, concurrent.futures as F, hashlib, io, json, pathlib as P, re, sys, zipfile, xml.etree.ElementTree as ET
import requests
from bs4 import BeautifulSoup
out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
def clean(s):return ' '.join(BeautifulSoup(s or '', 'html.parser').get_text(' ',strip=True).split()) if '<' in (s or '') else ' '.join((s or '').split())
def tag(s):return s.rsplit('}',1)[-1]
def term(s):return s.rsplit('/',1)[-1].rsplit('#',1)[-1]
def norm(x):return clean(x).strip()
csv.field_size_limit(10**8)
def table(z,meta,el):
 loc=next(x for x in el.iter() if tag(x.tag)=='location').text.strip()
 path=str(P.PurePosixPath(meta).parent/loc)
 if path not in z.namelist():path=next(n for n in z.namelist() if n.endswith('/'+loc) or n==loc)
 sep=el.get('fieldsTerminatedBy','\t').replace('\\t','\t').replace('\\n','\n')
 enc=el.get('encoding','UTF-8');quote=el.get('fieldsEnclosedBy','')
 idcol=next((int(x.get('index')) for x in el if tag(x.tag) in ('id','coreid')),None)
 fields={int(x.get('index')):term(x.get('term','')) for x in el if tag(x.tag)=='field' and x.get('index') is not None}
 fh=io.TextIOWrapper(z.open(path),encoding=enc,errors='replace',newline='')
 rd=csv.reader(fh,delimiter=sep,quotechar=quote or None,quoting=csv.QUOTE_MINIMAL if quote else csv.QUOTE_NONE)
 for _ in range(int(el.get('ignoreHeaderLines','0'))):next(rd,None)
 for r in rd:
  if idcol is None or len(r)<=idcol:continue
  d={v:r[i] for i,v in fields.items() if i<len(r)}
  d['_id']=r[idcol];yield d
 fh.close()
BINOM=re.compile(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)(?:\s|$)')
def species(d):
 rank=norm(d.get('taxonRank','')).lower()
 if rank not in ('species',''):return None
 if norm(d.get('infraspecificEpithet','')):return None
 gen=norm(d.get('genus',''));sp=norm(d.get('specificEpithet',''))
 if gen and sp and re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',gen+' '+sp):return gen+' '+sp
 n=norm(d.get('scientificName',''))
 m=BINOM.match(n)
 if not m:return None
 # If rank missing, refuse explicit infraspecific markers or bare genus.
 if re.search(r'\b(?:subsp|ssp|var|forma|f)\.\s+[a-z]',n):return None
 return m.group(1)
FORMS={'rotate':'open_radial','stellate':'open_radial','campanulate':'bell_campanulate','bell-shaped':'bell_campanulate','tubular':'tubular','salverform':'salverform','salver-shaped':'salverform','hypocrateriform':'salverform','funnelform':'funnel_trumpet','funnel-shaped':'funnel_trumpet','infundibuliform':'funnel_trumpet','trumpet-shaped':'funnel_trumpet','urceolate':'urn_urceolate','urn-shaped':'urn_urceolate','papilionaceous':'papilionaceous','bilabiate':'bilabiate','two-lipped':'bilabiate'}
SYM={'actinomorphic':'actinomorphic','radially symmetric':'actinomorphic','zygomorphic':'zygomorphic','bilaterally symmetric':'zygomorphic','asymmetric':'asymmetric'}
COL={'white':'white','whitish':'white','cream':'white','creamy':'white','yellow':'yellow_orange','yellowish':'yellow_orange','orange':'yellow_orange','red':'red_pink','pink':'red_pink','rose':'red_pink','crimson':'red_pink','purple':'blue_purple','purplish':'blue_purple','blue':'blue_purple','violet':'blue_purple','lavender':'blue_purple','green':'green_brown_inconspicuous','greenish':'green_brown_inconspicuous','brown':'green_brown_inconspicuous'}
def alt(d):return '|'.join(re.escape(x) for x in sorted(d,key=len,reverse=True))
ORG=r'(?:flowers?|corollas?|perianths?)'
CONNECT=r'\s*(?:[:,]\s*)?(?:(?:are|is|usually|mostly|generally|typically|regularly|slightly|strongly|distinctly|broadly|narrowly|deeply|shallowly|very|nearly)\s+){0,3}'
FORM=re.compile(r'\b'+ORG+CONNECT+'('+alt(FORMS)+r')\b',re.I)
SYMM=re.compile(r'\b'+ORG+CONNECT+'('+alt(SYM)+r')\b',re.I)
COLOR=re.compile(r'\b'+ORG+CONNECT+'('+alt(COL)+r')\b(?:\s*(?:to|or|and|,|[-–])\s*('+alt(COL)+r')\b)?',re.I)
TUBE=re.compile(r'\b(?:corolla|perianth|floral)\s+tube\s*[:,]?\s*(?:(?:is|ca\.?|about|approximately|length|long)\s+){0,3}(\d+(?:\.\d+)?)\s*(?:[-–—]\s*(\d+(?:\.\d+)?))?\s*(mm|cm)\b\s*(?:long|in length)?',re.I)
SIZE=re.compile(r'\b(?:flowers?|corollas?)\s*[:,]?\s*(?:(?:are|is|ca\.?|about|approximately)\s+){0,2}(\d+(?:\.\d+)?)\s*(?:[-–—]\s*(\d+(?:\.\d+)?))?\s*(mm|cm)\b\s*(long|across|in diameter|diam\.?|wide)',re.I)
# Deliberately reject ambiguous organ switches and comparison, preserve ranges.
def cls(v,trait):
 for m,c in ([(1,'absent_or_open'),(5,'shallow'),(15,'intermediate'),(float('inf'),'deep')] if trait=='tube_depth_class' else [(2,'very_small'),(10,'small'),(30,'medium'),(100,'large'),(float('inf'),'very_large')]):
  if v<=m:return c
def extract(n,t,source,id,link):
 rows=[]
 def add(trait,vals,m,raw=None):
  before=t[max(0,m.start()-32):m.start()].lower();around=t[max(0,m.start()-35):min(len(t),m.end()+45)]
  if re.search(r'\b(?:unlike|than|versus|cf\.|not|non[- ]|except|cultivar|hybrid)\s*$',before):return
  if re.search(r'\b(?:ray|disc|disk|male|female|staminate|pistillate)\s+$',before):return
  rows.append(dict(species=n,trait=trait,values=sorted(set(vals)),source=source,source_taxon_id=id,source_link=link,fragment=around,measurement=raw))
 for pat,mapping,trait in [(FORM,FORMS,'floral_form'),(SYMM,SYM,'floral_symmetry'),(COLOR,COL,'flower_primary_color')]:
  for m in pat.finditer(t):
   vals=[mapping[g.lower()] for g in m.groups() if g]
   # No incomplete multi-color ranges or species comparisons.
   if trait=='flower_primary_color' and re.match(r'\s*(?:or|to|and|,\s*or)\s+[A-Za-z]',t[m.end():],re.I) and not m.group(2):continue
   if trait in ('floral_form','floral_symmetry') and re.match(r'\s*(?:or|to|and)\s+(?:'+alt(mapping)+r')\b',t[m.end():],re.I):continue
   add(trait,vals,m)
 for pat,trait in [(TUBE,'tube_depth_class'),(SIZE,'flower_size_class')]:
  for m in pat.finditer(t):
   if trait=='tube_depth_class' and re.match(r'\s*(?:wide|broad|diam(?:eter)?\.?|across)',t[m.end():],re.I):continue
   lo=float(m.group(1));hi=float(m.group(2) or m.group(1));fac=10 if m.group(3).lower()=='cm' else 1
   lo*=fac;hi*=fac
   if not 0<lo<=hi<=500:continue
   # keep numeric range even when crossing class boundaries, but do not force a class
   a,b=cls(lo,trait),cls(hi,trait)
   add(trait, [a] if a==b else [],m,{'min_mm':lo,'max_mm':hi,'single_class':a==b})
 return rows

def get(url,receipt,label):
 r=requests.get(url,timeout=(15,100));r.raise_for_status();receipt[label]={'url':url,'bytes':len(r.content),'sha256':hashlib.sha256(r.content).hexdigest()};return r.content
def powo():
 rec={};rows=[]
 try:
  repo='Flora-of-the-World/FotW-POWO-distribution'
  j=requests.get('https://api.github.com/repos/'+repo+'/commits/main',timeout=30);j.raise_for_status();sha=j.json()['sha'];rec['revision']=sha
  url='https://raw.githubusercontent.com/'+repo+'/'+sha+'/'
  raw=get(url+'fotw_powo_descriptions_long.csv',rec,'descriptions')
  reader=csv.DictReader(io.StringIO(raw.decode('utf-8-sig')));rec['fields']=reader.fieldnames
  kinds=C.Counter();names=set();nrows=0
  for d in reader:
   nrows+=1;n=d.get('accepted_name','').strip();kind=d.get('description_kind','');kinds[kind]+=1
   if not re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',n):continue
   if not kind.lower().startswith(('morphology','description')):continue
   if d.get('from_synonym','').lower()=='true':continue
   names.add(n);sid=d.get('accepted_ipni_id','');link='https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:'+sid
   found=extract(n,clean(d.get('description_text','')),'POWO_'+d.get('source_code','unknown'),sid,link)
   for v in found:v['citation']=d.get('description_citation','')
   rows.extend(found)
  rec.update(status='retrieved',description_rows=nrows,kinds=dict(kinds),eligible_species=len(names),candidate_rows=len(rows))
 except Exception as e:rec.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
 return 'POWO_compiled',rec,rows
def brazil():
 rec={};rows=[]
 try:
  url='https://ipt.jbrj.gov.br/jbrj/archive.do?r=lista_especies_flora_brasil'
  raw=get(url,rec,'archive');z=zipfile.ZipFile(io.BytesIO(raw));meta=next(x for x in z.namelist() if x.rsplit('/',1)[-1]=='meta.xml');root=ET.fromstring(z.read(meta))
  rec['tables']=[{'type':el.get('rowType'),'fields':[term(x.get('term','')) for x in el if tag(x.tag)=='field']} for el in root if tag(el.tag) in ('core','extension')]
  core=next(x for x in root if tag(x.tag)=='core');taxa={}
  for d in table(z,meta,core):
   n=species(d)
   if n and d.get('taxonomicStatus','').lower() in ('accepted','aceito',''):taxa[d['_id']]=n
  rec['species_ids']=len(taxa);descs=0
  for el in root:
   if tag(el.tag)!='extension':continue
   if 'description' not in el.get('rowType','').lower():continue
   for d in table(z,meta,el):
    if d['_id'] not in taxa:continue
    t=clean(d.get('description','') or d.get('text',''));descs+=1
    # Portuguese extraction: explicit source organ and exact categorical statement only
    t=re.sub(r'\b(?:flores|flor)\b','flower',t,flags=re.I)
    t=re.sub(r'\bcorola\b','corolla',t,flags=re.I)
    t=re.sub(r'\btubo\s+(?:da\s+corolla|corolino)\b','corolla tube',t,flags=re.I)
    for a,b in {'tubulosa':'tubular','tubular':'tubular','campanulada':'campanulate','infundibuliforme':'infundibuliform','urceolada':'urceolate','rotácea':'rotate','bilabiada':'bilabiate','actinomorfa':'actinomorphic','zigomorfa':'zygomorphic'}.items():t=re.sub(r'\b'+a+r'\b',b,t,flags=re.I)
    rows.extend(extract(taxa[d['_id']],t,'Flora_e_Funga_do_Brasil',d['_id'],'https://doi.org/10.15468/1mtkaw'))
  rec.update(status='retrieved',description_rows=descs,candidate_rows=len(rows))
 except Exception as e:rec.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
 return 'Brazil_IPT',rec,rows
with F.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(lambda f:f(),[powo,brazil]))
rows=[x for _,_,a in results for x in a];(work/'alternative_candidates.json').write_text(json.dumps(rows,ensure_ascii=False))
report={'sources':{n:r for n,r,_ in results},'candidate_rows':len(rows),'candidate_species':len({x['species'] for x in rows}),'by_trait':dict(C.Counter(x['trait'] for x in rows)),'candidate_sha256':hashlib.sha256((work/'alternative_candidates.json').read_bytes()).hexdigest()}
(out/'alternative_source_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
