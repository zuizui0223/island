"""Harvest World Flora Online region-flora DwCA species descriptions.
Extract only explicit, organ-attributed numeric or categorical morphology.
No taxon-name inference, genus-level propagation, or flower length as tube depth.
"""
import csv, collections as C, concurrent.futures as F, hashlib, io, json, pathlib as P, re, sys, zipfile, xml.etree.ElementTree as ET
import requests
from bs4 import BeautifulSoup
out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
base='https://files.worldfloraonline.org/'
sources={
 'Flora_of_China':('files/eFloras/Flora_Of_China/Flora_Of_China.zip','https://prod.worldfloraonline.org/resource/33516'),
 'Flora_of_North_America':('files/eFloras/FNA/FNA.zip','https://worldfloraonline.org/resource/33517'),
 'Flora_of_Pakistan':('files/MBG/Flora_of_Pakistan/Flora_of_Pakistan.zip','https://worldfloraonline.org/resource/33518'),
 'Flora_of_Australia':('files/Australia/FoA/WFO_FoA_2020_12_03.zip','https://www.worldfloraonline.org/resource/33515'),
}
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
def collect(item):
 name,(path,link)=item;receipt={'url':base+path,'source_link':link};allrows=[];ds=0;nt=0;matched_names=set()
 try:
  r=requests.get(base+path,timeout=(20,180));r.raise_for_status();raw=r.content
  receipt.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
  z=zipfile.ZipFile(io.BytesIO(raw));meta=next(x for x in z.namelist() if x.rsplit('/',1)[-1]=='meta.xml');root=ET.fromstring(z.read(meta))
  core=next(x for x in root if tag(x.tag)=='core');exts=[x for x in root if tag(x.tag)=='extension' and 'description' in x.get('rowType','').lower()]
  receipt['core_fields']=[term(x.get('term','')) for x in core if tag(x.tag)=='field'];receipt['description_extension_count']=len(exts)
  taxa={};rank_counts=C.Counter()
  for d in table(z,meta,core):
   nt+=1;rank_counts[d.get('taxonRank','')]+=1;n=species(d)
   if n:taxa.setdefault(d['_id'],set()).add(n)
  receipt.update(taxon_rows=nt,rank_counts=dict(rank_counts),species_taxon_ids=len(taxa))
  types=C.Counter()
  for ext in exts:
   receipt['description_fields']=[term(x.get('term','')) for x in ext if tag(x.tag)=='field']
   for d in table(z,meta,ext):
    ds+=1
    if d['_id'] not in taxa or len(taxa[d['_id']])!=1:continue
    typ=norm(d.get('type','')).lower();types[typ]+=1
    if re.search('distribution|habitat|ecology|etymology|uses|conservation|phenology|nomenclat|taxonomic|key|comment|note',typ):continue
    t=clean(d.get('description','') or d.get('text',''))
    if not t or not re.search(r'\b(?:flowers?|corollas?|perianths?)\b',t,re.I):continue
    n=next(iter(taxa[d['_id']]))
    found=extract(n,t,name,d['_id'],link)
    if found:allrows.extend(found);matched_names.add(n)
  receipt.update(description_rows=ds,description_types=dict(types),species_with_evidence=len(matched_names),records=len(allrows),status='retrieved')
 except Exception as e:receipt.update(status='failed',error=type(e).__name__+': '+str(e)[:500])
 return name,receipt,allrows
with F.ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(collect,sources.items()))
rows=[x for _,_,a in results for x in a];(work/'wfo_candidates.json').write_text(json.dumps(rows,ensure_ascii=False))
report={'sources':{n:r for n,r,_ in results},'candidate_rows':len(rows),'candidate_species':len({x['species'] for x in rows}),'by_trait':dict(C.Counter(x['trait'] for x in rows)),'candidate_sha256':hashlib.sha256((work/'wfo_candidates.json').read_bytes()).hexdigest()}
(out/'wfo_source_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
