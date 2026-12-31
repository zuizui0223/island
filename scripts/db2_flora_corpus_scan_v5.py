"""Source-attributed species-level flora corpus acquisition and extraction."""
import json,hashlib,collections as C,re,sys,zipfile,pathlib as P,unicodedata,requests,io
out,work=map(P.Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
FORMS={'rotate':'open_radial','stellate':'open_radial','campanulate':'bell_campanulate','bell-shaped':'bell_campanulate','tubular':'tubular','salverform':'salverform','salver-shaped':'salverform','hypocrateriform':'salverform','funnelform':'funnel_trumpet','funnel-shaped':'funnel_trumpet','infundibuliform':'funnel_trumpet','trumpet-shaped':'funnel_trumpet','urceolate':'urn_urceolate','urn-shaped':'urn_urceolate','papilionaceous':'papilionaceous','bilabiate':'bilabiate','two-lipped':'bilabiate'}
SYM={'actinomorphic':'actinomorphic','radially symmetric':'actinomorphic','zygomorphic':'zygomorphic','bilaterally symmetric':'zygomorphic','asymmetric':'asymmetric'}
COL={'white':'white','whitish':'white','cream':'white','creamy':'white','yellow':'yellow_orange','yellowish':'yellow_orange','orange':'yellow_orange','red':'red_pink','pink':'red_pink','rose':'red_pink','crimson':'red_pink','purple':'blue_purple','purplish':'blue_purple','blue':'blue_purple','violet':'blue_purple','lavender':'blue_purple','green':'green_brown_inconspicuous','greenish':'green_brown_inconspicuous','brown':'green_brown_inconspicuous'}
def alt(d):return '|'.join(re.escape(x) for x in sorted(d,key=len,reverse=True))
ORG=r'(?:flowers?|corollas?|perianths?)'
CONNECT=r'\s*(?:[:,]\s*)?(?:(?:are|is|usually|mostly|generally|typically|regularly|slightly|strongly|distinctly|broadly|narrowly|deeply|shallowly|very|nearly)\s+){0,3}'
FORM=re.compile(r'\b'+ORG+CONNECT+'('+alt(FORMS)+r')\b',re.I)
SYMM=re.compile(r'\b'+ORG+CONNECT+'('+alt(SYM)+r')\b',re.I)
COLOR=re.compile(r'\b'+ORG+CONNECT+'('+alt(COL)+r')\b(?:\s*(?:to|or|and|,|[-–])\s*('+alt(COL)+r')\b)?',re.I)
TUBE=re.compile(r'\b(?:corolla|perianth|floral)\s+tube\s*[:,]?\s*(?:(?:is|ca\.?|about|approximately)\s+){0,3}(\d+(?:\.\d+)?)\s*(?:[-–—]\s*(\d+(?:\.\d+)?))?\s*(mm|cm)\b\s*(?:long|in length)\b',re.I)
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


# Extra multilingual organ-attached terms. Normalize only explicit statements, not general words.
LANG=[
 (r"\b(?:fleurs?|corolles?|périanthes?)\b",{"actinomorphes?":"actinomorphic","zygomorphes?":"zygomorphic","campanulées?":"campanulate","tubuleuses?":"tubular","bilabiées?":"bilabiate","infundibuliformes?":"infundibuliform","urcéolées?":"urceolate","blanches?":"white","blancs?":"white","jaunes?":"yellow","rouges?":"red","roses?":"pink","bleues?":"blue","violettes?":"violet","vertes?":"green"}),
 (r"\b(?:flores?|corolas?|perianto[s]?)\b",{"actinomorfas?":"actinomorphic","zigomorfas?":"zygomorphic","campanuladas?":"campanulate","tubulares?":"tubular","tubulosas?":"tubular","bilabiadas?":"bilabiate","infundibuliformes?":"infundibuliform","urceoladas?":"urceolate","rotáceas?":"rotate","brancas?":"white","blancas?":"white","amarillas?":"yellow","amarelas?":"yellow","rojas?":"red","vermelhas?":"red","rosadas?":"pink","azules?":"blue","azuis?":"blue","violetas?":"violet","verdes?":"green"})
]
REPRO=[(r"\b(?:species|plant|plants|flowers)\s+(?:is|are)\s+self[- ]compatible\b",'self_incompatibility','SC'),(r"\b(?:species|plant|plants|flowers)\s+(?:is|are)\s+self[- ]incompatible\b",'self_incompatibility','SI'),(r"\b(?:species|plant|plants|flowers)\s+(?:is|are)\s+(?:capable of|able to)\s+autonomous self[- ](?:pollination|fertilization|fertilisation)\b",'autonomous_selfing_capacity','autonomous'),(r"\b(?:species|plant|plants)\s+(?:is|are)\s+predominantly (?:self[- ]pollinating|selfing)\b",'mating_system','predominantly_selfing'),(r"\b(?:species|plant|plants)\s+(?:is|are)\s+predominantly outcrossing\b",'mating_system','predominantly_outcrossing')]
def extra(n,t,src,ident,link):
 rows=[]
 def emit(trait,v,m,measurement=None):
  frag=t[max(0,m.start()-40):min(len(t),m.end()+60)]
  # Reject comparisons, negation, qualifiers of variable state, and key dichotomies.
  if re.search(r'\b(?:unlike|versus|except|not|rarely|sometimes|probably|possibly|apparently|may|might|similar to)\b',frag,re.I):return
  rows.append(dict(species=n,trait=trait,values=[v],source=src,source_taxon_id=ident,source_link=link,fragment=frag,measurement=measurement))
 for org,mp in LANG:
  for term,val in mp.items():
   pat=org+r"\s*[:,]?\s*(?:(?:sont|es|son|são|est)\s+)?("+term+r")\b"
   for m in re.finditer(pat,t,re.I):
    trait='floral_symmetry' if val in SYM.values() else 'floral_form' if val in FORMS.values() else 'flower_primary_color'
    v=COL.get(val,val)
    emit(trait,v,m)
 for pat,trait,v in REPRO:
  for m in re.finditer(pat,t,re.I):emit(trait,v,m)
 return rows
import csv
# Regional curated floras only; Wikipedia and OCR excluded from automated admission.
def name_from_path(path):
 stem=unicodedata.normalize('NFKC',P.PurePosixPath(path).stem).replace('_',' ').strip()
 m=re.fullmatch(r'([A-Za-z][a-zA-Z-]+) ([a-z][a-z-]+)',stem)
 return m[1].capitalize()+' '+m[2] if m else None

def get_description(n,t,region):
 lines=[l.strip() for l in t.splitlines() if l.strip()]
 if not lines:return None,None
 link='https://doi.org/10.5281/zenodo.20027402'
 # A documented profile URL and matching taxon heading, or exact taxonomic treatment heading.
 if region in ('webRussia','webBrazil','webAustralia'):
  if len(lines)<3 or not lines[0].startswith(('http://','https://')) or lines[1].replace('_',' ').casefold()!=n.casefold():return None,None
  link=lines[0]
  if region=='webAustralia':
   if not any(l.startswith('Description:') for l in lines[2:]):return None,None
   lines=lines[next(i for i,l in enumerate(lines) if l.startswith('Description:')):]
  elif region=='webBrazil':
   # Use only explicit controlled descriptor block, not general web/footer prose.
   j=next((i for i,l in enumerate(lines) if l.startswith('Description controlled:')),None)
   if j is None:return None,None
   lines=lines[j:]
  else:
   # Russian profile structured fields only, not narrative from other taxa.
   lines=[l for l in lines[2:] if l.startswith('Внешний вид > Цветки >')]
   return '\n'.join(lines),link
 elif region in ('webUSA','webChina','webPakistan'):
  if not re.match(r'^(?:\d+\.\s*)?'+re.escape(n)+r'(?:\s|$)',lines[0],re.I):return None,None
  lines=lines[1:]
  # Synonym-only entries and taxonomic keys not considered species descriptions.
  if not lines or lines[0].startswith('='):return None,None
 else:return None,None
 result=[]
 for l in lines:
  if re.match(r'^(?:Geographic distribution|LifeForm|Substrat|Comment|Origin|Distribution|References|Habitat|Selected references|Notes|Discussion|Taxonomic notes|Conservation|Similar species|Literature cited)\s*[:.]',l,re.I):break
  if re.match(r'^\d+\.\s+[A-Z][a-z-]+\s+[a-z-]+\s',l):break
  result.append(l)
 return ' '.join(result),link

def clean_extract(n,t,src,id,link,region):
 if region=='webRussia':
  # exact labels as seen in corpus: Appearance > Flowers > Perianth > state (4 levels)
  rows=[]
  for l in t.splitlines():
   f=l.split(' > ')
   if f[:3]!=['Внешний вид','Цветки','Околоцветник'] and f[:4]!=['Внешний вид','Цветки','Цвет','Основной']:continue
   if len(f)==4:
    val={'Актиноморфный':'actinomorphic','Зигоморфный':'zygomorphic'}.get(f[-1]);trait='floral_symmetry'
   elif len(f)==5:
    val={'Белый':'white','Жёлтый':'yellow_orange','Желтый':'yellow_orange','Оранжевый':'yellow_orange','Розовый':'red_pink','Красный':'red_pink','Синий':'blue_purple','Голубой':'blue_purple','Фиолетовый':'blue_purple','Зелёный':'green_brown_inconspicuous','Зеленый':'green_brown_inconspicuous'}.get(f[-1]);trait='flower_primary_color'
   else:continue
   if val:rows.append(dict(species=n,trait=trait,values=[val],source=src,source_taxon_id=id,source_link=link,fragment=l,measurement=None))
  return rows
 rows=[]
 # Split on full sentence boundaries, excluding comparison/keys and uncertain statements.
 for sentence in re.split(r'(?<=[.!?])\s+(?=[A-Z])',t):
  if re.search(r'\b(?:unlike|versus|similar to|differs? from|distinguished from|in contrast|not|rarely|sometimes|probably|possibly|apparently|may|might|cultivar|hybrids?|either)\b',sentence,re.I):continue
  # Reject sentences containing an additional explicit scientific name unless it is the focal taxon.
  if any(x.casefold()!=n.casefold() for x in re.findall(r'\b[A-Z][a-z]{2,}\s+[a-z]+(?:ensis|oides|ifolia|iflorus|iflorum)\b',sentence)):continue
  rows.extend(extract(n,sentence,src,id,link))
  for pat,trait,val in REPRO:
   for m in re.finditer(pat,sentence,re.I):
    rows.append(dict(species=n,trait=trait,values=[val],source=src,source_taxon_id=id,source_link=link,fragment=sentence[max(0,m.start()-35):m.end()+40],measurement=None))
  # Explicit reverse order e.g. "white flowers" (exclude ray/disc and adjacent qualifiers).
  for m in re.finditer(r'\b('+alt(COL)+r')\s+(flowers?|corollas?)\b',sentence,re.I):
   frag=sentence[max(0,m.start()-40):m.end()+40]
   if re.search(r'\b(?:ray|disc|disk|male|female|staminate|pistillate|or|rather than)\b',frag,re.I):continue
   rows.append(dict(species=n,trait='flower_primary_color',values=[COL[m[1].lower()]],source=src,source_taxon_id=id,source_link=link,fragment=frag,measurement=None))
 return rows

rec={'record':'20027402','doi':'10.5281/zenodo.20027402','source_file':'ro-crate.zip','policy':'High and Medium corpus labels retained separately; curated regional species treatments only; exact binomial and treatment heading; Wikipedia/PDF OCR excluded; no inferred reproductive traits; candidates subject to roster and DB2 conflict reconciliation.'}
rows=[];counts=C.Counter();byregion=C.defaultdict(C.Counter);names=set();candnames=set()
try:
 j=requests.get('https://zenodo.org/api/records/20027402',timeout=45);j.raise_for_status();j=j.json()
 m=j['metadata'];rec.update(version=m.get('version'),license=m.get('license'),access_right=m.get('access_right'));assert m.get('access_right')=='open'
 f=next(x for x in j['files'] if x['key']==rec['source_file']);u=f['links']['self'];rec.update(url=u,expected_size=f['size'],checksum=f['checksum'])
 path=work/'corpus.zip';md=hashlib.md5();sha=hashlib.sha256();nbytes=0
 with requests.get(u,stream=True,timeout=(30,180)) as r:
  r.raise_for_status()
  with path.open('wb') as w:
   for b in r.iter_content(1<<20):
    if b:w.write(b);md.update(b);sha.update(b);nbytes+=len(b)
 rec.update(downloaded_bytes=nbytes,sha256=sha.hexdigest(),md5=md.hexdigest());assert nbytes==f['size'] and 'md5:'+md.hexdigest()==f['checksum']
 with zipfile.ZipFile(path) as z:
  labels={r['file_path']:r['confidence'] for r in csv.DictReader(io.StringIO(z.read('ConfidenceLabel.tsv').decode('utf-8-sig')),delimiter='\t')}
  rec['label_counts']=dict(C.Counter(labels.values()))
  with zipfile.ZipFile(io.BytesIO(z.read('Flore_WebFileSpecies.zip'))) as web:
   for x in web.infolist():
    if x.is_dir() or not x.filename.lower().endswith('.txt'):continue
    counts['web_text_files']+=1
    rg=x.filename.split('/')[0].removeprefix('Flore_');byregion[rg]['files']+=1
    if rg not in ('webUSA','webChina','webPakistan','webAustralia','webBrazil','webRussia'):continue
    label=labels.get(x.filename)
    if label not in ('High','Medium'):byregion[rg]['not_high_or_medium']+=1;continue
    byregion[rg]['label_'+label]+=1
    n=name_from_path(x.filename)
    if not n or x.file_size==0 or x.file_size>500000:byregion[rg]['bad_name_or_size']+=1;continue
    b=web.read(x);t=b.decode('utf-8',errors='replace')
    if '\ufffd' in t:byregion[rg]['decode_error']+=1;continue
    desc,link=get_description(n,t,rg)
    if not desc:byregion[rg]['no_valid_treatment']+=1;continue
    byregion[rg]['valid_treatments']+=1;byregion[rg]['valid_'+label]+=1;names.add(n)
    found=clean_extract(n,desc,'Turenne_v4_'+rg,x.filename,link,rg)
    if found:
     byregion[rg]['files_with_candidates']+=1;candnames.add(n)
     digest=hashlib.sha256(b).hexdigest()
     for a in found:
      a['file_sha256']=digest;a['identity_rule']='exact_binomial_and_regional_treatment_heading';a['corpus_confidence']=label
     rows.extend(found)
 rec.update(status='retrieved_and_scanned',counts=dict(counts),regions={k:dict(v) for k,v in byregion.items()},confirmed_species=len(names),candidate_species=len(candnames),candidate_rows=len(rows),by_confidence=dict(C.Counter(x['corpus_confidence'] for x in rows)),by_confidence_trait={label:dict(C.Counter(x['trait'] for x in rows if x['corpus_confidence']==label)) for label in ('High','Medium')},by_trait=dict(C.Counter(x['trait'] for x in rows)))
 path.unlink(missing_ok=True)
except Exception as e:
 rec.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
(work/'corpus_candidates.json').write_text(json.dumps(rows,ensure_ascii=False))
(out/'corpus_scan_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
if rec['status']!='retrieved_and_scanned':sys.exit(1)
