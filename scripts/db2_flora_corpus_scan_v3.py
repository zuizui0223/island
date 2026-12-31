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
def name_from_path(path):
 stem=unicodedata.normalize('NFKC',P.PurePosixPath(path).stem)
 # Source is segmented by taxonomic name. Accept exact binomial tokens only, not ambiguous rank.
 stem=stem.replace('_',' ').strip()
 stem=re.sub(r'^\d+[ ._-]+','',stem)
 if re.search(r'\b(?:subsp|ssp|var|forma|hybrid)\b|[×]',stem,re.I):return None
 m=re.match(r'^([A-Z][a-zA-Z-]+)\s+([a-z][a-z-]+)(?:\s|$|[.,(])',stem)
 if not m:return None
 return m[1]+' '+m[2]
rec={'record':'18863867','doi':'10.5281/zenodo.18863867','source_file':'Flore_PdfFileSpecies.zip'}
rows=[];samples=[];counts=C.Counter();names=set();allnames=set();candidate_names=set();conf=C.Counter()
try:
 j=requests.get('https://zenodo.org/api/records/18863867',timeout=45);j.raise_for_status();j=j.json()
 m=j['metadata'];rec.update(version=m.get('version'),license=m.get('license'),access_right=m.get('access_right'));assert m.get('access_right')=='open'
 f=next(x for x in j['files'] if x['key']==rec['source_file']);u=f['links']['self'];rec.update(url=u,expected_size=f['size'],checksum=f['checksum'])
 path=work/'species.zip';md=hashlib.md5();sha=hashlib.sha256();nbytes=0
 with requests.get(u,stream=True,timeout=(30,120)) as r:
  r.raise_for_status()
  with path.open('wb') as w:
   for b in r.iter_content(1<<20):
    if b:w.write(b);md.update(b);sha.update(b);nbytes+=len(b)
 rec.update(downloaded_bytes=nbytes,sha256=sha.hexdigest(),md5=md.hexdigest());assert nbytes==f['size'] and 'md5:'+md.hexdigest()==f['checksum']
 with zipfile.ZipFile(path) as z:
  files=[x for x in z.infolist() if not x.is_dir()];rec['archive_files']=len(files);rec['suffixes']=dict(C.Counter(P.PurePosixPath(x.filename).suffix.lower() for x in files))
  rec['examples']=[x.filename for x in files[:30]]
  for i,x in enumerate(files):
   if P.PurePosixPath(x.filename).suffix.lower() not in ('.txt','.text','.xml','.html','.htm'):continue
   counts['text_files']+=1
   if x.file_size>500000 or x.file_size==0:counts['empty_or_large']+=1;continue
   b=z.read(x);t=b.decode('utf-8',errors='replace')
   if len(samples)<40 and (i%max(1,len(files)//30)==0 or len(samples)<5):samples.append({'path':x.filename,'sample':t[:1200]})
   n=name_from_path(x.filename)
   if not n:counts['unparsed_filename']+=1;continue
   allnames.add(n)
   if '\ufffd' in t[:min(2000,len(t))]:counts['decode_replacement']+=1;continue
   # exact binomial in opening text ties OCR evidence to the filename; no fuzzy propagation
   if not re.search(r'(?<![A-Za-z])'+re.escape(n).replace(r'\ ',r'\s+')+r'(?![A-Za-z-])',t[:1800],re.I):counts['name_not_confirmed_in_opening']+=1;continue
   names.add(n);counts['name_confirmed']+=1
   t=' '.join(t.split())
   src='Turenne_v3_species_ocr';link='https://doi.org/10.5281/zenodo.18863867'
   found=extract(n,t,src,x.filename,link)+extra(n,t,src,x.filename,link)
   if found:
    candidate_names.add(n);counts['files_with_candidates']+=1
    digest=hashlib.sha256(b).hexdigest()
    for a in found:
     a['file_sha256']=digest
     a['identity_rule']='binomial_filename_plus_opening_text'
    rows.extend(found)
 rec.update(status='retrieved_and_scanned',counts=dict(counts),parsed_filename_species=len(allnames),confirmed_species=len(names),candidate_species=len(candidate_names),candidate_rows=len(rows),by_trait=dict(C.Counter(x['trait'] for x in rows)))
 path.unlink(missing_ok=True)
except Exception as e:rec.update(status='failed',error=type(e).__name__+': '+str(e)[:400])
(work/'corpus_candidates.json').write_text(json.dumps(rows,ensure_ascii=False))
(work/'corpus_samples.json').write_text(json.dumps(samples,ensure_ascii=False))
(out/'corpus_scan_receipt.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
