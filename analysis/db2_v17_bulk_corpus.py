"""One-pass roster-first floral/reproductive candidate extraction. No automatic evidence promotion."""
import csv,collections as C,hashlib,io,json,os,pathlib as P,re,sys,zipfile,unicodedata,requests
REC='20027402'
OUT=P.Path('db2_v17_receipt');OUT.mkdir(exist_ok=True)
ROSTER=P.Path('data/v2/staging/gbif/collected/island_species_occurrences.csv.gz')
IDS=P.Path('config/db2_frozen_h1_islands.txt')
# Never transfer private owner gaps to CI; intersect candidates with owner keys locally.
import gzip
ids=set(IDS.read_text().splitlines()); freq=C.Counter()
with gzip.open(ROSTER,'rt') as f:
 for r in csv.DictReader(f):
  if r['island_id'] in ids:freq[r['species']]+=1
assert len(ids)==4379 and len(freq)>50000
def name_from_path(path):
 stem=unicodedata.normalize('NFKC',P.PurePosixPath(path).stem).replace('_',' ').strip()
 m=re.fullmatch(r'([A-Za-z][a-zA-Z-]+) ([a-z][a-z-]+)',stem)
 return m[1].capitalize()+' '+m[2] if m else None
def treatment(n,t,region):
 lines=[l.strip() for l in t.splitlines() if l.strip()]
 if not lines:return None,None
 link=None
 if lines[0].startswith(('http://','https://')):
  link=lines.pop(0)
 # Exact focal heading required, not a filename-only association. For PDFs retain only candidate status.
 if not lines or not re.match(r'^(?:\d+\.\s*)?'+re.escape(n)+r'(?:\s|$|[,.:])',lines[0],re.I):return None,None
 lines=lines[1:]
 if not lines or lines[0].startswith('='):return None,None
 result=[]
 for l in lines:
  if re.match(r'^(?:Geographic distribution|LifeForm|Substrat|Comment|Origin|Distribution|References|Habitat|Selected references|Taxonomic notes|Conservation|Similar species|Literature cited)\s*[:.]',l,re.I):break
  if re.match(r'^\d+\.\s+[A-Z][a-z-]+\s+[a-z-]+\s',l):break
  result.append(l)
 return ' '.join(result),link
# Tube must explicitly belong to corolla/perianth, or follow its own clause immediately.
# The dimensional label is required unless a length (not width) is explicitly signalled by "tube length".
NUM=r'(\d+(?:[.,]\d+)?)\s*(?:[-–—−]|to|à|a)\s*(\d+(?:[.,]\d+)?)|(?<![\d.,])(\d+(?:[.,]\d+)?)'
MEAS=r'(?P<measure>(?:'+NUM+r'))\s*(?P<unit>mm|cm)\b'
TUBE=[
 re.compile(r'\b(?:corolla|perianth|floral)\s+tube\s*[,;:]?\s*(?:length\s*[:=]?\s*|(?:is\s+)?(?:ca\.?\s*|about\s+|approximately\s+)?)'+MEAS+r'\s*(?:long|in length|de long|de comprimento|de longitud)\b',re.I),
 re.compile(r'\b(?:corolla|perianth|floral)\s+tube\s+length\s*[:=]?\s*'+MEAS,re.I),
 re.compile(r'\b(?:corolla|perianth)\b[^.;:]{0,65}[,;:]\s*(?:the\s+)?tube\s*[:,]?\s*(?:ca\.?\s*|about\s+)?'+MEAS+r'\s*(?:long|in length)\b',re.I),
 re.compile(r'\b(?:tube\s+(?:de la\s+)?corolle|tube\s+corollin|tubo\s+(?:da|de la|de)\s+corola|tubo\s+corolino)\s*[:,]?\s*(?:de\s+|ca\.?\s*)?'+MEAS+r'\s*(?:de long|de comprimento|de longitud|longueur)\b',re.I),
]
REPRO=[
 ('self_incompatibility','SC',r'\b(?:self[- ]compatib(?:le|ility)|autocompat[ií]vel|autocompatible)\b'),
 ('self_incompatibility','SI',r'\b(?:self[- ]incompatib(?:le|ility)|autoincompat[ií]vel|autoincompatible)\b'),
 ('autonomous_selfing_capacity','autonomous',r'\b(?:autonomous|spontaneous|automatic|delayed) self[- ](?:pollination|fertili[sz]ation|ing)\b|\b(?:autonomously|spontaneously) self[- ]pollinat\w+\b'),
 ('autonomous_selfing_capacity','experiment_pending',r'\b(?:bagged|unpollinated|pollinator[- ]excluded) flowers?\b[^.;]{0,80}\b(?:set|produced?|developed?)\s+(?:fruits?|seeds?)\b'),
]
FORMS={'rotate':'open_radial','stellate':'open_radial','campanulate':'bell_campanulate','bell-shaped':'bell_campanulate','tubular':'tubular','salverform':'salverform','salver-shaped':'salverform','hypocrateriform':'salverform','funnelform':'funnel_trumpet','funnel-shaped':'funnel_trumpet','infundibuliform':'funnel_trumpet','trumpet-shaped':'funnel_trumpet','urceolate':'urn_urceolate','urn-shaped':'urn_urceolate','papilionaceous':'papilionaceous','bilabiate':'bilabiate','two-lipped':'bilabiate'}
FORM=re.compile(r'\b('+'|'.join(map(re.escape,FORMS))+r')\s+(flowers?|corollas?)\b|\b(?:corollas?|flowers?)\s*[:,]?\s*(?:\w+[, ]\s*){0,3}('+'|'.join(map(re.escape,FORMS))+r')\b',re.I)
BAD=re.compile(r'\b(?:unlike|versus|similar to|differs? from|rather than|possibly|probably|may|might|hybrids?|cultivar|not|rarely|sometimes)\b',re.I)
def cls(v):
 return next(c for m,c in [(1,'absent_or_open'),(5,'shallow'),(15,'intermediate'),(500,'deep')] if v<=m)
def extract(t):
 for sent in re.split(r'(?<=[.!?])\s+(?=[A-Z])',t):
  if len(sent)>3500 or BAD.search(sent):continue
  for pat in TUBE:
   for m in pat.finditer(sent):
    frag=sent[max(0,m.start()-45):m.end()+45]
    if re.search(r'\b(?:calyx|stamen|style|filament|spur|ray|disc|disk)\s+(?:tube\b|$)',frag,re.I):continue
    ns=re.findall(r'\d+(?:[.,]\d+)?',m['measure']); ns=[float(v.replace(',','.'))*(10 if m['unit'].lower()=='cm' else 1) for v in ns]
    lo,hi=min(ns),max(ns)
    if 0<lo<=hi<=500:
     yield 'tube_depth_class',cls(lo) if cls(lo)==cls(hi) else 'range_crosses_class',frag,lo,hi
  for m in FORM.finditer(sent):
   frag=sent[max(0,m.start()-30):m.end()+35]
   if not re.search(r'\b(?:ray|disc|disk|male|female|or)\b',frag,re.I):
    yield 'floral_form',FORMS[(m[1] or m[3]).lower()],frag,None,None
  for trait,state,pat in REPRO:
   for m in re.finditer(pat,sent,re.I):
    # candidates only: preserve sentence to review negation, experimental context, and species scope
    yield trait,state,sent[:1200],None,None
def main():
 j=requests.get('https://zenodo.org/api/records/'+REC,timeout=60);j.raise_for_status();j=j.json()
 f=next(x for x in j['files'] if x['key']=='ro-crate.zip')
 archive=P.Path(os.environ.get('CORPUS_ARCHIVE','/tmp/db2-corpus-20027402.zip'))
 if not archive.exists():
  with requests.get(f['links']['self'],stream=True,timeout=(30,180)) as r:
   r.raise_for_status()
   with archive.open('wb') as w:
    for b in r.iter_content(1<<20): w.write(b)
 md=hashlib.md5();sha=hashlib.sha256()
 with archive.open('rb') as g:
  for b in iter(lambda:g.read(1<<20),b''):md.update(b);sha.update(b)
 assert archive.stat().st_size==f['size'] and 'md5:'+md.hexdigest()==f['checksum']
 cnt=C.Counter();groups=C.defaultdict(C.Counter);keys=C.defaultdict(set)
 with zipfile.ZipFile(archive) as z,gzip.open(OUT/'candidates.jsonl.gz','wt',encoding='utf8') as w:
  labels={r['file_path']:r['confidence'] for r in csv.DictReader(io.StringIO(z.read('ConfidenceLabel.tsv').decode('utf-8-sig')),delimiter='\t')}
  for member in [x for x in z.namelist() if x.endswith(('Flore_WebFileSpecies.zip','Flore_PdfFileSpecies.zip'))]:
   # spool each nested archive to disk rather than retain hundreds of MB in memory.
   import shutil,tempfile
   with tempfile.TemporaryFile() as tmp:
    with z.open(member) as s:shutil.copyfileobj(s,tmp,1<<20)
    tmp.seek(0)
    with zipfile.ZipFile(tmp) as corpus:
     for x in corpus.infolist():
      if x.is_dir() or not x.filename.lower().endswith('.txt'):continue
      rg=x.filename.split('/')[0];g=groups[rg];cnt['files']+=1;g['files']+=1
      n=name_from_path(x.filename)
      if n not in freq:continue
      cnt['roster_files']+=1;g['roster_files']+=1
      label=labels.get(x.filename,'unlabelled')
      if label not in ('High','Medium') or not 0<x.file_size<=500000:continue
      b=corpus.read(x);t=b.decode('utf-8',errors='replace')
      if '\ufffd' in t:continue
      desc,link=treatment(n,t,rg)
      if not desc:continue
      cnt['valid_treatments']+=1;g['valid_treatments']+=1
      found=set(extract(desc))
      if not found:continue
      digest=hashlib.sha256(b).hexdigest()
      for trait,state,frag,lo,hi in sorted(found,key=str):
       row=dict(species=n,trait=trait,state=state,fragment=frag,minimum_mm=lo,maximum_mm=hi,source_archive=member,source_member=x.filename,source_url=link,corpus_confidence=label,file_sha256=digest,occurrences=freq[n],disposition='candidate_only')
       w.write(json.dumps(row,ensure_ascii=False)+'\n');cnt['candidates']+=1;g[trait]+=1;keys[trait].add(n)
 receipt=dict(doi=j.get('doi'),record=REC,sha256=sha.hexdigest(),license=j['metadata'].get('license'),fixed_islands=len(ids),roster_species=len(freq),counts=dict(cnt),by_region={k:dict(v) for k,v in groups.items()},candidate_species_by_trait={k:len(v) for k,v in keys.items()},policy='No owner data in CI. OCR and web candidates remain unadjudicated; never count as confirmed data.')
 (OUT/'summary.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
if __name__=='__main__':main()
