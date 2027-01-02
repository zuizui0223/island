"""One-pass roster-first floral/reproductive candidate extraction. No automatic evidence promotion."""
import itertools,csv,collections as C,hashlib,io,json,os,pathlib as P,re,sys,zipfile,unicodedata,requests
REC='20027402'
OUT=P.Path('db2_v20_bulk');OUT.mkdir(exist_ok=True)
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
 try:aliases,taxonomy=alias_map(freq)
 except Exception as e:aliases={};taxonomy={'status':'alias_intake_failed_exact_only','error':type(e).__name__+': '+str(e)[:400]}
 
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
      target=n if n in freq else aliases.get(n)
      if target is None:continue
      if n!=target:cnt['synonym_roster_files']+=1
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
       row=dict(species=target,source_species=n,identity_rule='exact' if n==target else 'WFO2025_unique_species_synonym',trait=trait,state=state,fragment=frag,minimum_mm=lo,maximum_mm=hi,source_archive=member,source_member=x.filename,source_url=link,corpus_confidence=label,file_sha256=digest,occurrences=freq[target],disposition='candidate_only')
       w.write(json.dumps(row,ensure_ascii=False)+'\n');cnt['candidates']+=1;g[trait]+=1;keys[trait].add(target)
 receipt=dict(taxonomy=taxonomy,doi=j.get('doi'),record=REC,sha256=sha.hexdigest(),license=j['metadata'].get('license'),fixed_islands=len(ids),roster_species=len(freq),counts=dict(cnt),by_region={k:dict(v) for k,v in groups.items()},candidate_species_by_trait={k:len(v) for k,v in keys.items()},policy='No owner data in CI. OCR and web candidates remain unadjudicated; never count as confirmed data.')
 (OUT/'summary.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
# V19: taxon-backbone aliases and broad organ-specific extraction.
from collections import defaultdict
def alias_map(roster):
 j=requests.get('https://zenodo.org/api/records/18007552',timeout=90);j.raise_for_status();j=j.json()
 fs=[f for f in j['files'] if f['key'].lower().endswith('.zip') and 'dwc_backbone' in f['key'].lower()]
 if not fs:raise RuntimeError('No backbone archive: '+str([f['key'] for f in j['files']]))
 f=min(fs,key=lambda f:f['size']);p=P.Path('/tmp/wfo-18007552.zip')
 if not p.exists():
  with requests.get(f['links']['self'],stream=True,timeout=(30,180)) as r:
   r.raise_for_status()
   with p.open('wb') as w:
    for b in r.iter_content(1<<20):w.write(b)
 h=hashlib.md5()
 with p.open('rb') as g:
  for b in iter(lambda:g.read(1<<20),b''):h.update(b)
 assert p.stat().st_size==f['size'] and 'md5:'+h.hexdigest()==f['checksum']
 name_to_ids=defaultdict(set); status_counts=C.Counter(); rank_counts=C.Counter()
 with zipfile.ZipFile(p) as z:
  member=next((n for n in z.namelist() if n.lower().endswith(('classification.txt','taxon.txt','taxa.txt','classification.csv'))),None)
  if not member:raise RuntimeError('Unknown backbone archive members '+str(z.namelist()[:20]))
  with z.open(member) as g:
   wrapper=io.TextIOWrapper(g,encoding='utf-8-sig',errors='replace'); first=wrapper.readline()
   rd=csv.DictReader(itertools.chain([first],wrapper),delimiter='\t' if '\t' in first else ',')
   fields=rd.fieldnames
   # WFO standard Darwin Core labels; require all identity/status fields.
   assert {'taxonID','acceptedNameUsageID','taxonRank','taxonomicStatus'}<=set(fields),fields
   for row in rd:
    rank=row['taxonRank'].strip().lower();rank_counts[rank]+=1
    if rank!='species':continue
    status=row['taxonomicStatus'].strip().lower();status_counts[status]+=1
    if status not in ('accepted','synonym'):continue
    n=(row.get('genus','')+' '+row.get('specificEpithet','')).strip()
    if not re.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',n):
     nm=re.match(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)(?:\s|$)',row.get('scientificName',''))
     if not nm:continue
     n=nm[1]
    ident=row['taxonID'] if status=='accepted' else row['acceptedNameUsageID']
    if ident:name_to_ids[n].add(ident)
 by_id=defaultdict(set)
 for n in roster:
  if len(name_to_ids.get(n,()))==1:by_id[next(iter(name_to_ids[n]))].add(n)
 a={}
 for n,ss in name_to_ids.items():
  if len(ss)!=1:continue
  links=by_id.get(next(iter(ss)),set())
  if len(links)==1 and n not in roster:a[n]=next(iter(links))
 rec=dict(record=18007552,doi=j.get('doi'),archive=f['key'],archive_md5=h.hexdigest(),unique_aliases=len(a),roster_unique_taxon_matches=sum(len(v) for v in by_id.values()),ambiguous_roster_taxa=sum(len(v)>1 for v in by_id.values()))
 rec.update(status_counts=dict(status_counts),rank_counts=dict(rank_counts))
 if len(a)<1000 or rec['roster_unique_taxon_matches']<10000: raise RuntimeError('Insufficient taxonomy matches: '+str(rec))
 return a,rec
old_extract=extract
# Explicit organs, adjectives or phrases only; broad candidates require owner-side evaluation.
COL={'white':'white','blanc':'white','blanche':'white','blancas':'white','branca':'white','branco':'white','cream':'white','cr[eé]me':'white','yellow':'yellow_orange','jaune':'yellow_orange','amarill[ao]':'yellow_orange','amarel[ao]':'yellow_orange','orange':'yellow_orange','red':'red_pink','rouge':'red_pink','rojo':'red_pink','vermelh[ao]':'red_pink','pink':'red_pink','rose':'red_pink','rosa':'red_pink','purple':'blue_purple','violet':'blue_purple','blue':'blue_purple','bleu':'blue_purple','azul':'blue_purple','p[uú]rpura':'blue_purple','green':'green_brown_inconspicuous','vert':'green_brown_inconspicuous','verde':'green_brown_inconspicuous'}
ORG=r'(?:flowers?|corollas?|perianths?|fleurs?|corolles?|flores?|corolas?|perianto)'
CAND=[]
def rule(trait,state,p):CAND.append((trait,state,re.compile(p,re.I)))
for term,st in COL.items():rule('flower_primary_color',st,r'\b'+ORG+r'\s*[:,;]?\s*(?:(?:is|are|usually|est|sont|de couleur|de color|de cor)\s+)?(?:'+term+r')\b')
for st,term in [('actinomorphic',r'actinomorph\w*|radially symmetric|radial symmetry'),('zygomorphic',r'zygomorph\w*|zigomorf\w*|bilaterally symmetric'),('asymmetric',r'asymmetric|asym[eé]trique|asim[eé]tric\w*')]:
 rule('floral_symmetry',st,r'\b'+ORG+r'\s*[:,;]?\s*(?:is\s+|are\s+|usually\s+)?(?:'+term+r')\b')
for st,term in [('solitary',r'solitary|solitaires?|solitari[ao]s?'),('raceme_spike_panicle',r'racemes?|panicles?|spikes?|grappes?|panicules?|racimos?|pan[ií]culas?|espigas?'),('umbel_corymb',r'umbels?|corymbs?|ombelles?|corymbes?|umbelas?|corimbos?'),('composite_display',r'capitula|capitulum|capitules?|cap[ií]tulos?')]:
 rule('inflorescence_display',st,r'\b(?:inflorescences?|'+ORG+r')\s*[:,;]?\s*(?:are\s+|in\s+|en\s+|em\s+|arranged in\s+|borne in\s+)?(?:'+term+r')\b')
for st,term in [('predominantly_selfing',r'predominantly self[- ]pollinat\w*|predominantly selfing|mainly selfing'),('predominantly_outcrossing',r'predominantly outcrossing|mainly outcrossing'),('obligate_selfing',r'obligately self[- ]pollinating|obligate selfing'),('mixed_mating',r'mixed mating system')]:
 rule('mating_system',st,r'\b(?:'+term+r')\b')
rule('cleistogamy','facultative',r'\b(?:both chasmogamous and cleistogamous|chasmogamous and cleistogamous flowers|facultative cleistogamy)\b')
rule('cleistogamy','obligate',r'\b(?:obligately cleistogamous|obligate cleistogamy|exclusively cleistogamous)\b')
rule('cleistogamy','cleistogamy_pending',r'\bcleistogamous flowers\b')
rule('autonomous_selfing_capacity','autonomous_review',r'\b(?:autogamous|self[- ]pollinating|autogam\w*|autof[eé]cond\w*)\b')
rule('tube_depth_class','free_petals_pending',r'\b(?:petals|p[eé]tales|p[eé]talos)\s*[:,;]?\s*(?:are\s+|sont\s+|son\s+)?(?:free|libres|livres)\b')
rule('tube_depth_class','no_tube_pending',r'\b(?:corolla|perianth|corolle|corola)\s*(?:is\s+)?(?:without (?:a )?tube|tube absent|sans tube|sin tubo|sem tubo)\b')
SIZE=re.compile(r'\b'+ORG+r'\s*[:,;]?\s*(?:are\s+|is\s+|c\.\s*|ca\.\s*)?'+MEAS+r'\s*(?:in diameter|diameter|across|wide|de diam[eè]tre|de di[aá]metro)\b',re.I)
def extract(t):
 yield from old_extract(t)
 for trait,st,pat in CAND:
  for m in pat.finditer(t):
   frag=t[max(0,m.start()-40):m.end()+50]
   # explicit mention only; include all remaining context for review, not automatic state assignment
   if not BAD.search(frag):yield trait,st,frag,None,None
 for m in SIZE.finditer(t):
  ns=[float(v.replace(',','.'))*(10 if m['unit'].lower()=='cm' else 1) for v in re.findall(r'\d+(?:[.,]\d+)?',m['measure'])]
  if ns and 0<min(ns)<=max(ns)<=500:yield 'flower_size_class','diameter_pending',t[max(0,m.start()-45):m.end()+45],min(ns),max(ns)

# V20: broad bilingual/multilingual clause retrieval; keep raw spans and competing claims.
# Unlike V19, the anchor can precede or follow its descriptor, and verb-less flora clauses count.
OLD19=extract
EXTRA=[]
def extra(trait,state,terms,organs):
 d=r'(?:'+terms+r')';o=r'(?:'+organs+r')'
 # Allow limited descriptors between organ and state, not another sentence; retain the full clause.
 for p in [r'\b'+o+r'\b[^.;:!?]{0,55}?\b'+d+r'\b',r'\b'+d+r'\b\s+(?:'+o+r')\b']:
  EXTRA.append((trait,state,re.compile(p,re.I)))
O=r'flowers?|corollas?|fleurs?|corolles?|flores?|corolas?|bl[uü]ten|bl[üu]tenkronen|fiori|цветки|венчик'
for st,term in [('open_radial',r'rotate|stellate|wheel.shaped|star.shaped|rotat[aeo]s?|estrellad[ao]s?|[eé]toil[eé]es?'),('bell_campanulate',r'campanulat\w*|campanulad\w*|bell.shaped|en cloche|glockenf[oö]rmig'),('tubular',r'tubular|tubuleu(?:x|se)s?|tubulos[ao]s?|r[oö]hrenf[oö]rmig|tubiform\w*'),('funnel_trumpet',r'infundibul\w*|funnel.shaped|funnelform|trumpet.shaped|en entonnoir|trichterf[oö]rmig'),('salverform',r'salverform|salver.shaped|hypocrater\w*|hypocrat[eé]riform\w*'),('urn_urceolate',r'urceolat\w*|urceolad\w*|urn.shaped|urc[eé]ol[eé]es?'),('bilabiate',r'bilabiat\w*|bilabiad\w*|bilabi[eé]es?|two.lipped|2.lipped|zweilippig'),('papilionaceous',r'papilionac\w*|papilionad\w*|papilion[eé]es?')]:
 extra('floral_form',st,term,O)
for st,term in [('actinomorphic',r'actinomorph\w*|actinomorf\w*|actinomórf\w*|radial(?:ly symmetrical| symmetry)|regular|r[eé]guli[eè]r\w*|radi[äa]rsymmetrisch|радиальн\w*'),('zygomorphic',r'zygomorph\w*|zigomorf\w*|zigomórf\w*|bilateral(?:ly symmetrical| symmetry)|irregular|irr[eé]guli[eè]r\w*|zygomorphisch|зигоморф\w*')]:
 extra('floral_symmetry',st,term,O)
for term,st in COL.items():extra('flower_primary_color',st,term,O)
for st,term in [('solitary',r'solitary|solitaires?|solitari[ao]s?|einzeln'),('raceme_spike_panicle',r'racemes?|racemose|panicles?|paniculate|spikes?|spicate|grappes?|panicules?|racimos?|pan[ií]culas?|espigas?|rispen|trauben|[äa]hren'),('umbel_corymb',r'umbels?|umbellate|corymbs?|corymbose|ombelles?|corymbes?|umbelas?|corimbos?|dolden'),('composite_display',r'capitula|capitulum|capitules?|cap[ií]tulos?|flower heads?|k[oö]pfchen'),('few_flowered',r'(?:few|[2-5])[- ]flowered|pauciflor\w*|pauciflore\w*')]:
 extra('inflorescence_display',st,term,r'inflorescences?|inflorescencias?|infloresc[eê]ncias?|bl[uü]tenst[aä]nde|цветки|flowers?|fleurs?|flores?')
# Reproductive statements are never automatically assigned; preserve explicit wording and qualifiers.
for trait,state,term in [
 ('self_incompatibility','SC',r'self[- ]fertile|self[- ]compatib\w*|self[- ]fertility|autofertile|autocompat\w*|autof[eé]rtil\w*|selbstfertil|selbstkompatibel|самосовместим\w*'),
 ('self_incompatibility','SI',r'self[- ]sterile|self[- ]incompatib\w*|self[- ]sterility|autost[eé]rile|autoincompat\w*|selbststeril|selbstinkompatibel|самонесовместим\w*'),
 ('autonomous_selfing_capacity','experiment_pending',r'(?:bagged|bagging|pollinator.exclusion|without pollinat\w*|in the absence of pollinat\w*|spontaneous self\w*|autonomous self\w*|ensach\w*|autopollinisat\w*|autopoliniz\w*)'),
 ('mating_system','mating_review',r'outcross\w*|self.fertil\w*|selfing|autogam\w*|allogam\w*|autof[eé]cond\w*|autofecund\w*'),
 ('herkogamy','herkogamy_review',r'herkogam\w*|approach herkogamy|reverse herkogamy'),
 ('dichogamy','dichogamy_review',r'protandr\w*|protogyn\w*|protogin\w*'),
 ('cleistogamy','cleistogamy_pending',r'cleistogam\w*|cl[eé]istogam\w*|kleistogam\w*')]:
 EXTRA.append((trait,state,re.compile(r'\b(?:'+term+r')\b',re.I)))
# Expanded measurement notation (including 5–8 mm, 5 mm long, 1.2 × 2 cm only when length explicit).
TUBE20=re.compile(r'\b(?:corolla\s*tube|perianth\s*tube|tube\s*(?:de la |of the )?coroll[ae]|tubo\s*(?:de la |da |de )?corola|kronr[oö]hre|bl[uü]tenr[oö]hre)\b\s*[,;:]?\s*(?:(?:length|longueur|longitud|comprimento)\s*[:=]?\s*)?(?:ca\.?\s*|c\.\s*|de\s*|about\s*)?'+MEAS+r'(?:\s*(?:long|in length|de long|de comprimento|de longitud|l[aä]nge))?',re.I)
def extract(t):
 seen=set()
 for x in OLD19(t):
  if x not in seen:seen.add(x);yield x
 for trait,state,pat in EXTRA:
  for m in pat.finditer(t):
   frag=t[max(0,m.start()-100):m.end()+100]
   if len(frag)>550:continue
   # Never suppress conflicting claims in V20; review explicitly.
   x=(trait,state,frag,None,None)
   if x not in seen:seen.add(x);yield x
 for m in TUBE20.finditer(t):
  frag=t[max(0,m.start()-100):m.end()+100]
  vals=[float(v.replace(',','.'))*(10 if m['unit'].lower()=='cm' else 1) for v in re.findall(r'\d+(?:[.,]\d+)?',m['measure'])]
  if vals and 0<min(vals)<=max(vals)<=500:
   # Length not always explicit, so keep as unresolved candidate.
   x=('tube_depth_class','dimension_pending',frag,min(vals),max(vals))
   if x not in seen:seen.add(x);yield x

if __name__=='__main__':main()

