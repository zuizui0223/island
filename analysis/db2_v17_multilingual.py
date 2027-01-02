"""Expand flora corpus recall in multilingual organ-local clauses.
All outputs remain candidate-only, including unlabeled tube dimensions.
"""
import pathlib as P,re
import db2_v17_bulk_corpus as b
b.OUT=P.Path('db2_v17_multilingual');b.OUT.mkdir(exist_ok=True)
previous=b.extract
old_treatment=b.treatment
def treatment(n,t,region):
 desc,link=old_treatment(n,t,region)
 if desc:return desc,link
 if region!='Flore_webBrazil':return None,None
 # Exact heading in first 5 nonempty lines, then controlled description only.
 lines=[x.strip() for x in t.splitlines() if x.strip()]
 if not any(re.match('^'+re.escape(n)+r'(?:\s|$|[,.:])',x,re.I) for x in lines[:5]):return None,None
 link=next((x for x in lines[:5] if x.startswith(('http://','https://'))),None)
 j=next((i for i,x in enumerate(lines) if x.startswith('Description controlled:')),None)
 if j is None:return None,None
 out=[]
 for x in lines[j:]:
  if re.match(r'^(?:Distribution|References|Description free|LifeForm|Comment|Habitat)\s*[:.]',x,re.I):break
  out.append(x)
 return ' '.join(out),link
# Local clause window, not an entire treatment / sentence, to avoid unrelated qualifiers.
ORGAN=r'(?:corolla|perianth|corolle|corola|perigonio|perigonium|p[eé]rianthe)'
TUB=r'(?:tube|tubo|tubus)'
N=r'(?<![\d.,–—−-])(\d+(?:[.,]\d+)?)\s*(?:[-–—−]|to|à|a)?\s*(\d+(?:[.,]\d+)?)?\s*(mm|cm)\b'
ORG_TUBE=r'(?:(?:'+ORGAN+r')\s+(?:'+TUB+r')|(?:'+TUB+r')\s+(?:de\s+(?:la\s+)?|da\s+|del\s+)?(?:'+ORGAN+r')|tubo corolino|tube corollin)'
COROLLA_CONTEXT=re.compile(r'\b'+ORGAN+r'\b[^.!?;]{0,120}(?:[,;:]\s*)?\b'+TUB+r'\b[^.!?;\d]{0,25}?'+N,re.I)
TUBE_DIRECT=re.compile(r'\b'+ORG_TUBE+r'\s*[,;:]?\s*(?:length\s*[:=]?\s*|long(?:ueur)?\s*[:=]?\s*|comprimento\s*[:=]?\s*|longitud\s*[:=]?\s*|(?:is|de|ca\.?|about|approximately|c\.?)\s+){0,2}'+N,re.I)
WIDTH=re.compile(r'^\s*(?:wide|width|diam(?:eter)?\b|across|broad|largeur|larg(?:ura|o)|ancho|d[ií]ametro|×|x\s*\d)',re.I)
ORGAN_SWITCH=re.compile(r'\b(?:calyx|c[aá]lice|calice|stamen|style|stigma|filament|spur|[ée]peron|ray|disc|disk|ovary)\b',re.I)
FORM_MAP={
 'tubulaire':'tubular','tubulosa':'tubular','tubular':'tubular','tubiforme':'tubular','tubuleuse':'tubular',
 'campanulée':'bell_campanulate','campanulada':'bell_campanulate','campanuliforme':'bell_campanulate',
 'infundibuliforme':'funnel_trumpet','infundibulada':'funnel_trumpet','en entonnoir':'funnel_trumpet',
 'rotate':'open_radial','rotacée':'open_radial','rotácea':'open_radial','rotada':'open_radial','étoilée':'open_radial',
 'urcéolée':'urn_urceolate','urceolada':'urn_urceolate','urceolée':'urn_urceolate',
 'bilabiée':'bilabiate','bilabiada':'bilabiate','bilabié':'bilabiate','papilionacée':'papilionaceous','papilionácea':'papilionaceous',
 'hypocrateriforme':'salverform','hipocrateriforme':'salverform'
}
FP=re.compile(r'\b(?:corolle|corola|fleur|flor|flores|fleurs)\b\s*[:;,]?\s*(?:est\s+|é\s+|es\s+|de forme\s+|forma\s+)?('+'|'.join(map(re.escape,FORM_MAP))+r')\b',re.I)
SCP=[('SI',r'\b(?:auto[- ]?incompatib(?:le|les|ilidade|ilidad|ilité)|auto[- ]?incompat[ií]vel|auto[- ]?st[eé]rile|auto[- ]?est[eé]ril)\b'),('SC',r'\b(?:auto[- ]?compatib(?:le|les|ilidade|ilidad|ilité)|auto[- ]?compat[ií]vel)\b')]
BAD=re.compile(r'\b(?:unlike|versus|similar to|differs? from|rather than|possibly|probably|hybrids?|cultivar|not|rarely|sometimes|non|pas|contrairement|raramente|ocasionalmente|excepto|sauf)\b',re.I)
def extract(t):
 yield from previous(t)
 # Segment at semicolons and sentence boundaries; retain enough adjacent context for tube organ attribution.
 for pat in (TUBE_DIRECT,COROLLA_CONTEXT):
  for m in pat.finditer(t):
   frag=t[max(0,m.start()-35):m.end()+50]
   if BAD.search(frag) or ORGAN_SWITCH.search(m.group()):continue
   if WIDTH.search(t[m.end():m.end()+30]):continue
   lo=float(m.group(1).replace(',','.'));hi=float((m.group(2) or m.group(1)).replace(',','.'))
   if m.group(3).lower()=='cm':lo*=10;hi*=10
   lo,hi=min(lo,hi),max(lo,hi)
   if not 0<lo<=hi<=500:continue
   state=b.cls(lo) if b.cls(lo)==b.cls(hi) else 'range_crosses_class'
   # Ambiguous dimensions remain pending even if numbers lie in one bin.
   if not re.match(r'\s*(?:long\b|in length|de long|de comprimento|de longitud|longueur)',t[m.end():],re.I) and not re.search(r'length|longueur|comprimento|longitud',m.group(),re.I):
    state='dimension_pending'
   yield 'tube_depth_class',state,frag,lo,hi
 for m in FP.finditer(t):
  frag=t[max(0,m.start()-25):m.end()+30]
  if not BAD.search(frag):yield 'floral_form',FORM_MAP[m.group(1).lower()],frag,None,None
 for state,pat in SCP:
  for m in re.finditer(pat,t,re.I):
   frag=t[max(0,m.start()-80):m.end()+80]
   if not BAD.search(frag):yield 'self_incompatibility',state,frag,None,None
b.extract=extract;b.treatment=treatment
if __name__=='__main__':b.main()
