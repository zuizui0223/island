from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
import json,re
P=Path(__file__).resolve().parent
j=json.loads((P/'patches.json').read_text())
def plain(v):return v.replace('**','').replace('`','')
def put(p,new,old=None):
 if old is not None:assert p.text==plain(old),(p.text[:80],old[:80])
 assert len(p.runs)==1,(p.text[:70],len(p.runs))
 p.runs[0].text=plain(new)
def remove(p):p._p.getparent().remove(p._p)
def renum(s):return re.sub(r'\b(Figure|Fig\.) ([234])(?=[a-d]|\b)',lambda m:m[1]+' '+{'2':'4','3':'2','4':'3'}[m[2]],s)
d=Document(P/'old/01_Manuscript.docx');p=list(d.paragraphs)
assert len(p)==162 and p[51].text.startswith('H3:') and p[61].text.startswith('H1:') and p[77].text.startswith('H4:')
put(p[2],j['abs'],j['abs0'])
for i,v in enumerate(j['intro'],5):put(p[i],v)
remove(p[9])
put(p[48],j['method'],j['oldMethod'])
put(p[79],j['newH4'],j['oldH4'])
for (heading_i,body_i,remove_i),(heading,body) in zip([(83,84,[85]),(86,87,[88]),(89,90,[91,92]),(93,94,[95]),(96,97,[98])],j['disc']):
 put(p[heading_i],heading);put(p[body_i],body)
 for n in remove_i:remove(p[n])
put(p[100],j['conclusion'],j['conclusion0'])
# Retain styled runs and renumber main-figure references.
for par in d.paragraphs:
 for r in par.runs:
  new=renum(r.text)
  if new!=r.text:r.text=new
# Results H3 goes after H1/H2 and before H4.
for par in p[51:61]:p[77]._p.addprevious(par._p)
# Move the complete figure leaves (page break, heading, caption, original image).
for par in p[146:150]:p[158]._p.addprevious(par._p)
# Figure 5 updated caption/asset.
oldcap=j['cap5old'].split('** ',1)[1]
newcap=j['cap5new'].split('** ',1)[1]
put(p[159],j['cap5new'].split('**')[1].rstrip('.'))
put(p[160],newcap,oldcap)
shape=d.inline_shapes[4]
part=d.part.related_parts[shape._inline.xpath('.//a:blip')[0].get(qn('r:embed'))]
assert part.content_type=='image/png'
part._blob=(P/'MAIN_FIGURES/Figure_5.png').read_bytes()
# Header dates on both review documents, preserving templates.
def date(doc):
 for sec in doc.sections:
  for par in sec.header.paragraphs:
   for r in par.runs:r.text=r.text.replace('24 Dec 2026','25 Dec 2026')
date(d)
assert [x.text.split('.')[0] for x in d.paragraphs if x.text.startswith('Figure ') and x.style.name=='Heading 2']==[f'Figure {n}' for n in range(1,6)]
assert len(d.inline_shapes)==5
d.save(P/'01_Manuscript.docx')
s=Document(P/'old/02_Supplementary_information.docx')
for x in j['sPatches']:
 pp=[p for p in s.paragraphs if p.text==plain(x['old'])]
 assert len(pp)==1,(x['old'][:80],len(pp))
 put(pp[0],x['new'],x['old'])
date(s)
assert len(s.inline_shapes)==14 and len(s.tables)==24
s.save(P/'02_Supplementary_information.docx')
print('Results reordered, figure leaves moved, SI figure references synchronized')
