import json
from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
P=Path(__file__).parent
j=json.loads((P/'patches.json').read_text())
def plain(s):return s.replace('**','').replace('`','')
def replace(d,old,new):
 matches=[p for p in d.paragraphs if p.text==plain(old)]
 assert len(matches)==1,(old[:90],len(matches))
 p=matches[0]
 assert len(p.runs)==1, (old[:60], len(p.runs))
 p.runs[0].text=plain(new)
d=Document(P/'old/01_Manuscript.docx')
for r in j['patches']:replace(d,r['old'],r['new'])
old=j['capold'].split('** ',1)[1]
new=j['capnew'].split('** ',1)[1]
replace(d,old,new)
assert len(d.inline_shapes)==5
shape=d.inline_shapes[1]
blip=shape._inline.xpath('.//a:blip')[0]
rid=blip.get(qn('r:embed'))
part=d.part.related_parts[rid]
assert part.content_type=='image/png',part.content_type
part._blob=(P/'MAIN_FIGURES/Figure_2.png').read_bytes()
for sec in d.sections:
 for par in sec.header.paragraphs:
  for r in par.runs:r.text=r.text.replace('22 Dec 2026','24 Dec 2026')
d.save(P/'01_Manuscript.docx')
s=Document(P/'old/02_Supplementary_information.docx')
replace(s,j['siold'],j['sinew'])
assert len(s.inline_shapes)==14 and len(s.tables)==24
for sec in s.sections:
 for par in sec.header.paragraphs:
  for r in par.runs:r.text=r.text.replace('22 Dec 2026','24 Dec 2026')
s.save(P/'02_Supplementary_information.docx')
print('Replaced',len(j['patches']),'main paragraphs, caption, figure 2 and SI inference note; all other assets retained')
