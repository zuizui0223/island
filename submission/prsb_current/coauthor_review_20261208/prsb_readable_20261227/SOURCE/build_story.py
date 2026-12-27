from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
from copy import deepcopy
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
import re,hashlib,json,os
P=Path(__file__).parent
O=Path(os.environ.get('PRSB_BASE_DIR','/tmp/dec27'))
out=P/'REVIEWER_FILES';out.mkdir(exist_ok=True)
# Base templates are hash-verified copies of the preceding package.
def settext(p,t):
    if p.runs:
        p.runs[0].text=t
        for r in p.runs[1:]:r.text=''
    else:p.add_run(t)
def md_blocks(s):return [x.strip() for x in s.strip().split('\n\n') if x.strip() and x.strip()!='---']
def between(s,a,b):return s[s.index(a)+len(a):s.index(b,s.index(a)+len(a))].strip()
def makep(doc,txt,style):
    p=doc.add_paragraph(txt,style=style)
    return p._p
def remove(x):
    if x.getparent() is not None:x.getparent().remove(x)
def insert_before(anchor,els):
    for el in els:anchor.addprevious(el)
def totext(b):return re.sub(r'^#+\s+','',b)
# Refine two scope-specific phrases and caption wording, without altering results.
m=(P/'MANUSCRIPT.md').read_text()
m=m.replace('predicted self-compatibility increased','predicted prevalence of self-compatible species increased',1).replace('In tropical floras, radial symmetry increased from 60%','In tropical floras, predicted radial prevalence increased from 60%',1).replace('In northern midlatitudes, floral accessibility also corresponds to the richness of the native bee community at comparable isolation.','In northern midlatitudes, shallow/open flowers are more prevalent on islands with fewer native bee species at comparable isolation.').replace('H4: fewer bees correspond to more shallow/open flowers in northern midlatitudes','H4: fewer native bee species correspond to more shallow/open flowers in northern midlatitudes').replace('is lower at higher reproductive trait scores.','is lower at higher reproductive assurance and accessibility scores.')
# Main document: preserve existing results, methods, citations, native styles and six embedded figure binaries.
d=Document(O/'01_Manuscript.docx');ps=d.paragraphs
settext(ps[2],between(m,'## Abstract','**Keywords:**'))
for p,t in zip(ps[5:10],md_blocks(between(m,'## Introduction','## Materials and Methods')),strict=True):settext(p,t)
settext(ps[21],next(b for b in md_blocks(m) if b.startswith('The consistent coastline geometry')))
settext(ps[53],next(b for b in md_blocks(m) if b.startswith('Appendices S10, S14 and S17 describe')))
settext(ps[79],next(totext(b) for b in md_blocks(m) if b.startswith('### H4: fewer native bee')))
disc=md_blocks(between(m,'## Discussion','### Scope and outlook'))
new=[]
for b in disc:
    template=ps[84] if b.startswith('### ') else ps[85]
    el=deepcopy(template._p);q=Paragraph(el,d);settext(q,totext(b));new.append(el)
insert_before(ps[94]._p,new)
for p in ps[84:94]:remove(p._p)
settext(ps[97],between(m,'## Conclusion','## References'))
for i in range(6):
    block=next(b for b in md_blocks(m) if b.startswith(f'**Figure {i+1}.'))
    title,cap=block[2:].split('** ',1)
    settext(ps[145+4*i],title.rstrip('.'))
    settext(ps[146+4*i],cap)
# Match source caption title exactly (paragraph style supplies no trailing full stop).
assert len(d.inline_shapes)==6
d.core_properties.author='';d.core_properties.last_modified_by='';d.save(out/'01_Manuscript.docx')
(P/'MANUSCRIPT.md').write_text(m.rstrip()+'\n')
# SI: reassemble old Word blocks, maintaining native tables, figure artwork and rich text.
s=(P/'SUPPLEMENTARY_INFORMATION.md').read_text();old=Document(O/'02_Supplementary_information.docx');ps=old.paragraphs
body=old.element.body
allnodes=list(body);pos={id(x):i for i,x in enumerate(allnodes)}
def rng(a,b):return allnodes[pos[id(ps[a]._p)]:pos[id(ps[b]._p)]]
starts={1:5,2:25,3:51,4:71,5:110,6:131,7:147,8:164,9:211,10:229,11:236,12:239,13:248,14:250,15:269,16:273,17:283,18:297}
sections={n:rng(starts[n],starts[n+1]) for n in range(1,18)}
# Reuse frozen text/table elements for unaffected sections; apply approved concise prose to shortened sections.
def section(n):
    match=re.search(rf'^## Appendix S{n}\..*?(?=^## Appendix S\d+\.|^# \d+\.|\Z)',s,re.M|re.S)
    assert match,n
    return md_blocks(match.group())
def para(txt,style='Normal'):return makep(old,txt,style)
def heading(n):return para(totext(section(n)[0]),'Heading 2')
def tail(n,prefix):
    blocks=section(n);i=next(i for i,b in enumerate(blocks) if b.startswith(prefix))
    return [para(totext(b),'Heading 3' if b.startswith('### ') else 'Normal') for b in blocks[i:]]
def newshort(n):return [heading(n)]+[para(totext(b),'Heading 3' if b.startswith('### ') else 'Normal') for b in section(n)[1:] if not b.startswith('|')]
sections[3]=rng(51,62)+tail(3,'### S3.1')
sections[8]=rng(164,191)+tail(8,'### S8.6')
for n in [10,13,17]:sections[n]=newshort(n)
# preserve original matched-results table and moderation table, including their editable values.
b=section(16);table=next(t._tbl for t in old.tables if t.cell(0,0).text.startswith('Adjustment and original family'))
sections[16]=[heading(16),para(b[1]),para(totext(b[2]),'Heading 4'),table,para(b[-1])]
b=section(7);table7=next(t._tbl for t in old.tables if t.cell(0,0).text.startswith('Frozen family / trait'))
sections[7]=[heading(7)]
for t in b[1:]:
    if t.startswith('|'):sections[7].append(table7)
    else:sections[7].append(para(totext(t),'Heading 3' if t.startswith('### ') else 'Normal'))
# Hierarchy: seven topic headings, old appendix/table IDs retained to avoid breaking archive references.
groups=[('1. Study system and geographic data',[1,12]),('2. Trait database construction and validation',[2]),('3. H1 — Reproductive assurance',[3,11,15]),('4. H2 — Floral accessibility and trait combinations',[4,8,9,16,13]),('5. H3 — Experimental pollen limitation',[5,6]),('6. H4 — Native bee richness and floral architecture',[14,10,17]),('7. Interpretation, data access and supplementary figures',[7])]
intro=next(b for b in md_blocks(s) if b.startswith('The seven sections'))
intro+=' The complete prior supplementary text and archived Figures S2 and S10 are in REVIEWER_DATA.zip; original figure identifiers are retained.'
settext(ps[2],intro)
s=s.replace(next(b for b in md_blocks(s) if b.startswith('The seven sections')),intro,1)
# Retain all analytical figures except the duplicated Direct slopes (also in S11) and the older conceptual schematic.
archive_imgs={}
for idx,p in [(2,303),(10,334)]:
    r=ps[p]._p.xpath('.//a:blip')[0].get(qn('r:embed'));archive_imgs[f'Archived_Figure_S{idx}.png']=old.part.related_parts[r].blob
cap2=ps[302].text
cap10=ps[332].text+' '+ps[333].text.replace('appears in Figure 5','appears in Figure 6')
# Figures S1..S14: Keep 12 figures with original ID; caption blocks remain contiguous.
figblocks={1:rng(298,301),3:rng(305,308),4:rng(309,312),5:rng(313,316),6:rng(316,319),7:rng(320,323),8:rng(323,326),9:rng(327,330),11:rng(338,341),12:rng(341,344),13:rng(345,348),14:rng(349,352) if len(ps)>352 else [ps[i]._p for i in range(349,352)]}
# Fix draft wording and heading hierarchy. Use one page per figure when larger; pair compact figures if room.
seq=[ps[i]._p for i in [0,1,2]]
for label,ids in groups:
    seq.append(para(label,'Heading 1'))
    for n in ids:
        block=sections[n]
        for el in block:
            if el.tag==qn('w:p'):
                q=Paragraph(el,old)
                if q.style.name=='Heading 1':q.style='Heading 2'
                elif q.style.name=='Heading 2' and not q.text.startswith('Appendix S'):q.style='Heading 3'
                elif q.style.name=='Heading 3' and q.text.startswith('Table S'):q.style='Heading 4'
        seq.extend(block)
# Attach appendix S18 and figures, not old redundant heading or explanation.
seq.append(para('Appendix S18. Supplementary figures','Heading 2'))
seq.append(para('Figures S2 and S10 are in the complete supplementary record accompanying REVIEWER_DATA.zip. Figure S11 includes the Direct-only contrasts shown in S2. The remaining figures retain their original identifiers.'))
for n,els in figblocks.items():
    # Reuse old break before the larger figures; do not force a separate page for small partner figures.
    if n in (1,3,4,5,7,9,11,13,14):
        seq.append(deepcopy(ps[297]._p))
    seq.extend(els)
# Remove old body contents (including temporary paragraphs) and insert new sequence before section properties.
for el in list(body):
    if el.tag!=qn('w:sectPr'):remove(el)
for el in seq:body.insert(len(body)-1,el)
# Keep compact tables' header with initial row; preserve editable tables.
for t in old.tables:
    trPr=t.rows[0]._tr.get_or_add_trPr()
    if not trPr.xpath('./w:tblHeader'):
        from docx.oxml import OxmlElement
        trPr.append(OxmlElement('w:tblHeader'))
for p in old.paragraphs:
    if p.style.name.startswith('Heading'):p.paragraph_format.keep_with_next=True
    if p._p.xpath('.//w:drawing'):p.paragraph_format.keep_with_next=False
old.core_properties.author='';old.core_properties.last_modified_by='';old.save(out/'02_Supplementary_information.docx')
assert len(old.inline_shapes)==12, len(old.inline_shapes)
# Full original text and two supplementary figure displays remain directly accessible with the aggregate package.
# Keep existing payload intact, regenerate checksum manifest to cover the additions.
zsrc=O/'REVIEWER_DATA.zip';zdst=out/'REVIEWER_DATA.zip'
with ZipFile(zsrc) as z:
    files={n:z.read(n) for n in z.namelist()}
manifest=json.loads(files['SHA256SUMS.json'])
print('manifest format',type(manifest),list(manifest)[:3])
files['COMPLETE_SUPPLEMENTARY_RECORD.md']=(O/'SUPPLEMENTARY_INFORMATION.md').read_bytes()
files.update(archive_imgs)
files['Archived_figure_captions.md']=f'# Supplementary figures retained separately\n\n**Figure S2. Direct-only trait responses.** {cap2}\n\n**Figure S10. Constraint–response triangle and inferential boundary.** {cap10}\n'.encode()
files['README.md']+=b'\n\nReadability revision: COMPLETE_SUPPLEMENTARY_RECORD.md preserves the original supplementary text. Archived_Figure_S2.png and Archived_Figure_S10.png retain the two figures moved from the compact SI; see Archived_figure_captions.md. The underlying data and model files are unchanged.\n'
if isinstance(manifest,dict) and all(isinstance(v,str) for v in manifest.values()):
    files['SHA256SUMS.json']=(json.dumps({n:hashlib.sha256(c).hexdigest() for n,c in sorted(files.items()) if n!='SHA256SUMS.json'},indent=2)+'\n').encode()
else:raise ValueError('unexpected checksum manifest')
with ZipFile(zdst,'w',ZIP_DEFLATED) as z:
    for n,c in files.items():z.writestr(n,c)
# Record archive placement in Markdown; preserve reference IDs.
s=s.replace('## Appendix S18. Supplementary figure captions','## Appendix S18. Supplementary figure captions\n\nFigures S2 and S10 are retained in REVIEWER_DATA.zip with their captions; Figure S11 includes the Direct-only contrasts shown in S2. Other supplementary figures retain their original identifiers.')
(P/'SUPPLEMENTARY_INFORMATION.md').write_text(s.rstrip()+'\n')
print('Main',len(d.paragraphs),len(d.inline_shapes),'SI',len(old.paragraphs),len(old.tables),len(old.inline_shapes),'ZIP',len(files))
