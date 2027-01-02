"""Render review manuscripts; requires pandoc, python-docx, LibreOffice and matplotlib."""
import pathlib,subprocess,re,os,sys
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml.ns import qn
P=pathlib.Path(__file__).resolve().parent; os.chdir(P)
out=P/'REVIEWER_FILES';out.mkdir(exist_ok=True)
# Reference DOCX created from native Word styles; separate figure files also included.
d=Document();sec=d.sections[0];sec.page_width=Inches(8.27);sec.page_height=Inches(11.69);sec.top_margin=sec.bottom_margin=Inches(.8);sec.left_margin=sec.right_margin=Inches(.8)
for sty in d.styles:
 if sty.type in (1,2):
  sty.font.name='Times New Roman';sty.font.size=Pt(11);sty.font.color.rgb=RGBColor(0,0,0)
  if sty._element.rPr is not None and sty._element.rPr.rFonts is not None:
   for k in ('asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme'):
    a=qn('w:'+k)
    if a in sty._element.rPr.rFonts.attrib:del sty._element.rPr.rFonts.attrib[a]
d.styles['Normal'].paragraph_format.line_spacing=1.08;d.styles['Normal'].paragraph_format.space_after=Pt(6)
for name,size in [('Title',18),('Heading 1',15),('Heading 2',13),('Heading 3',11)]:
 d.styles[name].font.size=Pt(size);d.styles[name].font.bold=True
ref=P/'reference.docx';d.save(ref)
for source,base in [('MANUSCRIPT.md','01_Manuscript'),('SUPPLEMENTARY_INFORMATION.md','02_Supplementary_information')]:
 s=(P/source).read_text()
 # A blank line is required before each pipe-table.
 s=re.sub(r'(?m)(?<!\n\n)\n(?=\|[^\n]+\|\n\| *---)', '\n\n', s)
 if source=='MANUSCRIPT.md':
  # Figure captions are retained as text; insert the plot after its caption.
  s=re.sub(r'(?m)^(\*\*Figure (\d+)\.\*\*[^\n]*)$',lambda m:m.group(1)+f'\n\n![](figures/Figure_{m.group(2)}.png){{width=6.45in}}',s)
 tmp=P/('_render_'+source);tmp.write_text(s)
 dest=out/(base+'.docx')
 if source=='SUPPLEMENTARY_INFORMATION.md':
  # Native Word tables avoid Pandoc/LibreOffice table-grid incompatibility.
  D=Document(ref)
  lines=s.splitlines(); i=0
  while i<len(lines):
   line=lines[i]
   if line.startswith('|'):
    rows=[]
    while i<len(lines) and lines[i].startswith('|'):
     row=[v.strip() for v in lines[i].strip().strip('|').split('|')]
     if not all(re.fullmatch(r'[: -]+',v) for v in row):rows.append(row)
     i+=1
    tab=D.add_table(rows=len(rows),cols=len(rows[0]));tab.style='Table Grid'
    for ri,row in enumerate(rows):
     for ci,v in enumerate(row):
      tab.cell(ri,ci).text=v
    continue
   elif re.match(r'^### Figure S[12]\.',line):
    n=re.match(r'^### Figure S([12])\.',line)[1]; h=D.add_heading(line[4:],level=3);h.paragraph_format.keep_with_next=True
    i+=1
    while i<len(lines) and not lines[i].strip():i+=1
    if i<len(lines):
     par=D.add_paragraph(lines[i]);par.paragraph_format.keep_with_next=True;i+=1
    D.add_picture(str(P/'figures'/f'Supp_Figure_{n}.png'),width=Inches(6.45));continue
   elif line.startswith('#'):
    level=len(line)-len(line.lstrip('#'));D.add_heading(line[level:].strip(),level=min(level,3))
   elif line.strip():D.add_paragraph(line)
   i+=1
  D.save(dest)
 else:
  subprocess.run(['pandoc',str(tmp),'-f','markdown','-t','docx','--reference-doc',str(ref),'-o',str(dest)],check=True)
 # Native table paragraph style and spacing; row repeat, no split where practical.
 D=Document(dest)
 if source=='MANUSCRIPT.md':
  references=False
  for par in D.paragraphs:
   if par.text.strip()=='Figure captions':
    par.paragraph_format.page_break_before=True
    par.paragraph_format.keep_with_next=True
   if re.match(r'^Figure [1-6]\.',par.text):
    par.paragraph_format.keep_with_next=True
    par.paragraph_format.keep_together=True
   if par._p.xpath('.//w:drawing'):
    par.paragraph_format.keep_together=True
   if par.text.strip()=='References':
    references=True
    continue
   if references:
    par.paragraph_format.space_after=Pt(3)
    par.paragraph_format.line_spacing=1.0
    for run in par.runs:run.font.size=Pt(10)
 for tab in D.tables:
  tab.autofit=False
  n=len(tab.columns)
  heads=[c.text.lower() for c in tab.rows[0].cells]
  weights=[1.65 if ('outcome' in h or 'scope' in h or 'ci' in h or 'endpoint' in h or 'subset' in h) else .9 for h in heads]
  widths=[Inches(6.60*w/sum(weights)) for w in weights]
  for col,w in zip(tab.columns,widths):col.width=w
  # Explicit widths prevent LibreOffice collapsing Pandoc's empty tcPr.
  for row in tab.rows:
   for cell,w in zip(row.cells,widths):cell.width=w
  for ri,row in enumerate(tab.rows):
   trPr=row._tr.get_or_add_trPr()
   from docx.oxml import OxmlElement
   trPr.append(OxmlElement('w:cantSplit'))
   if ri==0 and trPr.find(qn('w:tblHeader')) is None:trPr.append(OxmlElement('w:tblHeader'))
   for cell in row.cells:
    for par in cell.paragraphs:
     par.paragraph_format.space_after=Pt(2);par.paragraph_format.line_spacing=1.0
     for run in par.runs:run.font.size=Pt(8.5)
 D.core_properties.author='';D.core_properties.title='Article A — DB2 V9 author review';D.save(dest)
 tmp.unlink()
 subprocess.run(['soffice','-env:UserInstallation=file:///tmp/lo-island-v9-review','--headless','--convert-to','pdf','--outdir',str(out),str(dest)],check=True)
ref.unlink()
