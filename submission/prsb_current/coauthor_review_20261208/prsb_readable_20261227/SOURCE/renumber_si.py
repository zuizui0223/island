from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
from docx.table import Table
from PIL import Image
import numpy as np, re, csv, hashlib, zipfile, json, shutil, subprocess, sys
src=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True); new=out/'numbered'; new.mkdir(exist_ok=True)
(out/'oldfig').mkdir(exist_ok=True)
original=Document(src/'02_Supplementary_information.docx')
old_ids=[1,9,7,11,3,12,4,8,13,5,6,14]
for old,p in zip(old_ids,[p for p in original.paragraphs if p._p.xpath('.//a:blip')]):
 (out/'oldfig'/f'S{old}.png').write_bytes(original.part.related_parts[p._p.xpath('.//a:blip')[0].get(qn('r:embed'))].blob)
fmap=dict(zip([1,9,7,11,3,12,4,8,13,5,6,14],range(1,13)))
# exact image header changes only; plot and axis pixels verified unchanged.
headers={3:(15,48,838, 'Selfing-adjusted raw colour responses',26),4:(15,48,891,'Colour-conditioned architecture responses (top 24 by q)',26),5:(18,55,826,'H3a sensitivity estimates',31),6:(18,55,885,'H3b primary atomic-trait sensitivities',30),7:(15,48,822,'Direct-only island support relative to all-analysis scope',26)}
sha=lambda b: hashlib.sha256(b).hexdigest()
log=[]
for old,n in fmap.items():
 a=out/'oldfig'/f'S{old}.png'; b=new/f'Figure_S{n:02d}.png'
 if old in headers:
  y0,y1,center,title,size=headers[old]
  w,h=Image.open(a).size
  # use a separately rendered header, centre on prior title position, leave rest pixel-exact
  cmd=['magick',str(a),'-fill','white','-draw',f'rectangle 0,{y0} {w-1},{y1}','-font','DejaVu-Sans','-pointsize',str(size),'-fill','black','-gravity','North','-annotate',f'{center-w//2:+d}+{y0-1}',f'Figure S{n} | {title}',str(b)]
  subprocess.run(cmd,check=True)
  aa=np.asarray(Image.open(a).convert('RGB')); bb=np.asarray(Image.open(b).convert('RGB'))
  change=np.where(np.any(aa!=bb,axis=2)); assert len(change[0]) and change[0].min()>=y0-2 and change[0].max()<=y1+1,(old,change[0].min(),change[0].max())
  log.append({'old':f'S{old}','current':f'S{n}','changed_y':[int(change[0].min()),int(change[0].max())],'original_sha256':sha(a.read_bytes()),'current_sha256':sha(b.read_bytes())})
 else: shutil.copyfile(a,b)
# actual order of native tables, source IDs
told=['S1','S15','S9a','S3','S4_complete','S8a','S8b','S8c','S9b','S9c','S16a','S5','S5b','S6a','S6b','S7_moderation','S14c']
tmap={k:i for i,k in enumerate(told,1)}
dsrc={'D1':'GBIF_campaign_counts_anonymous.csv','D2':'Table_S2_H1_traitwise.csv','D3':'SI_tables/S2b.csv','D4':'SI_tables/S8f.csv','D5':'SI_tables/S8g.csv','D6':'SI_tables/S8h.csv','D7':'SI_tables/S14a.csv','D8':'SI_tables/S14b.csv','D9':'SI_tables/S17a.csv'}
captions={2:'Tube-depth sensitivity using a common denominator',5:'Complete-three-component reproductive-score sensitivity',16:'Distance-by-trait moderation tests',17:'Source-only isolation–bee richness models'}
group={
 'Tables S8b–c and S9b–c':'tables S7–S10',
 'Tables S5–S6':'tables S12–S15',
 'Tables S14a–c':'data tables D7–D8 and table S17',
 'Tables S14a–b':'data tables D7 and D8',
 'Tables S2b–c':'data table D3 and numerical replay diagnostics',
 'Tables S8f–h':'data tables D4–D6',
 'Figures S3–S4':'figures S5 and S7',
 'Table S8e':'joint morphology support counts',
 'Table S17a':'data table D9',
 'Table S12':'the GBIF provenance ledger (anonymous block counts: data table D1)',
 'Table S2':'data table D2',
 'Table S6':'tables S14 and S15',
}
# Single-pass replacement with placeholders protects against cascaded renumbering.
def convert(t,main=False,heading=False):
 if t.startswith('Sections S1–S2 describe data construction;'):
  return 'Sections S1–S2 describe data construction; S3–S6 correspond to H1–H4; S7 provides data access and the figure gallery. Tables S1–S17 and figures S1–S12 follow the order of the current SI. Data tables D1–D9 are supplied electronically rather than printed. The numbering crosswalk in REVIEWER_DATA.zip links current IDs to frozen analysis files. Citations follow the main manuscript.'
 if t.startswith('The gallery follows the data and hypothesis sequence:'):
  return 'The gallery follows the data and hypothesis sequence: geography (figure S1), trait construction (figure S2), H1 (figures S3–S4), H2 (figures S5–S9), H3 (figures S10–S11) and H4 (figure S12). Two additional historical figures and their captions are retained in REVIEWER_DATA.zip as archived exhibits A1 and A2 (legacy filenames). Figure S4 includes the Direct-only contrasts shown in archived exhibit A1.'
 if t.startswith('The 103 GBIF spatial-block downloads are documented'):
  t=t.replace('Table S12 in the author-side archive','the GBIF provenance ledger in the author-side archive')
 if t.startswith('All 16 cell-support counts'):
  t=t.replace(' (Table S8e)','')
 if heading and re.match(r'(?:Supplementary )?Figure S\d+',t):
  m=re.match(r'(?:Supplementary )?Figure S(\d+)(?:\s*\|\s*|\.\s+)(.*)',t); assert m,t
  return f'Figure S{fmap[int(m[1])]}. {m[2]}'
 if heading and t.startswith('Table S'):
  m=re.match(r'Table (S\w+)\. (.*)',t); assert m,t
  if m[1]=='S2': return 'Data table D2. Final traitwise H1 results'
  return f'Table S{tmap[m[1]]}. {m[2]}'
 if main and heading:
  t=re.sub(r'^(H[1-4][ab]?(?: extension)?: )','',t)
  t=re.sub(r'^(Figure [2-6]\. )H[1-4]: ',r'\1',t)
  t=t[:1].upper()+t[1:] if t else t
 if not main and t.startswith('Figure S8. Depth-dependent symmetry response.'):
  return 'See figure S8 for the depth-dependent symmetry response and its sensitivity ranges.'
 tmp={}
 def protect(s):
  k=f'@@REF{len(tmp)}@@';tmp[k]=s;return k
 for q,v in sorted(group.items(),key=lambda a:-len(a[0])):
  t=re.sub(r'(?<!\w)(?:Supplementary )?'+re.escape(q)+r'(?!\w)',lambda m:protect(v),t,flags=re.I)
 def fr(m):
  return protect('figure S'+str(fmap[int(m[1])])+m[2])
 t=re.sub(r'\b(?:Supplementary )?Figure S(\d+)([A-Da-d]?)(?!\w)',fr,t,flags=re.I)
 def tr(m):
  return protect('table S'+str(tmap[m[1]]))
 t=re.sub(r'\b(?:Supplementary )?Table (S\d+[a-z]?)(?!\w)',tr,t,flags=re.I) if re.search(r'\b(?:Supplementary )?Table (S\d+[a-z]?)(?!\w)',t,flags=re.I) else t
 for k,v in tmp.items(): t=t.replace(k,v)
 if main and not heading:
  t=re.sub(r'\bFigure (?=\d)', 'figure ', t)
  t=re.sub(r'\bSection (S\d)',r'section \1',t)
  # introduce the SI name once at the first SI reference within each paragraph
  t=re.sub(r'\b(figure S\d+[A-D]?|tables? S\d+[–\dS]*|section S\d|data tables? D\d+)',r'electronic supplementary material, \1',t,count=1)
  t=t.replace('section S2; the GBIF provenance ledger','section S2; the GBIF provenance ledger')
 return t
def setp(p,t):
 if p.text==t:return
 # use first existing run, retain paragraph formatting and style 
 if p.runs:
  p.runs[0].text=t
  for r in p.runs[1:]: r.text=''
 else:p.add_run(t)
m=Document(src/'01_Manuscript.docx'); s=Document(src/'02_Supplementary_information.docx')
for doc,main in [(m,True),(s,False)]:
 methods=False
 for p in doc.paragraphs:
  if not p.text:continue
  if p.text=='Materials and Methods':methods=True
  if p.text=='Results':methods=False
  before=p.text
  revised=convert(before,main,p.style.name.startswith('Heading'))
  if main and methods and p.style.name.startswith('Heading') and re.match(r'^H[1-4]',before): revised=before
  revised=revised.replace('section S2; the GBIF provenance ledger (anonymous block counts: data table D1)','section S2 and data table D1 (anonymous block counts)')
  if revised.startswith('data table'):revised=revised[0].upper()+revised[1:]
  setp(p,revised)
# explicit H1–H4 definition, keep H labels in method and workflow caption, narrative headings thereafter
for p in m.paragraphs:
 if 'Together, H1–H4 connect' in p.text:
  setp(p,p.text.replace('Together, H1–H4 connect','Together, these four hypotheses (H1–H4) connect'))
# Section IDs are introduced by their first full-form reference; avoid repeating the long label in section-only references.
seen_section=False
for p in m.paragraphs:
 if 'electronic supplementary material, section ' in p.text:
  if not seen_section: seen_section=True; continue
  setp(p,p.text.replace('electronic supplementary material, section ','section '))

# document table labels; existing captions may precede explanatory paragraph
for i,t in enumerate(s.tables,1):
 if i in captions:
  p=s.add_paragraph(f'Table S{i}. {captions[i]}',style='Heading 4')
  t._tbl.addprevious(p._p);p.paragraph_format.keep_with_next=True
# replace embedded image only where needed, preserving art data
imgs=[p for p in s.paragraphs if p._p.xpath('.//a:blip')]
assert len(imgs)==12
for old,p in zip(fmap,imgs):
 part=s.part.related_parts[p._p.xpath('.//a:blip')[0].get(qn('r:embed'))]
 assert sha(part.blob)==sha((out/'oldfig'/f'S{old}.png').read_bytes())
 part._blob=(new/f'Figure_S{fmap[old]:02d}.png').read_bytes()
# markdown export independent of old script
def md_export(d,main=False):
 blocks=[]; refnum=0; figs=[]; inrefs=False
 for e in d._body._body:
  if e.tag==qn('w:tbl'):
   t=Table(e,d._body);rows=[[c.text.replace('\n',' ').replace('|','\\|') for c in r.cells] for r in t.rows]
   if rows:blocks.append('\n'.join(['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(row)+' |' for row in rows[1:]]))
  elif e.tag==qn('w:p'):
   p=Paragraph(e,d._body);t=p.text.strip();st=p.style.name
   if not t:continue
   if st.startswith('Heading'):
    lvl=int(st.split()[-1])
    if t=='References':inrefs=True
    elif t=='Data and code availability':inrefs=False
    blocks.append('#'*lvl+' '+t)
   elif st=='List Number':
    refnum+=1;blocks.append(f'{refnum}. {t}' if inrefs else '- '+t)
   elif st=='List Bullet':blocks.append('- '+t)
   else:blocks.append(t)
 return '\n\n'.join(blocks)+'\n'
for doc,name in [(m,'01_Manuscript'),(s,'02_Supplementary_information')]:doc.save(out/(name+'.docx'))
(out/'MANUSCRIPT.md').write_text(md_export(m,True))
(out/'SUPPLEMENTARY_INFORMATION.md').write_text(md_export(s))
cap=[]
for i,p in enumerate(m.paragraphs):
 if re.match(r'^Figure [1-6]\. ',p.text):
  cap.append('**'+p.text+'.** '+next(x.text for x in m.paragraphs[i+1:] if x.text))
assert len(cap)==6
(out/'CAPTIONS.md').write_text('# Main figure captions\n\n'+'\n\n'.join(cap)+'\n')
# verify all displayed table values unchanged
orig=Document(src/'02_Supplementary_information.docx')
rows=lambda t:[[c.text for c in r.cells] for r in t.rows]
assert [rows(t) for t in orig.tables]==[rows(t) for t in s.tables]
# Reviewer zip adds numbered copies, keeps all original filenames/data intact.
with zipfile.ZipFile(src/'REVIEWER_DATA.zip') as z: files={n:z.read(n) for n in z.namelist()}
cross=[]
for i,k in enumerate(told,1):
 name=f'NUMBERED_TABLES/Table_S{i:02d}.csv'
 import io
 stream=io.StringIO(); csv.writer(stream,lineterminator='\n').writerows(rows(s.tables[i-1]));files[name]=stream.getvalue().encode()
 cross.append(('table',f'S{i}',k,name,f'SI_tables/{k}.csv','exact displayed Word table; frozen source retained'))
for k,v in dsrc.items():
 name=f'NUMBERED_TABLES/Data_table_{k}.csv';files[name]=files[v]
 cross.append(('data table',k,v,name,v,'byte-identical copy'))
fsource={1:'COMPLETE_SUPPLEMENTARY_RECORD.md',9:'trait_source_doi_index.tsv; source_register_anonymous.tsv',7:'Table_S2_H1_traitwise.csv',11:'Table_S2_H1_traitwise.csv',3:'COMPLETE_SUPPLEMENTARY_RECORD.md',12:'Table_S3a_H2_all_finite_cluster.csv; Table_S3b_H2_direct_finite_cluster.csv',4:'COMPLETE_SUPPLEMENTARY_RECORD.md',8:'SI_tables/S8a.csv; SI_tables/S8c.csv',13:'SI_tables/S8b.csv; SI_tables/S9b.csv; SI_tables/S9c.csv',5:'Table_S5_H3_pollen_limitation.csv',6:'Table_S6b_H3b_atomic.csv',14:'H4_MATCHED_LINK_PANELS.json; SI_tables/S14c.csv'}
for old,n in fmap.items():
 name=f'NUMBERED_FIGURES/Figure_S{n:02d}.png';files[name]=(new/f'Figure_S{n:02d}.png').read_bytes()
 cross.append(('figure',f'S{n}',f'S{old}',name,fsource[old],'frozen artwork; only legacy title numbering edited where necessary; source locators are associated evidence, not necessarily full plotting inputs'))
for i,old in enumerate([2,10],1):cross.append(('archived exhibit',f'A{i}',f'S{old}',f'Archived_Figure_S{old}.png','Archived_figure_captions.md','historical artwork and numbering unchanged, not cited as current SI'))
stream=io.StringIO(); wr=csv.writer(stream,lineterminator='\n');wr.writerow(['type','current_id','legacy_id','current_file','frozen_source_locator','note']);wr.writerows(cross)
(out/'SI_EXHIBIT_CROSSWALK.csv').write_text(stream.getvalue());files['SI_EXHIBIT_CROSSWALK.csv']=stream.getvalue().encode()
files['SI_ARTWORK_VALIDATION.json']=json.dumps(log,indent=2).encode()
readme=files['README.md'].decode().replace('Figure S12 / Table S3','figure S6 / table S4')
readme=readme.replace('SI_tables/: 24 editable CSV exports of the original supplementary Word tables.','SI_tables/: 24 frozen legacy CSV exports of the original supplementary Word tables.')
readme+='\n\n## Current SI numbering\n\nTables S1–S17 and figures S1–S12 follow the current SI; data tables D1–D9 are electronic-only. NUMBERED_TABLES/ contains exact printed cell values and byte-identical electronic data aliases. NUMBERED_FIGURES/ contains the artwork embedded in the current SI. SI_EXHIBIT_CROSSWALK.csv maps every current ID to legacy IDs and associated archived files. A1/A2 are archived exhibits with historical filenames and markings. COMPLETE_SUPPLEMENTARY_RECORD.md, reference_code/ and legacy data filenames retain their historical namespace; do not interpret their S numbers as current exhibit IDs. The crosswalk identifies associated model tables, not a complete raw-data refit.\n'
files['README.md']=readme.encode()
files['SHA256SUMS.json']=json.dumps({n:sha(b) for n,b in sorted(files.items()) if n!='SHA256SUMS.json'},indent=2).encode()
with zipfile.ZipFile(out/'REVIEWER_DATA.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 for n,b in sorted(files.items()):z.writestr(n,b)
(out/'SI_ARTWORK_VALIDATION.json').write_text(json.dumps(log,indent=2))
print('renumbered',len(s.tables),len(imgs),len(cross),'crosswalk rows')
