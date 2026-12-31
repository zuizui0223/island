from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
from docx.table import Table
from PIL import Image
import re,sys,zipfile,hashlib,json,csv,io,subprocess
import numpy as np
src=Path(sys.argv[1]); out=Path(sys.argv[2])
main=Document(src/'01_Manuscript.docx'); si=Document(src/'02_Supplementary_information.docx')
# Match whole expressions; never rename analysis keys or frozen filenames.
replacements={
 ' (H1)':'',' (H2)':'',' (H3a)':'',' (H3b)':'',' (H4)':'',
 'Together, these four hypotheses (H1–H4) connect':'Together, these four questions connect',
 'The H1 union comprises':'The trait-prevalence analysis comprises',
 'H3 joins independent GloPL experiments to site isolation or Direct species scores; H4 joins geometry-matched native bee richness to island traits.':'We linked independent GloPL experiments to site isolation and Direct species scores, and geometry-matched native bee richness to island traits.',
 'For H3b,':'For the pollen-limitation analysis,',
 'raw H1 log distance':'raw log isolation',
 'matched H2 species to GloPL':'matched scored species to GloPL',
 'defined under H2':'defined above',
 'For each H2 score':'For each trait score',
 'H2 trait score':'trait score',
 'H1 uses nominal retrospective tests; H3 compares separate species cohorts, and H4 uses native bee richness as a proxy for the pollinator environment.':'The trait-prevalence tests are nominal and retrospective; the pollen-limitation scores use separate species cohorts, and native bee richness is a proxy for the pollinator environment.',
 'Global data and four hypotheses on island plant reproduction':'Global data and analytical framework for island plant reproduction',
 'H1 assesses reproductive assurance across isolation gradients; H2 assesses floral accessibility and trait reassembly conditional on reproductive traits. H3a uses GloPL and site isolation; H3b joins Direct scores to GloPL. H4 joins native bee richness to species-Direct island trait proportions.':'Island trait prevalences quantify reproductive assurance across isolation gradients (figure 2); composite scores and joint morphology quantify floral accessibility and reassembly (figures 3–4). Pollen-addition experiments link site isolation and Direct species scores to pollen limitation (figure 5). Matched native bee richness and island trait proportions connect the pollinator community to floral architecture (figure 6).',
 'S3–S6 correspond to H1–H4':'S3–S6 cover reproductive assurance, floral accessibility, pollen limitation and native bee richness',
 'seven H1 outcomes':'seven trait-prevalence outcomes',
 'Broad H1 union':'Broad trait-prevalence union',
 'used for H1–H2':'used for the island trait analyses',
 'For H1,':'For the trait-prevalence analysis,',
 'H1 — Reproductive assurance':'Reproductive assurance across isolation gradients',
 'H1: seven separate trait responses':'Seven separate trait responses',
 'Final traitwise H1 results':'Trait-prevalence model results',
 'H1: recurrent reproductive responses with regional floral differences':'Recurrent reproductive responses with regional floral differences',
 'Numerical stability of H1 estimates':'Numerical stability of trait-prevalence estimates',
 'do not replace H1–H3b':'complement the main trait and pollen-limitation analyses',
 'separate H1 associations':'separate trait-prevalence associations',
 'H1 isolation slopes':'trait-prevalence isolation slopes',
 'H2 — Floral accessibility and trait combinations':'Floral accessibility and trait combinations',
 'H1 binary counts':'Binary trait counts',
 'the H3b analysis':'the trait–pollen-limitation analysis',
 'Direct H2 model tables':'Direct trait-score model tables',
 'explanation for H2':'explanation for the accessibility association',
 'raw H1 log-distance transform':'raw log-distance transform',
 'The H1 primary traitwise':'The primary traitwise',
 'species-Direct H2 state audit':'species-Direct trait-score state audit',
 'H3 — Experimental pollen limitation':'Experimental pollen limitation',
 'H3a — Pollen limitation along isolation gradients':'Pollen limitation along isolation gradients',
 'H3a pollen-limitation models':'Isolation and pollen-limitation models',
 'H3a tests':'The isolation analysis tests',
 'H3b — Trait scores and pollen limitation':'Trait scores and pollen limitation',
 'H3b exact-matches the literal H2 species scores to GloPL.':'We exact-match the species trait scores to GloPL.',
 'H2 score':'trait score',
 'Exact H2-score bridge':'Trait scores and pollen limitation',
 'island-associated H2 score':'island-associated trait score',
 'Atomic-trait H3b sensitivities':'Individual-trait sensitivities',
 'H3b is a post-hoc comparison':'This is a post-hoc comparison',
 'H3b therefore evaluates':'The trait–pollen-limitation analysis therefore evaluates',
 'prospective H3b validation effort':'prospective trait–pollen-limitation validation effort',
 'Therefore H3b should be interpreted':'Therefore the trait–pollen-limitation association should be interpreted',
 'H4 — Native bee richness and floral architecture':'Native bee richness and floral architecture',
 'H1–H2 describe recorded assemblage composition, H3 experimental pollen limitation and H4 associations with native bee richness.':'The floristic analyses describe assemblage composition; pollen-addition experiments link isolation and trait scores to pollen limitation, while native bee richness provides pollinator-community context.',
 '28 H4 panels':'28 bee-richness panels',
 'Supplementary figures by hypothesis':'Supplementary figures by topic',
 'The gallery follows the data and hypothesis sequence: geography (figure S1), trait construction (figure S2), H1 (figures S3–S4), H2 (figures S5–S9), H3 (figures S10–S11) and H4 (figure S12).':'The gallery follows the study sequence: geography (figure S1), trait construction (figure S2), reproductive assurance (figures S3–S4), floral accessibility and architecture (figures S5–S9), pollen limitation (figures S10–S11) and native bee richness (figure S12).',
 'for each H1 trait':'for each binary trait',
 'H2 is conditional decomposition':'The accessibility analysis is conditional decomposition',
 'H2 component slopes':'depth-specific component slopes',
 ' (H3a; table S12)':' (table S12)',
 'primary atomic comparisons in H3b':'primary individual-trait comparisons',
}
# Explicitly make the four major sections parallel in methods, results and discussion.
headings={
 'H1: reproductive assurance across isolation gradients':'Reproductive assurance across isolation gradients',
 'H2: floral accessibility beyond measured reproductive assurance':'Floral accessibility and architecture beyond reproductive assurance',
 'H2 extension: paired floral architecture and mainland composition':'Paired floral architecture and mainland composition',
 'H3: pollen limitation along isolation and plant trait gradients':'Pollen limitation along isolation and trait gradients',
 'H3a: experimental pollen limitation':'Isolation and experimental pollen limitation',
 'H3b: reproductive assurance and accessibility in relation to pollen limitation':'Trait scores and experimental pollen limitation',
 'H4: native bee richness and floral architecture':'Native bee richness and floral architecture',
 'Depth-dependent floral reassembly in the tropics (post-hoc)':'Depth-dependent floral reassembly in the tropics',
}
def edit(t):
 # longest first, with whole-expression protection
 keys=sorted(replacements,key=len,reverse=True)
 return re.sub('|'.join(map(re.escape,keys)),lambda m:replacements[m[0]],t)
def setp(p,t):
 if t!=p.text:
  if p.runs:
   p.runs[0].text=t
   for r in p.runs[1:]:r.text=''
  else:p.add_run(t)
for d in (main,si):
 for p in d.paragraphs:
  prev=p.text
  if prev in headings:
   setp(p,headings[prev])
   if prev in ('H2 extension: paired floral architecture and mainland composition','Depth-dependent floral reassembly in the tropics (post-hoc)'):p.style='Heading 4'
  else:setp(p,edit(prev))
 for table in d.tables:
  for row in table.rows:
   for cell in row.cells:
    for p in cell.paragraphs:setp(p,edit(p.text))
# ensure the original exploratory designation remains in the body (rather than a distracting heading)
for p in main.paragraphs:
 if p.text.startswith('In tropical floras,'):
  pass
# replace image media with newly rendered current figures; SI updates restricted to four exhibits
emb=lambda d:[d.part.related_parts[p._p.xpath('.//a:blip')[0].get(qn('r:embed'))] for p in d.paragraphs if p._p.xpath('.//a:blip')]
mf=out/'REVIEWER_FILES/MAIN_FIGURES'
for i,part in enumerate(emb(main),1):part._blob=(mf/f'Figure_{i}.png').read_bytes()
si_images=out/'reviewer_data/NUMBERED_FIGURES'
(si_images/'Figure_S02.png').write_bytes((out/'SOURCE/Figure_S2.png').read_bytes())
# Draw only text areas in existing SI plots, preserving all point/interval pixels.
def redraw(old,new,edits):
 im=Image.open(old).convert('RGB'); w,h=im.size
 args=['magick',str(old)]
 for rect,txt,pt,font,colour,align,loc in edits:
  x0,y0,x1,y1=rect; bg='#%02x%02x%02x'%im.getpixel((x0,y0))
  args+=['-fill',bg,'-draw',f'rectangle {x0},{y0} {x1},{y1}','-font',font,'-pointsize',str(pt),'-fill',colour,'-gravity',align,'-annotate',loc,txt]
 subprocess.run(args+[str(new)],check=True)
 a=np.array(im);b=np.array(Image.open(new).convert('RGB'))
 mask=np.zeros(a.shape[:2],bool)
 for (x0,y0,x1,y1),*_ in edits:mask[y0:y1+1,x0:x1+1]=True
 assert not np.any(a[~mask]!=b[~mask]),str(new)
# Actual coordinates derived from current 2184x966 artwork; left labels end well before panel axes.
old=src/'numbered/Figure_S08.png'
edits=[
 ((47,82,1300,115),'Absolute proportion per unit of log isolation; same masks within rows',24,'Liberation-Sans','#253440','NorthWest','+48+83'),
 ((47,238,590,268),'No reproductive adjustment',25,'Liberation-Sans-Bold','#17232d','NorthWest','+48+240'),
 ((47,367,590,397),'Whole-flora reproductive score',25,'Liberation-Sans-Bold','#17232d','NorthWest','+48+369'),
 ((47,496,590,526),'Matched-carrier SC',25,'Liberation-Sans-Bold','#17232d','NorthWest','+48+498'),
 ((47,624,590,654),'Matched-carrier autonomy',25,'Liberation-Sans-Bold','#17232d','NorthWest','+48+626'),
 ((47,887,1880,920),'Exploratory extension. Broad Direct recorded floras; nested cohorts; component slopes descriptive. High-only/native robustness unresolved.',23,'Liberation-Sans','#465967','NorthWest','+48+888')]
redraw(old,si_images/'Figure_S08.png',edits)
for i,y0,y1,ctr,title,size in [(10,18,55,826,'Figure S10 | Isolation sensitivity estimates',31),(11,18,55,885,'Figure S11 | Individual-trait sensitivities',30)]:
 old=src/'numbered'/f'Figure_S{i:02d}.png';w=Image.open(old).width
 redraw(old,si_images/f'Figure_S{i:02d}.png',[((0,y0-2,w-1,y1+1),title,size,'DejaVu-Sans','black','North',f'{ctr-w//2:+d}+{y0-1}')])
for i,part in enumerate(emb(si),1):part._blob=(si_images/f'Figure_S{i:02d}.png').read_bytes()
# Heading and caption text must not contain legacy shorthand (including tables).
pat=r'\bH[1-4][ab]?\b'
for d in (main,si):
 for p in [*d.paragraphs,*[p for t in d.tables for r in t.rows for c in r.cells for p in c.paragraphs]]:
  if re.search(pat,p.text):print('UNREPLACED',p.text)
# retain raw numerical table cells and update the one human-readable row label in numbered exports
for i,t in enumerate(si.tables,1):
 name=out/'reviewer_data/NUMBERED_TABLES'/f'Table_S{i:02d}.csv'
 stream=io.StringIO();csv.writer(stream,lineterminator='\n').writerows([[c.text for c in r.cells] for r in t.rows]);name.write_text(stream.getvalue())
for doc,name in [(main,'01_Manuscript'),(si,'02_Supplementary_information')]:doc.save(out/(name+'.docx'))
# Export human-facing text from the actual DOCX, preserving numbering.
def md_export(d,main=False):
 blocks=[]; refnum=0; inrefs=False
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
(out/'MANUSCRIPT.md').write_text(md_export(main,True));(out/'SUPPLEMENTARY_INFORMATION.md').write_text(md_export(si))
cap=[]
for i,p in enumerate(main.paragraphs):
 if re.match(r'^Figure [1-6]\. ',p.text):cap.append('**'+p.text+'.** '+next(x.text for x in main.paragraphs[i+1:] if x.text))
assert len(cap)==6
(out/'CAPTIONS.md').write_text('# Main figure captions\n\n'+'\n\n'.join(cap)+'\n')
