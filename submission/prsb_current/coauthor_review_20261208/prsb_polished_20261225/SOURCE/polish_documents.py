from pathlib import Path
from docx import Document
import os
from docx.oxml.ns import qn
from PIL import Image
import csv,re
P=Path(__file__).resolve().parent.parent; S=Path(os.environ.get('PREVIOUS_CANDIDATE_DIR','/tmp/prsb_submit'));R=P/'REVIEWER_DATA'
oldsi=(S/'SUPPLEMENTARY_INFORMATION.md').read_text()
def section(s,a,b):return s[s.index(a):s.index(b)]
s13=section(oldsi,'# Appendix S13.','# Appendix S14.')
s17=section(oldsi,'# Appendix S17.','# Appendix S18.')
s7=section(oldsi,'Reproducibility surface:','# Appendix S8.')
s14=section(oldsi,'## S14.2','## S14.3')
(R/'Extended_sensitivity_methods.md').write_text('# Extended sensitivity methods and results\n\nThis file retains the detailed text and panel indexes consolidated in the main supplementary information. No analyses or adverse results have been deleted. It is not a new fit.\n\n'+s7+'\n'+s13+'\n'+s14+'\n'+s17)
short7='''## S7.1 Reproducibility and data access

The accompanying anonymous aggregate package provides the frozen model tables, all 28 H4 matched-link panels, the figure-display inputs and executable rendering code. The rights-filtered derivative comprises 46,274 cells; the 222,688-cell analysis ledger is not wholly redistributable. Exact raw-data refitting and lawful anonymous reviewer access are not established by aggregate replay. See the data-access statement and extended sensitivity archive for provenance and constraints.

'''
short13='''# Appendix S13. Additional methods and sensitivities for retained analyses

The extended paired-trait, candidate mainland and reproductive-conditioning methods and results are consolidated in Appendices S8–S9 and Tables S8–S9. The full original S13 text is retained in the accompanying Extended_sensitivity_methods.md. In particular, the paired tropical slope remains positive after specified atomic reproductive adjustments, but High-only and literal-native robustness is unresolved; the exact-species joint depth–symmetry H3b comparison did not pass its support gates. No new fit is reported here.

'''
short14='''## S14.2 Complete matched-link panel index

All 28 original sensitivity slots, including two unsupported native tropical slots, are supplied as Tables S14a–b (machine-readable CSV) and the full unrounded H4_MATCHED_LINK_PANELS.json. The panel P values are nominal; the original Holm families are reported in S14.1. No unsupported slot was removed or treated as zero. See S14.3–S14.4 for the source and genus-accounting checks.

'''
s17table='### Table S17a. Matched three- versus six-guild comparison\n\n'+section(s17,'| Trait |','\nAcross 21 sensitivity fits')
s17refs=section(s17,'### S17.7 Additional source citations','\n\n\n') if False else s17[s17.index('### S17.7 Additional source citations'):]
short17header='''# Appendix S17. Exploratory pollinator-context tests

## S17.1–S17.3 Source composition and visitor opportunity

Retrospective three- and six-guild source/retention and plant-linked opportunity comparisons did not establish a supported mechanism for H4. The identical-support three- versus six-guild comparison retains all results in Table S17a (M0 geographic baseline; M1 three-guild model; M2 increment from additional guilds; M3 six-guild model).

'''
short17after='''Across 21 sensitivity fits, no incremental term was nominally supported (minimum P = 0.445). The full source and retention panels and model assumptions are retained in Extended_sensitivity_methods.md.

## S17.4–S17.6 Empirical contribution, hypothetical substitution and morphology

Visit-rate × single-visit conspecific pollen deposition weighting did not establish incremental regional explanatory value. No rescue coefficient was nominally supported across 18 sensitivity panels, and no net-loss model improved geographic-block cross-validation relative to the geographic baseline. Morphological matching had median exposure-weighted complete-pair coverage of 1.41–2.39%; only one northern island passed the 50% coverage screen. Of 18 sensitivity panels, 11 improved over unrestricted flow but none improved over the geographic-plus-coverage baseline. The underlying results, source definitions, capacity and morphology assumptions, alternative fits and partial favourable comparisons are retained in Extended_sensitivity_methods.md. These exploratory animal-side tests do not establish actual pollination-service replacement or alter H3.

'''
s=oldsi.replace(s7,short7).replace(s13,short13).replace(s14,short14).replace(s17,short17header+s17table+'\n\n'+short17after+s17refs)
s=s.replace('The updated Figure 5 additionally','Figure 6 additionally').replace('Observed bins use equal-island means (log richness in panel a);','Observed bins use equal-island means;')
# Acknowledge the identifiable original download roster separately
s=s.replace('records all 103 distinct GBIF download DOIs and download keys, the original submission timestamps, collected status, archive SHA-256 checksums recorded at collection, and counts at the source and retained-record stages.','records all 103 distinct GBIF download DOIs, keys, submission timestamps, checksums and counts in the author-side archive. The anonymous package provides the 103 block counts without author-identifying download identifiers.')
newcap9='Data streams, matching and inferential units for H1–H4. GSHHG distance and climate covariates, GBIF floras and trait evidence support H1–H2; GloPL experiments and exact-species Direct scores support H3a–b; matched native bee richness supports H4. Arrows represent data integration, not causal mediation. SC, self-compatibility.'
# captions for markdown Figure S9 may be written elsewhere; inspect and replace only explicit caption below if found
s=re.sub(r'(\*\*Figure S9\.[^\n]*\*\*)[^\n]*',r'\1 '+newcap9,s)
(P/'SUPPLEMENTARY_INFORMATION.md').write_text(s+'\n\n**Figure S9. Data streams, matching and inferential units for H1–H4.** '+newcap9+'\n')
cap1='(a) Corrected geographic scope: 8,264 island units, including the 4,379-flora analytical union; 106,295 species in the trait database. (b) GloPL: 1,248 sites (996 continental zeros, 252 positive-distance sites), 2,969 records from 919 publications. Positive-distance sites are not independently verified islands. Maps use the original Mollweide point layers and GSHHG-based corrected distances. (c) Workflow and principal findings for H1–H4: trait composition, conditioning on reproductive assurance, experimental pollen limitation and bee richness at comparable isolation. Models and associations are not inferred causal transitions. SC, self-compatibility.'
ms=(S/'MANUSCRIPT.md').read_text();caps=(S/'CAPTIONS.md').read_text()
def newcap(s):return re.sub(r'\*\*Figure 1\..*?\*\*[^\n]*','**Figure 1. Global scope and analytical workflow.** '+cap1,s,count=1)
(P/'MANUSCRIPT.md').write_text(newcap(ms));(P/'CAPTIONS.md').write_text(newcap(caps))
def replace_image(d,idx,p):
 sh=d.inline_shapes[idx];rid=sh._inline.graphic.graphicData.pic.blipFill.blip.embed;d.part.related_parts[rid]._blob=p.read_bytes();im=Image.open(p);sh.height=round(sh.width*im.height/im.width)
def remove(el):el.getparent().remove(el)
d=Document(S/'01_Manuscript.docx')
for i,p in enumerate(d.paragraphs):
 if p.text.startswith('Figure 1.'):
  p.text='Figure 1. Global scope and analytical workflow';d.paragraphs[i+1].text=cap1
replace_image(d,0,P/'MAIN_FIGURES/Figure_1.png')
d.save(P/'01_Manuscript.docx')
d=Document(S/'02_Supplementary_information.docx')
ps=d.paragraphs;ts=d.tables
# machine-readable copy of every native table, including two long panel indexes moved out of SI.
tables=R/'SI_tables';tables.mkdir(exist_ok=True);names=['S1','S2b','S3','S4_complete','S5','S5b','S6a','S6b','S7_moderation','S8a','S8b','S8c','S8f','S8g','S8h','S9a','S9b','S9c','S14a','S14b','S14c','S15','S16a','S17a']
for i,t in enumerate(ts):
 with (tables/(names[i]+'.csv')).open('w',encoding='utf-8',newline='') as ff:
  w=csv.writer(ff);w.writerows([[c.text for c in row.cells] for row in t.rows])
# change elements by stable references prior to removal
ps[396].text='Supplementary Figure S9 | Data streams, matching and inferential units for H1–H4';ps[397].text=newcap9
replace_image(d,8,P/'MAIN_FIGURES/Figure_S9.png')
# Combine naturally sized supplementary diagrams on pages without reducing widths.
for i in (367,383,391,410):
 remove(ps[i]._p)
# keep headings and captions together with each figure
for i in range(364,422):
 if i in (367,383,391,410):continue
 p=ps[i]
 if p.style.name.startswith('Heading') or (p.text and i not in (405,406)):p.paragraph_format.keep_with_next=True
# table indexes moved to CSV; preserve other table objects
ps[293].text='S14.2 Complete matched-link panel index';ps[294].text=short14.split('\n\n')[1]
for i in (295,296,297):remove(ps[i]._p)
for i in (18,19):remove(ts[i]._tbl)
# S7 operational duplication
ps[156].style='Heading 2';ps[156].text='S7.1 Reproducibility and data access'
ps[157].style='Normal';ps[157].text=short7.split('\n\n')[1]
for i in range(158,187):remove(ps[i]._p)
# S13 repeated text
ps[273].text=short13.split('\n\n')[1]
for i in range(274,288):remove(ps[i]._p)
# S17 retain table and citations; condense summaries, full detail in archive
ps[324].text='Appendix S17. Exploratory pollinator-context tests'
ps[325].text='S17.1–S17.3 Source composition and visitor opportunity';ps[326].text=short17header.split('\n\n')[2]
for i in range(327,335):remove(ps[i]._p)
ps[336].text=short17after.split('\n\n')[0];remove(ps[337]._p)
ps[338].text='S17.4–S17.6 Empirical contribution, hypothetical substitution and morphology';ps[339].text=short17after.split('\n\n')[2]
for i in range(340,356):remove(ps[i]._p)
# correct display reference and anonymised GBIF description
for p in d.paragraphs:
 for r in p.runs:
  new=r.text.replace('The updated Figure 5 additionally','Figure 6 additionally').replace('Observed bins use equal-island means (log richness in panel a);','Observed bins use equal-island means;')
  if new!=r.text:r.text=new
 if p.text.startswith('The plant occurrence campaign comprises'):
  before='records all 103 distinct GBIF download DOIs and download keys, the original submission timestamps, collected status, archive SHA-256 checksums recorded at collection, and counts at the source and retained-record stages.'
  if before in p.text:p.text=p.text.replace(before,'records all 103 distinct GBIF download DOIs, keys, submission timestamps, checksums and counts in the author-side archive. The anonymous package provides the 103 block counts without author-identifying download identifiers.')
d.save(P/'02_Supplementary_information.docx')
print('main fig1 / SI workflow updated; 24 original tables exported,',len(d.tables),'native tables remain')
