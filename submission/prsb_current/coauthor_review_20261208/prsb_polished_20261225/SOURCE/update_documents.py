from pathlib import Path
from docx import Document
from PIL import Image
import re
P=Path(__file__).resolve().parent.parent
cap1="(a) Recorded island-flora coverage (4,379 analytical floras; 8,264 geographic units). (b) GloPL pollen-addition experiments: 1,248 sites and 2,969 records from 919 publications; positive-distance sites are not independently verified islands. (c) Source acquisition, trait harmonisation and analysis-specific data joins for H1–H4. Direct and validated lower-confidence evidence remain distinct; source-backed LLM extraction is one input route. Arrows indicate data flow, not causal relationships. SC, self-compatibility; PCs, principal components."
cap9="(a) Source-specific ingestion and evidence-locked large language model (LLM) extraction, validation and harmonisation into the frozen trait database. Historical ChatGPT batch processing and model-only candidates did not by themselves establish species-direct evidence. The six JSONL field names are a schema, not observed values. (b) Analysis-specific inputs, responses and models for H1–H4. Arrows indicate data processing rather than causal relationships."
methods="The compilation combined structured trait datasets and source-specific text extraction, including large language model (LLM)-assisted extraction of floral descriptions and reproductive evidence. The evidence-locked route used cached species-direct text, versioned prompts and ontology values, and verified the cited quotation against the original text. Model-only completions were distinguished from source-backed evidence; the fraction of the final ledger derived specifically from LLM extraction was not quantified (Appendix S2; Figure S9)."
detail="The historical species-batch ChatGPT workflow did not freeze its input evidence or browsing context. The subsequent v2 source-backed extraction protocol separated retrieval, extraction and validation: cached species-direct text was packaged with unresolved trait targets, allowed ontology values and prompt/input hashes. The model returned accepted species, trait, standardized value, source-chunk identifier, evidence quotation and confidence. Validation checked the species, requested trait, allowed value, species-direct chunk, exact quotation and hash agreement. Model-only completion was recorded as inference rather than direct evidence. Structured datasets and source-specific rule-based extractions also supplied candidates. Source lineages were deduplicated, conflicts resolved and evidence tiers retained. The frozen database includes 65,015 validated-Low cells derived from 3,070 genus-by-trait rule lineages; species-level High/Medium evidence takes precedence. The historical provenance audit recovered upstream source lineages for all 3,070 rules, with one semantic mismatch retained. The exact share of the final database attributable to LLM extraction and a complete independent validation of all cells have not been established."
def replace_image(d,i,p):
 sh=d.inline_shapes[i];rid=sh._inline.graphic.graphicData.pic.blipFill.blip.embed;d.part.related_parts[rid]._blob=p.read_bytes()
 im=Image.open(p);sh.height=round(sh.width*im.height/im.width)
for name,idx,fig,cap in [('01_Manuscript',0,'Figure_1',cap1),('02_Supplementary_information',8,'Figure_S9',cap9)]:
 d=Document(P/(name+'.docx'));ps=d.paragraphs
 if idx==0:
  for i,p in enumerate(ps):
   if p.text.startswith('Figure 1.'):
    p.text='Figure 1. Global scope and analytical workflow';ps[i+1].text=cap
   if 'Trait evidence from floras' in p.text:p.insert_paragraph_before(methods,style=p.style)
 else:
  for i,p in enumerate(ps):
   if p.text.startswith('Supplementary Figure S9'):
    p.text='Supplementary Figure S9 | Trait database construction and analytical workflow';ps[i+1].text=cap
   if p.text.startswith('Of 318,885 possible species'):p.insert_paragraph_before(detail,style=p.style)
 replace_image(d,idx,P/'MAIN_FIGURES'/(fig+'.png'));d.save(P/(name+'.docx'))
for fn in ['MANUSCRIPT.md','CAPTIONS.md']:
 p=P/fn;s=p.read_text();s=re.sub(r'(\*\*Figure 1\.[^\n]*?\*\*)[^\n]*',lambda m:m.group(1)+' '+cap1,s,count=1)
 if fn=='MANUSCRIPT.md': s=s.replace('The final trait dataset contained',methods+'\n\nThe final trait dataset contained',1)
 p.write_text(s)
p=P/'SUPPLEMENTARY_INFORMATION.md';s=p.read_text().replace('Of 318,885 possible species',detail+'\n\nOf 318,885 possible species',1);s=re.sub(r'\*\*Figure S9\.[^\n]*', '**Figure S9. Trait database construction and analytical workflow.** '+cap9,s);p.write_text(s)
