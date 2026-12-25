from pathlib import Path
from docx import Document
from PIL import Image
import re
P=Path(__file__).resolve().parent.parent
cap='(a) Recorded island-flora coverage (4,379 analytical floras). (b) GloPL: 1,248 sites and 2,969 records from 919 publications; positive-distance sites are not independently verified islands. (c) Geographic extraction, occurrence assignment, species-trait compilation and the accepted-species join. The two three-row tables illustrate data structure, not observed species entries. The worked example is an actual aggregate of one roster island before covariate eligibility: 18 SC and four SI of 22 classifiable species among 42 recorded species. (d) Hypothesis-specific analytical data. SC, self-compatibility; SI, self-incompatibility; PCs, principal components.'
islands='We extracted high-resolution L1 land polygons from GSHHG 2.3.7 [21], retaining landmasses of at least 5 km² below the continental size threshold (7 million km²), and excluded a continental split component (8,264 corrected island units). We acquired vascular-plant occurrences from GBIF in 103 regional coordinate-preserving downloads, using 2-km query buffers, requiring coordinates, excluding flagged geospatial issues and applying no year or basis-of-record cutoff (Table S12). We reassigned points to the original exact polygons and globally deduplicated GBIF records before standardizing accepted species names. The frozen status roster comprises 1,039,757 unique island–species pairs across 4,505 islands and 115,328 accepted vascular-plant names. These are recorded presences rather than standardized absences or abundances.'
join='We linked the resulting species-level trait states to recorded island floras by accepted species name (many-to-one for each trait). For each island and binary trait, we counted each species once and calculated the number with the focal state among species with classifiable states. Unresolved or ambiguous states did not contribute to the denominator. Island covariates were joined by island ID; the broad H1 analytical union contains 4,379 islands with outcome-specific eligibility (Figure 1).'
d=Document(P/'01_Manuscript.docx');ps=d.paragraphs
for i,p in enumerate(ps):
 if p.text.startswith('We used 8,264 island units'):p.text=islands
 if p.text.startswith('We assigned Global Biodiversity'):
  s=p.text;idx=s.index('Trait evidence from floras');p.text=s[idx:]
 if p.text.startswith('The final trait dataset contained'):p.insert_paragraph_before(join,style=p.style)
 if p.text.startswith('Figure 1.'):ps[i+1].text=cap
sh=d.inline_shapes[0];rid=sh._inline.graphic.graphicData.pic.blipFill.blip.embed;new=P/'MAIN_FIGURES/Figure_1.png';d.part.related_parts[rid]._blob=new.read_bytes();im=Image.open(new);sh.height=round(sh.width*im.height/im.width);d.save(P/'01_Manuscript.docx')
for n in ['MANUSCRIPT.md','CAPTIONS.md']:
 p=P/n;s=p.read_text()
 if n=='MANUSCRIPT.md':
  s=re.sub(r'We used 8,264 island units[^\n]*',islands,s,count=1)
  s=re.sub(r'We assigned Global Biodiversity[^\n]*?Trait evidence from floras','Trait evidence from floras',s,count=1)
  s=s.replace('The final trait dataset contained',join+'\n\nThe final trait dataset contained',1)
 s=re.sub(r'(\*\*Figure 1\.[^\n]*?\*\*)[^\n]*',lambda m:m.group(1)+' '+cap,s,count=1);p.write_text(s)
# Supplementary methods add exact acquisition and join details, preserving existing database text.
d=Document(P/'02_Supplementary_information.docx')
para='The acquisition campaign used 103 Tracheophyta SIMPLE_CSV download blocks, with 2-km buffered query geometry simplified at 500 m. Exact original polygons were then used for point assignment (including boundary intersections), not the buffered catchments, and duplicate GBIF identifiers were removed globally. The collection manifest reports 4,549 islands with records; the frozen status roster has 4,505 unique island IDs, 115,328 accepted vascular-plant names and 1,039,757 unique island-by-species pairs. These counts describe different pipeline stages; the difference is not treated as a specific exclusion category. For H1, each classifiable state was joined to the roster on accepted_species with many-to-one validation, then deduplicated per island/species and aggregated to successes and trials; island-level geographical covariates were joined on island_id. The Figure 1 worked example uses pre-covariate aggregate counts, not a fitted effect.'
for p in d.paragraphs:
 if p.text.startswith('The scientific trait database contains'):p.insert_paragraph_before(para,style=p.style);break
d.save(P/'02_Supplementary_information.docx')
p=P/'SUPPLEMENTARY_INFORMATION.md';s=p.read_text().replace('The scientific trait database contains',para+'\n\nThe scientific trait database contains',1);p.write_text(s)
