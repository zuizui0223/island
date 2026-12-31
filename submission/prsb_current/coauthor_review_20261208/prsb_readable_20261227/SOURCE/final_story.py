from pathlib import Path
from docx import Document
from docx.text.paragraph import Paragraph
from docx.table import Table
from docx.oxml.ns import qn
from docx.enum.style import WD_STYLE_TYPE
from collections import Counter
from copy import deepcopy
from zipfile import ZipFile
import re,sys,hashlib
main_dir=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/island_story_27')
si_dir=Path(sys.argv[2]) if len(sys.argv)>2 else Path('/tmp/island_si_refined')
out=Path(sys.argv[3]) if len(sys.argv)>3 else Path('/tmp/island_final_story')
out.mkdir(exist_ok=True)
m=Document(main_dir/'REVIEWER_FILES/01_Manuscript.docx')
s=Document(si_dir/'02_Supplementary_information.docx')
mp=m.paragraphs; sp=s.paragraphs
main_words_before=sum(len(p.text.split()) for p in mp)
def setp(p,t,style=None):
 if style:p.style=style
 if p.runs:
  p.runs[0].text=t
  for r in p.runs[1:]:r.text=''
 else:p.add_run(t)
def delete(p): p._p.getparent().remove(p._p)
def heading(p,t,style='Heading 2'):setp(p,t,style)
def move(start,end,anchor):
 els=list(s._body._body); a=els.index(sp[start]._p); b=els.index(sp[end]._p)
 for el in els[a:b]:sp[anchor]._p.addprevious(el)
def insert_before(p,text,style='Normal'):return p.insert_paragraph_before(text,style)
def img_hash(path):
 with ZipFile(path) as z:return Counter(hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('word/media/'))
tables_before=Counter(tuple(tuple(c.text for c in r.cells) for r in t.rows) for t in s.tables)
# Main body: retain all principal evidence and methodological specifications.
# Replace only paragraph-level text; transfer technical details to the corresponding SI section.
ed={
14:"Structured tables were joined by accepted names; narrative descriptions were coded using trait-specific rules and LLM-assisted extraction. In the evidence-locked route, versioned prompts applied a fixed ontology to archived source text, yielding structured claims with the species, trait, state, source identifier, supporting quotation and confidence. Validation checked taxonomy, trait scope, allowed values, quotation and source identity. Original source lineages were deduplicated, conflicting evidence reconciled, and High prioritised over Medium. Model-only claims did not qualify as Direct without explicit species evidence (Section S2).",
17:"The primary frame comprises recorded floras, including source-backed native and introduced records and records of unresolved origin (83.65%; Section S2). It describes contemporary composition rather than native colonisation alone.",
18:"For the floristic-origin sensitivity, WCVP native distributions [26] were matched at TDWG level 3 by accepted name. This identifies regional-native-compatible floras rather than exact island nativity (Section S3).",
20:"Isolation was the minimum great-circle separation between island and continental coastlines, using consistent GSHHG 2.3.7 geometry (Section S1).",
22:"Plant models used standardised log distance, log area and four climate principal components derived from WorldClim 2.1 (10 arc-minute, 1970–2000 [27]). We accounted for spatial dependence using spatial-block covariance (Section S1).",
24:"For GloPL, isolation was calculated from study-site coordinates against the same continental coastline; sites located on continental land were assigned zero distance.",
27:"We repeated the models with WCVP-compatible flora and Direct-only evidence (Section S3).",
32:"We repeated the Direct-only analysis with all three reproductive components informative, and examined colour and architecture combinations separately (Section S4).",
35:"An exploratory paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state Direct evidence. Each island required at least five species per depth class; equal-island regressions included raw H1 log distance, area, climate, carrier count and documented coverage, with Holm adjustment over eight regional contrast slots (Section S4).",
36:"For additional context, we compared joint symmetry–depth prevalence with geographic and climatic GIFT [28] mainland floristic pools, decomposing prevalence into marginal products and covariance, including between- and within-genus components (Section S4).",
37:"We assessed reproductive adjustment on identical island cohorts using whole-flora scores and morphology carriers with observed reproductive traits. Joint genus/geography reweighting, dispersal and life-form comparisons examined alternative assembly explanations [35,36,37] (Section S4).",
43:"Additional models examined the positive-distance gradient, measurement definitions and sensitivity to individual publications (Section S5). Positive-distance sites are not independently verified islands.",
53:"Additional analyses examined taxonomy, sampling effort, regional contrasts and alternative pollinator measures (Section S6).",
56:"Self-compatibility increased with isolation in all four regions (Figure 2; nominal p = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Across each region’s central 90% distance support, predicted prevalence increased by 2.7–7.3 percentage points. Selfing mating systems increased in the first three regions, and autonomous selfing increased in northern high latitudes and the tropics. Floral associations were more variable: shallow/open tubes increased in northern high latitudes but decreased in southern extratropics in the binary trait models (Figure S11; Table S2).",
57:"The four positive self-compatibility associations persisted in WCVP-compatible floras; other trait associations were more sensitive to evidence scope and the classifiable-species denominator (Section S3).",
58:"Among the same documented species in northern midlatitude floras and candidate mainland pools, realised selfing showed a more positive island–mainland contrast than self-compatibility (+6.98 percentage points, 95% block interval 4.83–9.03; 606 islands; Table S9a).",
62:"After accounting for reproductive assurance, accessibility increased with isolation in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913; Figure 3). Point estimates were also positive in northern midlatitudes and southern extratropics, but neither reached the adjusted significance threshold. Tropical Direct-only support depended on the reproductive-score definition: the ordinary Direct sensitivity had q = 0.1267, whereas restricting reproductive scores to all three directly documented components retained adjusted support in both northern high latitudes and the tropics (q = 0.0376 for each; Section S4).",
63:"Reproductive-assurance scores increased with isolation in all four regions, whereas colour responses varied geographically (Figure S12; Section S4).",
67:"In tropical floras, access-related traits changed in opposite directions. Among 257 islands, predicted radial prevalence rose from 59.8% to 74.9% among deep flowers but fell from 88.6% to 82.7% among shallow/open flowers across the central 90% isolation range. The difference in their slopes was 0.02762 (95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221; Figure 4a,b).",
68:"The contrast persisted after whole-flora reproductive adjustment and after separate adjustment for self-compatibility or autonomous selfing among matched morphology carriers (Figure 4c). It was not reproduced in the much smaller High-only cohort (Section S4).",
69:"Relative to candidate mainland pools, 666 tropical floras contained 10.99 percentage points more radial–deep flowers (block interval 8.96–13.31) and 1.37 points fewer bilateral–deep flowers. The radial–deep covariance difference was predominantly between genera, suggesting that taxonomic representation contributes to floral reassembly (Figure S13; Table S9b).",
73:"Across 2,969 pollen-addition records, pollen limitation increased with isolation (β = 0.09191, SE = 0.03806, p = 0.01594; Figure 5a). The association persisted within positive-distance sites (252 sites; β = 0.22031, p = 0.02459, with distance restandardised within this subset; Section S5).",
76:"Both Direct trait scores were associated with lower contemporary pollen limitation (Figure 5b,c): reproductive assurance (455 species, 409 publications; β = −0.29830, SE = 0.10352, p = 0.00417) and floral accessibility (143 species, 143 publications; β = −0.29566, SE = 0.12896, p = 0.02334).",
77:"Autonomous or delayed selfing, radial symmetry and generalised form were also associated with lower pollen limitation; compatibility alone was imprecise (Figure S6; Section S5).",
80:"Native bee richness declined with isolation in both matched cohorts, consistent with the published gradient [29] (Figure S14A).",
81:"At comparable isolation and other covariates, northern islands with fewer native bee species had more shallow/open flowers (β = −0.047819, 95% CI −0.077665 to −0.017972; Holm p = 0.041489). The association persisted after self-compatibility adjustment (β = −0.044626, 95% CI −0.075243 to −0.014009; Holm p = 0.048682; Figure 6). The corresponding tropical association and regional contrast were unsupported. In the northern cohort, isolation alone had a near-zero depth association (p = 0.911; Figure S14C).",
82:"Genus-reference composition accounted for most of the northern richness–depth association (Figure S14D; Section S6).",
143:"Original sources and GBIF download identifiers are documented in Section S1. The rights-filtered derivative contains 46,274 of 222,688 resolved trait cells. The companion archive includes aggregate model results, figure inputs and rendering code; the open derivative alone cannot refit all models. Source-specific access arrangements and versioned reconstruction code remain to be finalised before submission (Section S7).",
}
remove={21,33,38,59,60,64,65,70,74,78}
# rewrite only the exact destinations of the old appendix references, leaving figure/table IDs stable.
def refs(t):
 # ranges are resolved before simple substitution
 pairs=[
 ('Appendices S10, S14 and S17','Section S6'),('Appendices S8 and S13','Section S4'),('Appendices S9 and S13','Section S4'),('Appendices S2 and S7','Sections S2 and S7'),
 ('Appendix S3.1','Section S3.2'),('Appendix S12','Section S1.3'),('Appendix S15','Section S3.4'),('Appendix S16','Section S4.4'),('Appendix S14','Section S6'),('Appendix S13','Section S4'),('Appendix S11','Section S3.3'),('Appendix S10','Section S6.2'),('Appendix S17','Section S6.3'),
 ('Appendix S18','Section S7.2'),('Appendix S8','Section S4.2'),('Appendix S9','Section S4.3'),('Appendix S7','Section S7'),('Appendix S6','Section S5.2'),('Appendix S5','Section S5.1'),('Appendix S4','Section S4'),('Appendix S3','Section S3'),('Appendix S2','Section S2'),('Appendix S1','Section S1')]
 for a,b in pairs:t=t.replace(a,b)
 return t
for i,p in enumerate(mp):
 if i in remove:delete(p);continue
 t=ed.get(i,p.text);t=refs(t)
 if t!=p.text:setp(p,t)
# Retain H3 atomic coefficients and the interpretation but avoid a numerical catalogue in the main text; SI already has the complete table.
# SI hierarchy: S1/S2 shared inputs; S3–S6 H1–H4; S7 access/figure gallery.
head={
3:('S1. Geographic data and study scope','Heading 1'),4:('S1.1 Island sampling and coastline distances','Heading 2'),5:('Island units','Heading 3'),11:('S1.2 Distance algorithm and validation','Heading 2'),15:('S1.3 Data sources and acquisition','Heading 2'),16:('S1.3.1 GBIF occurrence acquisition','Heading 3'),18:('S1.3.2 Geographic and climatic sources','Heading 3'),21:('S1.3.3 External datasets','Heading 3'),
24:('S2. Trait database construction and validation','Heading 1'),25:('S2.1 Island floras and evidence interpretation','Heading 2'),27:('Occurrence-based floras','Heading 3'),30:('S2.2 Species lists, evidence extraction and linkage','Heading 2'),
39:('S3. H1 — Reproductive assurance','Heading 1'),40:('S3.1 Trait-specific responses to isolation','Heading 2'),49:('S3.2 Numerical stability of H1 estimates','Heading 2'),51:('S3.3 Matched-carrier inference','Heading 2'),52:('Regional reproductive and floral recurrence','Heading 3'),54:('S3.4 Tube-depth denominator sensitivity','Heading 2'),108:('S3.5 Reproductive strategies relative to mainland pools','Heading 2'),
58:('S4. H2 — Floral accessibility and trait combinations','Heading 1'),59:('S4.1 Reproductive assurance and accessibility scores','Heading 2'),71:('S4.1.1 Complete-three-component sensitivity','Heading 3'),75:('S4.1.2 Colour and floral architecture','Heading 3'),78:('S4.2 Depth-dependent floral symmetry','Heading 2'),80:('S4.2.1 Estimand and support','Heading 3'),88:('S4.2.2 Evidence-grade and matched-island sensitivity','Heading 3'),90:('S4.2.3 Measured reproductive assurance','Heading 3'),95:('S4.2.4 Depth-specific decomposition','Heading 3'),104:('S4.2.5 Taxonomic composition and geographic transfer','Heading 3'),
106:('S4.3 Floral composition relative to mainland pools','Heading 2'),113:('S4.3.1 Joint architecture and covariance','Heading 3'),118:('S4.3.2 Depth-conditional composition','Heading 3'),124:('S4.4 Dispersal and life form','Heading 2'),128:('S4.5 Extended floral sensitivity analyses','Heading 2'),
130:('S5. H3 — Experimental pollen limitation','Heading 1'),131:('S5.1 H3a — Pollen limitation along isolation gradients','Heading 2'),143:('S5.2 H3b — Trait scores and pollen limitation','Heading 2'),101:('S5.3 Joint architecture and pollen limitation','Heading 2'),
157:('S6. H4 — Native bee richness and floral architecture','Heading 1'),158:('S6.1 Native bee richness and floral composition','Heading 2'),160:('S6.1.1 Island matching and models','Heading 3'),163:('S6.1.2 Matched-link sensitivity panels','Heading 3'),165:('S6.1.3 Source-only geographic checks','Heading 3'),168:('S6.1.4 Taxonomic composition and alternative explanations','Heading 3'),176:('S6.2 Alternative pollinator measures','Heading 2'),178:('S6.3 Functional-substitution tests','Heading 2'),
180:('S7. Interpretation, data access and figures','Heading 1'),181:('S7.1 Interpretation and data access','Heading 2'),186:('Reproducibility and access','Heading 3'),189:('S7.2 Supplementary figures by hypothesis','Heading 2')}
for i,(t,style) in head.items():heading(sp[i],t,style)
# Move H1 mainland comparison and H3 direct test + moderation under respective hypotheses (with tables).
move(108,113,58)
insert_before(sp[109],"The mainland comparison uses the candidate GIFT pools described in S4.3. Each island is compared with the five nearest mainland regions; these are potential comparison pools rather than demonstrated ancestral sources.")
move(101,104,157)
move(183,186,157)
insert_before(sp[183],"S5.4 Prospective support and distance-by-trait moderation",'Heading 2')
# Transfer numerical provenance / qualifications explicitly from main to SI where not already supplied or clarify existing information.
insert_before(sp[30],"Among the 1,039,757 island–species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary analysis retains all recorded origin states. The WCVP sensitivity is described in S3.1.")
insert_before(sp[160],"On the matched depth cohorts the original two-test isolation–richness family had Holm p = 0.024012 (northern midlatitudes) and 0.010558 (tropics). Shallow/open tube prevalence was the only endpoint supported in both the 14-test endpoint and eight-test SC-conditioned families.")
insert_before(sp[50],"The numerical checks assess recovery of the original model estimates and nominal test decisions, rather than independent biological replication.")
insert_before(sp[75],"Reproductive-assurance scores increased with isolation in all four regions, with nominal support in the tropical and southern strata. Selfing-adjusted plain colour increased in southern extratropical floras (Figure S12).")
insert_before(sp[88],"The tropical matched symmetry contrast uses 257 islands and 718 species. Unadjusted and adjusted component slopes and their paired differences are reported below; the High-only cohort did not reproduce the contrast.")
# Correct internal references and eliminate obsolete summary duplication.
setp(sp[2],"Sections S1–S2 describe data construction; S3–S6 correspond to H1–H4; S7 provides data access and the figure gallery. Exhibit numbers (Tables S1–S17 and Figures S1–S14, including archived exhibits) remain stable to match the frozen output files; the section-number crosswalk is in REVIEWER_DATA.zip. The gallery index identifies the section for each figure. Citations follow the main manuscript.")
setp(sp[129],"The complete record preserves the extended paired-trait, evidence-grade and candidate-mainland analyses in S4.2–S4.4, with the original output identifiers. High-only and literal-native support remains limited.")
setp(sp[190],"The gallery follows the data and hypothesis sequence: geography (Figure S1), trait construction (Figure S9), H1 (Figures S7 and S11), H2 (Figures S3, S12, S4, S8 and S13), H3 (Figures S5 and S6) and H4 (Figure S14). Figures S2 and S10 and their captions are available in REVIEWER_DATA.zip. Figure S11 includes the Direct-only contrasts shown in Figure S2.")
# Keep stable exhibit numbering because it appears in immutable artwork and machine-readable tables.
for p in s.paragraphs:
 t=refs(p.text)
 t=t.replace('a separate analysis (S9)','a separate analysis (Section S4.3)').replace('See S14.3–S14.4','See S6.1.3–S6.1.4').replace('given in S14.1','given in S6.1.1').replace('summarised in S10 and S17','summarised in S6.2 and S6.3').replace('See S7 for data access','See S7 for data access')
 if t!=p.text:setp(p,t)
# Reorder the figure gallery by the section each exhibit supports; retain original numbers printed on artwork.
# Each exhibit consists of caption heading, caption and image. Existing page breaks are rebuilt.
gallery=list(range(191,234))
for i in gallery:
 if sp[i]._p.xpath('.//w:br[@w:type="page"]'):delete(sp[i])
# Use a page break before each gallery group/page; two compact plots share a page where feasible.
figure_groups=[[191],[216],[209,220],[194,223],[198,212],[227],[202,205],[231]]
assert sorted(x for g in figure_groups for x in g)==[191,194,198,202,205,209,212,216,220,223,227,231]
for n,g in enumerate(figure_groups):
 if n:
  br=s.add_page_break()
  # already appended after previous group
 for idx in g:
  for j in range(idx,idx+3):
   s._body._body.insert(len(s._body._body)-1,sp[j]._p)
# gallery now follows its heading in S1/S2/H1/H2/H3/H4 order.

# Preserve all display artwork and tables; render, do not refit anything.
assert Counter(tuple(tuple(c.text for c in r.cells) for r in t.rows) for t in s.tables)==tables_before
assert len(m.inline_shapes)==6 and len(s.inline_shapes)==12 and len(s.tables)==17
# Generate consistent source Markdown from the final Word documents, including all native SI tables and captions.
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
for d,name in [(m,'01_Manuscript'),(s,'02_Supplementary_information')]:
 d.save(out/(name+'.docx'))
(out/'MANUSCRIPT.md').write_text(md_export(m,True))
(out/'SUPPLEMENTARY_INFORMATION.md').write_text(md_export(s))
captions=[]
for i in [146,150,154,158,162,166]:
 captions.append('**'+mp[i].text+'.** '+mp[i+1].text)
(out/'CAPTIONS.md').write_text('# Main figure captions\n\n'+'\n\n'.join(captions)+'\n')
assert img_hash(main_dir/'REVIEWER_FILES/01_Manuscript.docx')==img_hash(out/'01_Manuscript.docx')
assert img_hash(si_dir/'02_Supplementary_information.docx')==img_hash(out/'02_Supplementary_information.docx')
print('Main words',main_words_before,'->',sum(len(p.text.split()) for p in m.paragraphs))
print('SI words',sum(len(p.text.split()) for p in s.paragraphs),'17 tables, 12 images; main 6 images unchanged')
