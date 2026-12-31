"""Narrative-only revision of Article A; no model fits or numerical inputs changed."""
from pathlib import Path
from docx import Document
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
from docx.table import Table
from docx.shared import Pt
import sys,re,json,hashlib
src=Path(sys.argv[1]);out=Path(sys.argv[2])
OLD='Reproductive assurance and floral accessibility as distinct responses to island isolation'
NEW='Reproductive assurance increases with island isolation while floral architecture varies across regions'
abstract='''Does island isolation favour a common reproductive strategy while floral architecture varies geographically? We analysed 4,379 recorded island floras using a trait database targeting 106,295 angiosperms, with 222,688 of 318,885 species–trait-axis cells resolved (69.8%). Across all four regions, predicted self-compatible species prevalence increased by 2.7–7.3 percentage points along isolation gradients. Floral accessibility increased in northern high latitudes and the tropics after accounting for reproductive assurance. Among tropical floras, radial prevalence increased from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers, a contrast that persisted after reproductive adjustment. Across 2,969 pollen-addition records, pollen limitation increased with isolation; higher reproductive-assurance (β = −0.298, p = 0.004) and accessibility (β = −0.296, p = 0.023) scores were each associated with lower limitation. Northern midlatitude islands with fewer native bee species had more shallow/open flowers at comparable isolation and self-compatibility. A geographically recurrent shift towards reproductive assurance thus coexists with regional variation and reassembly of floral architecture, revealing distinct dimensions of island plant reproduction.'''
M=[
(OLD,NEW),
('How do plants reproduce on isolated islands?',abstract),
('How do plants reproduce when compatible mates and pollinators are scarce?', '''How consistently do island plants respond to challenges of reproduction? Classic descriptions of island plants combine self-compatibility with inconspicuous, unspecialised flowers [1,2,3]. Yet the two trait dimensions have different functions: self-fertilisation can reduce reliance on pollen transfer between plants, whereas open floral architecture may facilitate access by animal visitors. Island floras also reflect geographic source pools and ecological filtering [4]. If reproductive assurance is a recurring response to isolation but the available pollination environments vary, breeding systems and floral architecture need not share a universal trajectory. We examine this contrast across the world's island floras and connect it to experimental pollen limitation and the pollinator environment.'''),
('Baker\'s law predicts', '''Baker's law predicts that uniparental reproduction facilitates establishment after long-distance dispersal [5,6,7]. Self-compatibility and autofertility are overrepresented on islands, yet previous comparisons found no near–far difference in self-compatibility [8,9]. Breeding system, lifespan, symmetry and arrival opportunity also influence island occurrence [10], and mutualisms shape insular plant diversity [11]. We ask whether reproductive assurance increases repeatedly along continuous isolation gradients across four geographic regions, distinguishing self-compatibility (the capacity for self-fertilisation), realised mating system and autonomous selfing (pollen transfer without visitors).'''),
('Floral architecture determines', '''Floral architecture determines how animal visitors approach rewards and reproductive organs; accessible organs may benefit from outcross pollen even if a plant can self-fertilise. Island–mainland comparisons show heterogeneous changes in flower size [12,13] and geographic variation in trait combinations [14]. The selfing syndrome links reduced floral investment to self-fertilisation [15], whereas pollination syndromes link suites of floral traits to animal visitors [16,17]. The association between self-compatibility and radial symmetry in island occurrence [10] raises two questions: does floral accessibility vary with isolation beyond measured reproductive assurance, and do flower traits change together rather than along a single simplification axis? We examine regional accessibility patterns and the joint configuration of symmetry and tube depth.'''),
('For either trait dimension to be relevant', '''Pollen-addition experiments offer a functional link between floristic patterns and reproduction by quantifying the gain from supplemental pollen [18,19]. Global analyses of GloPL [20,21] have related pollen limitation to plant traits, pollinator dependence and land use [22,23]. We ask whether pollen limitation increases with distance from continental coastlines, a geographic dimension distinct from position within a species’ range [24], and whether the same reproductive-assurance and accessibility scores used to characterise island floras are associated with lower experimental pollen limitation.'''),
('Finally, geographic separation', '''Geographic separation and the local pollinator community describe different ecological aspects of isolation. At similar distances from continents, islands can differ in native bee richness. We therefore ask whether native bee richness corresponds to shallow/open floral prevalence after accounting for geographic isolation and self-compatibility. Together, the four questions distinguish the recurrence of reproductive assurance, geographic variation and reassembly of floral architecture, their relation to pollen limitation, and the pollinator-community context (figure 1).'''),
('Reproductive assurance across isolation gradients','Recurrent reproductive assurance across isolation gradients'),
('Floral accessibility and architecture beyond reproductive assurance','Regional variation and reassembly of floral architecture'),
('We fitted equal-island linear models', '''We fitted equal-island linear models of reproductive assurance against isolation, and accessibility against isolation conditional on reproductive assurance, log area and climate PC1–4. Plain-colour prevalence used a beta-binomial model with the same reproductive adjustment. Each regional fit required at least 50 islands. Spatial-block finite-cluster intervals and Benjamini–Hochberg FDR adjustment covered the eight region-by-response tests for accessibility and plain colour within each evidence scope. The accessibility model estimates the isolation association conditional on measured reproductive assurance.'''),
('Self-compatibility increases across all four regions','Reproductive assurance recurs across all four regions'),
('Self-compatibility increased with isolation in all four regions', '''Self-compatibility increased with isolation in all four regions (figure 2; nominal p = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Predicted prevalence increased by 2.7–7.3 percentage points across each region’s central 90% distance support. Selfing mating systems increased in the first three regions and autonomous selfing in northern high latitudes and the tropics; reproductive-assurance scores increased in all four regions (electronic supplementary material, figure S6). In contrast, individual floral associations varied: shallow/open tubes increased in northern high latitudes but decreased in southern extratropics in the binary trait models (figure S4; data table D2).'''),
('Floral accessibility increases beyond reproductive assurance in two regions','Floral accessibility varies regionally beyond reproductive assurance'),
('After accounting for reproductive assurance, accessibility', '''The accessibility–isolation association was positive after conditioning on reproductive assurance in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913; figure 3). Point estimates were also positive in northern midlatitudes and southern extratropics, but neither met the adjusted significance threshold. Restriction to all three directly documented reproductive components retained adjusted support in both northern high latitudes and the tropics (q = 0.0376 for each); the ordinary tropical Direct sensitivity had q = 0.1267 (section S4).'''),
('Reproductive-assurance scores increased with isolation in all four regions, whereas colour','Colour responses also varied geographically (electronic supplementary material, figure S6; section S4), indicating that the accessibility pattern does not imply a uniform change in floral display.'),
('Depth-dependent floral reassembly in the tropics','Opposing symmetry responses reorganise tropical floral architecture'),
('In tropical floras, access-related traits changed in opposite directions.', '''The regional accessibility pattern conceals striking differences among floral architectures. Among 257 tropical islands, predicted radial prevalence increased from 59.8% to 74.9% among deep flowers but declined from 88.6% to 82.7% among shallow/open flowers across the central 90% isolation range. The difference in their slopes was 0.02762 (95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221; figure 4a,b).'''),
('The contrast persisted after whole-flora reproductive adjustment', '''This reassembly persisted after adjustment for whole-flora reproductive scores and after separate adjustment for self-compatibility or autonomous selfing among matched morphology carriers (figure 4c; the much smaller High-only cohort did not reproduce the contrast, section S4).'''),
('Reproductive assurance and floral accessibility as complementary responses','Geographically recurrent assurance and variable floral architecture'),
('The familiar association between island isolation', '''Island floras exhibit a recurring reproductive response without converging on a single floral architecture. Self-compatibility increased with isolation in every geographic region, while accessibility associations were supported in two regions and tropical flower configurations reorganised across the gradient. Both reproductive assurance and accessibility corresponded to lower pollen limitation in an independent experimental dataset; northern bee richness was associated with floral openness at comparable isolation. Together, these results extend the island syndrome from a single selfing–simplification axis to two complementary dimensions of island plant reproduction: reduced dependence on pollinators and accessibility to animal visitors. Their geographic patterns need not coincide.'''),
('Baker’s law along continuous isolation gradients','Reproductive assurance as a geographically recurrent response'),
('Floral architecture changes beyond reproductive assurance','Regional floral architecture beyond reproductive assurance'),
('Open flowers need not be a by-product of selfing.', '''The geographic pattern of floral accessibility adds a dimension to the recurring reproductive association. Trethowan et al. [31] documented greater openness with isolation in Malesian floras, while Zell et al. [10] showed that radial symmetry and breeding system interact in island occurrence. Here structural accessibility, defined independently of three reproductive components, increases with isolation in northern high latitudes and the tropics after conditioning on the reproductive score. The associations also persist in the complete-three-component Direct comparison. This makes floral accessibility a measurable axis of variation beyond reproductive assurance.'''),
('The tropical results show why a single axis', '''The tropical results reveal that floral reassembly cannot be reduced to a single simplification gradient: radial symmetry becomes more prevalent among deep flowers but less prevalent among shallow/open flowers. Pacific island–mainland comparisons have identified context-dependent changes in floral size [12,13]; the present results extend this perspective to the joint configuration of structural traits that constrain visitor behaviour [31,32,33]. Tropical islands also contain more radial–deep flowers than candidate mainland pools, with much of the covariance difference attributable to between-genus composition. The association thus connects floral trait coordination [14] to functional island biogeography [34] and suggests that changes in taxonomic representation contribute to the configuration of island flowers. Dispersal and life-form comparisons provide further assembly context [35,36,37] (section S4.4).'''),
('Experimental pollen limitation connects the two trait dimensions','Pollen limitation links recurrent assurance and floral accessibility'),
('Why might both reproductive assurance and floral accessibility matter?', '''The two trait dimensions have a shared functional association despite their different geographic patterns. Higher reproductive-assurance and accessibility scores correspond to lower pollen limitation in GloPL experiments. Previous analyses linked pollen limitation to pollination strategy, plant traits and land-use context [22,23]; we relate these experiments to trait dimensions observed in island floras and identify a positive continental-coast distance gradient distinct from range-position limitation [24]. Autonomous selfing is especially closely associated with lower limitation, as are radial symmetry and generalised form. These associations illustrate how reduced reliance on external pollen transfer and structural access for visitors can both be relevant to reproduction. They describe separate species cohorts and average pollen limitation, rather than a demonstrated buffering of the isolation gradient (electronic supplementary material, tables S14–S16).'''),
('The pollinator community adds a second ecological gradient','Pollinator-community context of regional floral structure'),
('Equally isolated islands need not offer', '''Equally isolated islands need not offer the same opportunities for animal-mediated pollination. Marshall et al. [29,30] established global island bee-richness gradients. Northern midlatitude islands with fewer native bee species contain more shallow/open flowers at comparable isolation and self-compatibility, even where distance alone does not predict this floral component. This resembles geographic variation in plant–pollinator interactions [38] and insular niche shifts where long-tongued pollinators are scarce [39]. Genus-reference composition accounts for most of the northern association. The corresponding tropical association and regional contrast were unsupported, so the northern result provides ecological context for floral composition rather than a universal explanation. Functional diversity and trait matching [40] are natural next dimensions for local visitor and pollen-delivery studies.'''),
('Our assemblage data describe recorded floristic composition', '''The recurring assurance pattern and geographically variable floral results describe contemporary recorded floristic composition, combining colonisation, lineage sorting and potentially local evolution. Uneven GBIF recording [41,42], 69.83% trait-axis coverage and unresolved origin for 83.65% of occurrence pairs delimit the inference; evidence-grade and WCVP sensitivities address these sources of variation (sections S2–S4). The trait-prevalence tests are nominal and retrospective, and regional support patterns do not establish a formal region-by-isolation interaction. Direct measurements of effective visits, pollen receipt and reproduction could resolve the mechanisms that generate the two trait dimensions within island populations.'''),
('The reproductive composition of island floras is not captured', '''Island isolation is associated with a recurrent shift towards reproductive assurance, exemplified by increasing self-compatibility across all four regions, while floral architecture exhibits geographic variation and depth-dependent reassembly in the tropics. Both dimensions correspond to lower experimental pollen limitation, and native bee richness adds a complementary ecological perspective in northern midlatitudes. The coexistence of recurring assurance and regionally variable architecture provides a multidimensional view of island reproduction: reduced dependence on pollinators and greater accessibility to them need not follow the same geographic trajectory.'''),
('Figure 1. Global data and analytical framework for island plant reproduction','Figure 1. Global floras, trait evidence and analytical framework'),
('Figure 2. Self-compatibility increases with isolation in all four regions','Figure 2. A recurring increase in self-compatibility across all four regions'),
('Figure 3. Floral accessibility increases with isolation in two regions after accounting for reproductive assurance','Figure 3. Regional variation in assurance-adjusted floral accessibility'),
('Figure 4. Tropical floral reassembly depends on tube depth','Figure 4. Opposing symmetry responses reorganise tropical floral architecture'),
('Figure 6. Shallow/open flowers are more prevalent on northern islands with fewer native bee species','Figure 6. Floral openness and native bee richness across matched regions')
]
S=[
(OLD,NEW),
('Sections S1–S2 describe data construction;', '''Sections S1–S2 document the geographic sampling frame, target species and resolved trait-axis evidence. S3 evaluates recurrent reproductive assurance and individual floral responses; S4 develops the regional architecture and tropical reassembly findings. S5 and S6 link the measured trait dimensions to pollen limitation and the pollinator-community context. S7 provides data access and the figure gallery. Tables S1–S17 and figures S1–S12 follow SI order; data tables D1–D9 are electronic. The crosswalk in REVIEWER_DATA.zip links current IDs to frozen files. Citations follow the manuscript.'''),
('S3. Reproductive assurance across isolation gradients','S3. Recurrent reproductive assurance across isolation gradients'),
('Recurrent reproductive responses with regional floral differences','Recurrent reproductive responses and geographically variable floral traits'),
('S4. Floral accessibility and trait combinations','S4. Regional floral accessibility and trait reassembly'),
('S4.2 Depth-dependent floral symmetry','S4.2 Depth-dependent symmetry and tropical floral reassembly'),
('The floristic analyses describe assemblage composition;', '''The floristic analyses identify recurrent self-compatibility and geographic variation in floral accessibility and joint morphology. Pollen-addition experiments relate the same trait dimensions to current pollen limitation, and native bee richness provides pollinator-community context. These complementary lines of evidence describe contemporary assemblage composition and reproductive associations; they do not distinguish colonisation, lineage sorting and in-situ evolution.'''),
('Figure S4. Recurrent self-compatibility and variable floral associations','Figure S4. Recurrent self-compatibility and geographically variable floral associations'),
('Figure S6. Floral accessibility beyond measured reproductive traits','Figure S6. Recurrence and geographic variation across reproductive and floral scores'),
('Figure S8. Post-hoc tropical symmetry-by-depth response','Figure S8. Tropical floral reassembly: symmetry-by-depth sensitivity'),
]
def setp(p,t):
 if p.text==t:return
 if p.runs:
  p.runs[0].text=t
  for r in p.runs[1:]:r.text=''
 else:p.add_run(t)
def edit(d,rules,label):
 hit=[0]*len(rules)
 for p in d.paragraphs:
  for i,(key,value) in enumerate(rules):
   if p.text==key or p.text.startswith(key):
    setp(p,value);hit[i]+=1;break
 missing=[k for (k,v),n in zip(rules,hit) if n!=1]
 assert not missing,(label,missing,hit)
 d.core_properties.title=NEW
main=Document(src/'01_Manuscript.docx');si=Document(src/'02_Supplementary_information.docx')
edit(main,M,'main');edit(si,S,'si')
# Preserve all old numeric tables, references, and unaltered evidence outside narrative paragraphs.
assert [[c.text for r in t.rows for c in r.cells] for t in si.tables]==[[c.text for r in t.rows for c in r.cells] for t in Document(src/'02_Supplementary_information.docx').tables]
def emb(d):return [d.part.related_parts[p._p.xpath('.//a:blip')[0].get(qn('r:embed'))] for p in d.paragraphs if p._p.xpath('.//a:blip')]
for i,part in enumerate(emb(main),1):part._blob=(out/'REVIEWER_FILES/MAIN_FIGURES'/f'Figure_{i}.png').read_bytes()
# Slightly tighten review spacing to avoid a page containing only the disclosure.
main.styles['Normal'].paragraph_format.line_spacing=1.12
main.styles['Normal'].paragraph_format.space_after=Pt(4.5)
# SI figures are unchanged, including database evidence counts; captions updated.
for d,name in [(main,'01_Manuscript'),(si,'02_Supplementary_information')]:d.save(out/(name+'.docx'))
page=Document(out/'AUTHOR_ONLY/03_Title_page_TEMPLATE.docx')
for p in page.paragraphs:
 if p.text in (OLD,NEW):setp(p,NEW)
page.core_properties.title=NEW
page.save(out/'AUTHOR_ONLY/03_Title_page_TEMPLATE.docx')
def md_export(d):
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
(out/'MANUSCRIPT.md').write_text(md_export(main));(out/'SUPPLEMENTARY_INFORMATION.md').write_text(md_export(si))
cap=[]
for i,p in enumerate(main.paragraphs):
 if re.match(r'^Figure [1-6]\. ',p.text):cap.append('**'+p.text+'.** '+next(x.text for x in main.paragraphs[i+1:] if x.text))
assert len(cap)==6
(out/'CAPTIONS.md').write_text('# Main figure captions\n\n'+'\n\n'.join(cap)+'\n')
print('TITLE',len(NEW),'ABSTRACT',len(abstract.split()),'WORDS',sum(len(p.text.split()) for p in main.paragraphs))
