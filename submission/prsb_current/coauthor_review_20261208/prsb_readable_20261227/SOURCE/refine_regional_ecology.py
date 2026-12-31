"""Scoped narrative revision over 36c35e7; no model, figure, table or data edits."""
from pathlib import Path
from copy import deepcopy
import sys,re,zipfile,hashlib
from docx import Document
from docx.shared import Pt
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph
src,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True)
main=Document(src/'01_Manuscript.docx')
si=Document(src/'02_Supplementary_information.docx')
def replace(d,key,value):
    hits=[p for p in d.paragraphs if p.text.startswith(key)]
    assert len(hits)==1,(key,len(hits))
    p=hits[0]; assert len(p.runs)==1,(key,len(p.runs))
    p.runs[0].text=value
def set_fragment(d,old,new):
    hits=[p for p in d.paragraphs if old in p.text]
    assert len(hits)==1,(old,len(hits))
    p=hits[0];assert len(p.runs)==1
    p.runs[0].text=p.text.replace(old,new)
# Maintain existing numbered citation order; insert Sakhalkar after [40], shift only sampling references.
set_fragment(main,'[41,42]','[42,43]')
set_fragment(si,'[41,42]','[42,43]')
ref=next(p for p in main.paragraphs if p.text.startswith('Meyer C, Weigelt P'))
clone=deepcopy(ref._p);ref._p.addprevious(clone);p=Paragraph(clone,ref._parent)
for r,t in zip(p.runs,['Sakhalkar SP, Blüthgen N, Burkle LA, CaraDonna P, Dalsgaard B, Dormann CF, Kaiser-Bunbury CN, Knight TM, Ollerton J, Resasco J et al. 2026 Global patterns in plant–pollinator specialization. ','Nat. Ecol. Evol.',', 10, 1886–1899. (doi:10.1038/s41559-026-03170-7).']):r.text=t
set_fragment(main,'and mutualisms shape insular plant diversity [11].','and dependence on mutualists disproportionately contributes to the depletion of tropical island plant diversity relative to mainland diversity [11].')
replace(main,'Island floras exhibit a recurring reproductive response',"""Island floras combine a geographically recurrent reproductive response with variable floral architecture. Self-compatibility increased with isolation in all four regions, whereas floral accessibility showed strongest support in northern high latitudes and the tropics, and tropical floral configurations reorganised across the gradient. Both trait dimensions corresponded to lower pollen limitation, while native bee richness was associated with floral openness in northern midlatitudes. The shared value of reproductive assurance across regions therefore need not entail shared floral morphology. This distinction connects the reproductive consequences of isolation to regional differences in the organisms available to assemble and maintain island plant–pollinator interactions.""")
replace(main,'Self-compatibility was the most geographically recurrent reproductive association.',"""Self-compatibility was the most geographically recurrent reproductive association. Grossenbacher et al. [8] found self-compatible taxa overrepresented on islands but detected no near–far difference; broader cross-family analyses identified moderate colonisation advantages for self-compatible and autofertile species [9]. Zell et al. [10] linked island occurrence to breeding system and arrival opportunity. Across continuous isolation gradients, our estimates increased by 2.7–7.3 percentage points in every region, including the tropics and southern extratropics, and remained positive in WCVP-compatible floras. This recurrence complements Delavaux et al. [11], who identified mutualist dependence as an important filter contributing to the reduced latitudinal diversity gradient on oceanic islands. Whereas their study addressed the depletion of mutualist-associated species, ours identifies a reproductive trait associated with the composition of increasingly isolated floras. The convergence in self-compatibility is consistent with Baker's law even where mainland diversity and potential mutualist assemblages differ. Autonomous selfing, however, increased most clearly in northern high latitudes and the tropics; compatibility is a capacity, not necessarily visitor-independent pollen transfer (table S3).""")
replace(main,'Regional floral architecture beyond reproductive assurance','Floral architecture varies with geography and trait combinations')
replace(main,'The geographic pattern of floral accessibility adds',"""Floral accessibility shows a different geographic pattern. Trethowan et al. [31] found that flower openness increased with isolation in Malesian floras, and Zell et al. [10] showed that floral symmetry and breeding system jointly relate to island occurrence. Our results extend this tropical observation to northern high latitudes and show that the association remains after conditioning on measured reproductive assurance, including the complete-three-component Direct comparison. All four regional accessibility slopes were positive, but northern midlatitude and southern extratropical associations lacked adjusted support (tables S4–S5). Individual traits add further complexity: shallow/open tubes increased in northern high latitudes but decreased in southern extratropics in the primary binary models, while plain colour increased in the southern extratropics after reproductive adjustment (figures S4 and S6). The southern depth association weakened under the WCVP restriction. Accessibility is thus not a single morphological endpoint; floras can show similar aggregate directions while differing in their component traits.""")
replace(main,'The tropical results reveal that floral reassembly',"""In tropical floras, radial symmetry becomes more frequent among deep flowers but less frequent among shallow/open flowers. Previous Pacific island–mainland studies demonstrated context-dependent changes in floral size [12,13]; our assemblage-level results extend this perspective to joint traits governing floral access and visitor positioning [31,32,33]. The tropical enrichment of radial–deep flowers relative to candidate mainland pools, and the predominantly between-genus covariance contribution, link floral reassembly to island disharmony: König et al. [4] showed that higher taxa are unevenly represented relative to mainland source pools. Differences in lineage representation can therefore reshape the combinations of floral traits found on islands, without requiring uniform simplification within lineages. This perspective connects trait coordination [14] to functional island biogeography [34]; dispersal and life-form contrasts supply additional assembly context [35,36,37]. The depth-specific contrast is well resolved in the tropical cohort; paired-carrier coverage limits comparable inference at northern high latitudes and in the southern extratropics (section S4).""")
replace(main,'The two trait dimensions have a shared functional association',"""Despite their different geographic patterns, both trait dimensions corresponded to lower pollen limitation in GloPL experiments. Prior work connected pollen limitation to pollinator dependence, plant traits and land use [22,23]; here the same functional scores used in the floristic analyses relate to lower limitation, alongside a positive continental-coast distance gradient distinct from species' range position [24]. Autonomous selfing, radial symmetry and generalised form each show negative associations. Reduced reliance on external pollen transfer and easier structural access to visitors may thus both matter for reproduction in isolated floras. This provides a functional link between the establishment perspective of Baker's law and floral ecology, rather than treating floral form solely as a correlate of selfing. The experimental comparisons describe average limitation in separate scored cohorts, not regional differences in buffering against isolation (tables S14–S16).""")
replace(main,'Equally isolated islands need not offer',"""Equally isolated islands need not offer equivalent opportunities for animal-mediated pollination. Marshall et al. [29,30] documented global bee-richness gradients; here native bee richness declined with isolation in both northern midlatitude and tropical cohorts, yet shallow/open flowers were more frequent on bee-poor islands only in the supported northern comparison at comparable isolation and self-compatibility. The corresponding tropical slope and region contrast were unsupported. Oceanic island networks show fewer interactions and greater plant niche overlap [38], and loss of long-tongued pollinators can shift visitation niches [39] without guaranteeing equivalent pollination function [40]. Global network analyses likewise identify nonlinear, hemispherically asymmetric and taxon-dependent geographic patterns of specialisation, with climate often more informative than latitude alone [41]. These findings motivate interpreting tropical and extratropical floras in terms of their regional pollinator and plant pools, rather than assuming that latitude or bee richness alone determines floral architecture. Our northern genus-reference decomposition further indicates that compositional differences matter. Regional differences in functional visitor composition and morphological matching are plausible ecological contributors to the floral patterns, to be resolved by local interaction and pollen-delivery studies.""")
replace(main,'The recurring assurance pattern and geographically variable floral results',"""These patterns describe contemporary recorded floras, integrating colonisation, lineage sorting and potentially local evolution. Uneven GBIF recording [42,43], 69.83% trait-axis coverage and unresolved origin for 83.65% of occurrence pairs delimit inference; WCVP and evidence-grade comparisons address these sources of variation (sections S2–S4). Trait-prevalence tests are nominal and retrospective, and regional support patterns do not by themselves establish a region-by-isolation interaction. Direct measurements of pollen receipt and reproductive success would clarify how regional plant and visitor pools generate the observed trait combinations.""")
replace(main,'Island isolation is associated with a recurrent shift',"""Island isolation is associated with increasing self-compatibility across all four regions, while floral architecture varies geographically and exhibits depth-dependent reassembly in the tropics. Both dimensions correspond to lower experimental pollen limitation, and native bee richness provides complementary ecological context in northern midlatitudes. Together, the results extend the island mutualism-filtering and disharmony perspectives to reproductive trait composition: a recurring shift towards reproductive assurance coexists with regional variation in the ways flowers are configured for animal visitors.""")
# SI: regional comparison of existing estimands, not another result family.
replace(si,'All eight estimates are positive.',"""All eight estimates are positive; adjusted support is strongest in northern high latitudes and the tropics. Tropical Direct-only is nominally positive but not FDR-supported. See S7 for synthesis.""")
replace(si,'The floristic analyses identify recurrent self-compatibility',"""Across four strata, self-compatibility increases; accessibility support is strongest in northern high latitudes and the tropics (S3, tables S4–S5). Southern extratropical assemblages show a positive composite slope, negative primary shallow/open-tube slope and increased adjusted plain colour; WCVP weakens the depth result. The tropical paired contrast is fitted on 257 islands; northern high-latitude and southern cohorts lack paired-carrier support. The tropical-minus-northern-midlatitude spatial interval excludes zero, but its joint sensitivity range includes zero (table S6). Candidate-mainland contrasts and genus decomposition address assembly (table S9); GloPL associations pool species across regions and bee-richness regional contrasts are unsupported (S5–S6). This links mutualist filtering [11], disharmony [4] and geographic specialisation [41] without identifying causal visitor or demographic processes.""")
# verify every numerical table, figure, and all method/results/abstract paragraphs not edited.
oldmain=Document(src/'01_Manuscript.docx');oldsi=Document(src/'02_Supplementary_information.docx')
def tablevals(d):return [[[c.text for c in r.cells] for r in t.rows] for t in d.tables]
assert tablevals(si)==tablevals(oldsi)
def media(f):
 with zipfile.ZipFile(f) as z:return {n:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('word/media/')}
# Let the first figure and first SI gallery page follow brief disclosures without an artificial blank page.
f1=next(p for p in main.paragraphs if p.text.startswith('Figure 1. Global floras'))
f1.paragraph_format.page_break_before=False
mp=main.paragraphs; idx=next(i for i,p in enumerate(mp) if p.text.startswith('Figure 2. '))
br=mp[idx-1];assert not br.text.strip() and br._p.xpath('.//w:br') and not br._p.xpath('.//w:drawing')
mp[idx].paragraph_format.page_break_before=True
br._p.getparent().remove(br._p)
sp=si.paragraphs; idx=next(i for i,p in enumerate(sp) if p.text.startswith('S7.2 Supplementary'))
br=sp[idx-1];assert not br.text.strip() and br._p.xpath('.//w:br')
br._p.getparent().remove(br._p)
main.styles["Normal"].paragraph_format.line_spacing=1.10
main.styles["Normal"].paragraph_format.space_after=Pt(4)
for d,name in [(main,'01_Manuscript'),(si,'02_Supplementary_information')]:
 d.save(out/(name+'.docx'))
 assert media(out/(name+'.docx'))==media(src/(name+'.docx'))
def section(d,start,end):
 p=[p.text for p in d.paragraphs];return p[p.index(start):p.index(end)]
assert section(main,'Materials and Methods','Discussion')==section(oldmain,'Materials and Methods','Discussion')
assert section(main,'Abstract','Introduction')==section(oldmain,'Abstract','Introduction')
def md_export(d):
 blocks=[];refnum=0;inrefs=False
 for e in d._body._body:
  if e.tag==qn('w:tbl'):
   rows=[[c.text.replace('\n',' ').replace('|','\\|') for c in r.cells] for r in Table(e,d._body).rows]
   if rows:blocks.append('\n'.join(['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']+['| '+' | '.join(row)+' |' for row in rows[1:]]))
  elif e.tag==qn('w:p'):
   p=Paragraph(e,d._body);t=p.text.strip();st=p.style.name
   if not t:continue
   if st.startswith('Heading'):
    if t=='References':inrefs=True
    elif t=='Data and code availability':inrefs=False
    blocks.append('#'*int(st.split()[-1])+' '+t)
   elif st=='List Number':
    refnum+=1;blocks.append(f'{refnum}. {t}' if inrefs else '- '+t)
   elif st=='List Bullet':blocks.append('- '+t)
   else:blocks.append(t)
 return '\n\n'.join(blocks)+'\n'
(out/'MANUSCRIPT.md').write_text(md_export(main));(out/'SUPPLEMENTARY_INFORMATION.md').write_text(md_export(si))
assert sum(p.style.name=='List Number' for p in main.paragraphs)==43
print('main words',sum(len(p.text.split()) for p in main.paragraphs),'SI tables',len(si.tables),'SI images',len(media(out/'02_Supplementary_information.docx')),'references',43)
