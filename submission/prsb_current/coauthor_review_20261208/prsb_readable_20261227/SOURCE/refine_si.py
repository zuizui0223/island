from pathlib import Path
from docx import Document
import re
import unicodedata
import sys
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path('/tmp/island_story_27')
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path('/tmp/island_si_refined')
out.mkdir(exist_ok=True)
d=Document(src/'REVIEWER_FILES/02_Supplementary_information.docx')
ps=d.paragraphs
md=(src/'SUPPLEMENTARY_INFORMATION.md').read_text()
blocks=md.split('\n\n')
changes={
2:"Supplementary methods and results follow the four hypotheses. Sections 1–2 describe geographic sampling and trait construction; Sections 3–6 give the models, estimates and sensitivity analyses for H1–H4. Section 7 describes data access and the supplementary figures. Table and appendix identifiers match the main text. The complete supplementary record in REVIEWER_DATA.zip retains extended diagnostics, source-file locators and Figures S2 and S10. Citations follow the main manuscript.",
4:"Appendix S1. Island geography and analytical coverage",
5:"S1.1 Island units and coastline distances",
6:"The geographic sampling frame comprises 8,264 island units, after excluding a GSHHG split component of continental Eurasia. Across the seven H1 outcomes, 4,379 islands entered at least one model.",
7:"Using continental coastlines reconstructed from the same GSHHG 2.3.7 high-resolution archive as the island polygons eliminated spurious zero distances for 1,113 islands originally assigned zero by a coarser coastline comparison.",
26:"The 103 GBIF spatial-block downloads are documented in Table S12 in the author-side archive (distinct DOIs, keys, submission dates, checksums and counts). Three blocks yielded no retained occurrence rows. The anonymous companion package includes block counts without author-identifying download identifiers. The DOI roster covers the acquisition campaign rather than identifying the contribution of each download to each model row. The species and island counts at successive processing stages are given in S2; original record-level rights and exact row-level reconstruction still require confirmation.",
28:"Island geography uses the GSHHG 2.3.7 high-resolution shapefile archive [25]. The source URL and archive checksum are retained in the complete supplementary record.",
29:"Climate and elevation come from the archived acquisition configuration for WorldClim 2.1, 10 arc-minute resolution (1970–2000) [27]. Island summaries use deterministic interior sampling on a 12 × 12 grid (maximum 64 points, representative-point fallback), with medians and 10th/90th percentiles. The configured variables are BIO1, BIO4, BIO5, BIO6, BIO12, BIO15, BIO18, BIO19 and elevation. PCA uses centred and scaled complete-island data, with signs oriented by the largest absolute loading; the four PCs in the archived covariate table are used for H1–H2. The original raster bytes and exact PCA reconstruction have not been reverified.",
31:"GloPL [20,21], WCVP [26] and GIFT [28] provide external experimental, floristic-origin and mainland comparison data, respectively. Source-specific access conditions are described in S7.",
34:"Appendix S2. Island floras and trait database",
35:"The island-derived plant species list defines the target universe for trait acquisition (Figure 1c; Figure S9).",
36:"S2.1 Interpretation of occurrence-based floras",
37:"GBIF records establish reported presences, not plant abundance or absence. Recorded assemblages are not complete, equal-effort island inventories; islands without usable records are not treated as trait zeros.",
38:"Collection effort, taxonomic interest and identification or coordinate uncertainty can affect observed composition [41,42]. Area, climate and spatial-block uncertainty do not correct unequal detection; the direction and size of residual sampling bias are unknown without independent inventories or repeat surveys.",
40:"S2.2 Island species lists, evidence extraction and linkage",
41:"We acquired Tracheophyta occurrences in 103 SIMPLE_CSV blocks using island polygons buffered by 2 km and simplified at 500 m for queries. Records were assigned using the exact original polygons, including boundary intersections; duplicate GBIF identifiers were removed globally. The collection manifest reports 4,549 islands with records; the frozen roster has 4,505 unique island IDs, 115,328 accepted vascular-plant names and 1,039,757 unique island–species pairs. These are counts at different processing stages, not a quantified exclusion category.",
42:"The island-derived unique species list was then restricted to 106,295 angiosperm targets in 128 shards. The island–species roster was retained for subsequent linkage by accepted species name.",
47:"Trait acquisition used three quality-ordered passes: High (direct species or synonym evidence from literature, floras and structured databases), Medium (direct web descriptions) and Low (genus-by-trait inference for unresolved states). Targeted reacquisition and bulk source integration supplemented these passes. For evidence-locked LLM extraction, versioned prompts and a fixed ontology were applied to archived species-direct text. Each JSONL claim recorded the species, trait, value, source chunk, verbatim supporting quotation and confidence. Validation checked species identity, trait, allowed state, source scope, quotation and hashes. Source-lineage deduplication and conflict resolution preceded evidence-tier selection; model-only claims were distinct from source-backed claims. Earlier species-batch ChatGPT contexts were not retained, so an exact LLM-specific share of the final database cannot be calculated.",
48:"The final ledger includes 134,268 Direct species–trait records and 102,932 selected Direct species–axis cells: 55,887 High and 47,045 Medium. The 119,756 Low cells comprise 65,015 validated-rule lineage, 37,409 probabilistic genus and 17,332 trait-specific genus-inferred cells. The validated-rule route used trait-specific support and consensus with species and source-lineage holdouts; the two historical genus layers were not uniformly revalidated. Family and global fallback were excluded.",
43:"The database records three raw evidence axes: flower colour, floral structural complexity and reproductive assurance.",
91:"Table S3. Selfing-adjusted floral accessibility",
49:"Of 318,885 possible species × axis cells, 222,688 (69.83%) are resolved and 96,197 remain missing. Direct includes High and Medium evidence; All includes Direct and the selected Low cells. For H1, classifiable states were joined to the island roster by accepted_species with many-to-one validation, deduplicated by island and species, and aggregated to focal-state and classifiable-species counts. Geographic covariates were joined by island_id. For example, 18 self-compatible, four self-incompatible and 20 unclassifiable species give a self-compatible prevalence of 18/22 (81.8%), not 18/42.",
52:"The redistribution-authorized derivative contains 46,274 cells. Of the 176,414 remaining cells used in the scientific ledger, 176,413 await source-specific rights review and one awaits semantic review. See S7 for data access and the complete supplementary record for the ledger checksum and source provenance.",
61:"Appendix S3. Trait-specific responses to isolation",
64:"Two sensitivities use the same model and inference: Direct-only evidence and WCVP regional-native-compatible flora. WCVP compatibility retains source-native records and upgrades unresolved records only when accepted TDWG-L3 native ranges match; introduced records are not overwritten. Regional compatibility does not establish nativity to the focal island.",
68:"Table S2 in the companion package reports all 112 fits (All/Direct × broad/WCVP × four regions × seven traits), including estimates, finite-cluster intervals and nominal two-sided P values.",
70:"Seventeen of 28 primary All-evidence associations meet nominal P < 0.05. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123, respectively). Selfing mating system increases in northern mid and high latitudes and the tropics; autonomous selfing increases in northern high latitudes and the tropics. Floral associations vary: generalized form increases in northern midlatitudes, the tropics and southern extratropics; radial symmetry increases in northern high latitudes and the tropics; shallow/open tubes increase in northern high latitudes but decrease in southern extratropics; plain colour increases in southern extratropics.",
71:"WCVP-compatible All evidence supports 10/28 associations, including all four self-compatibility slopes, northern-high autonomous selfing, radial symmetry and shallow/open tubes, tropical radial symmetry, and plain colour in the tropics and southern extratropics. Direct evidence supports 15/28 broad and 11/28 WCVP-compatible associations. The southern shallow/open-tube decrease loses nominal support under WCVP restriction. Changes in support can reflect composition and precision as well as origin.",
73:"Refitting the recovered inputs reproduced all 112 model identities and counts. Strict numerical agreement was obtained for 93 fits; all 111 converged fits retained their original slope signs and nominal decisions. A conditional concentration-boundary sensitivity retained all 112 signs and decisions, with maximum absolute coefficient difference 5.21 × 10⁻⁶. The one initially nonconvergent WCVP All fit for northern-high generalized form remained non-significant (p = 0.05678 versus 0.05731). Full numerical diagnostics are in Tables S2b–c of the complete record; strict replay was not achieved for all fits.",
78:"Tube-depth categories were also analysed on a common denominator (one-vs-rest beta-binomial slopes per regional SD log isolation; Holm adjustment across six tests per evidence scope).",
80:"The northern-high positive binary response does not recur on the common denominator. Southern Direct slopes retain their directions but lose adjusted support; taxonomy components also lack adjusted support. There was insufficient common latitude and literal-native support, and WCVP-compatible inputs were not available for this sensitivity. See the complete record for all model rows.",
82:"Appendix S4. Reproductive assurance and accessibility scores",
95:"Selfing-adjusted accessibility slopes use t(G−1) inference and BH-adjusted q values. The complete All and Direct H2 model tables are in the companion package.",
99:"To assess incomplete measurement of reproductive assurance, we restricted the Direct reproductive score to species with all three components informative. This yielded 564 species and scores for 2,610 islands before covariate filtering.",
108:"Raw colour, joint colour–architecture and architecture-within-colour models are documented in the complete record (All and Direct; Figures S3–S4). These are descriptive floral states, not measured pollinator identities.",
121:"Appendix S8. Depth-dependent floral symmetry",
122:"This exploratory analysis uses the GBIF-derived island flora and species-Direct trait evidence. The GIFT mainland comparison is a separate analysis (S9).",
128:"The table shows the broad Direct subset with at least ten paired carriers; the complete record indexes all 60 regional and cross-region slots.",
130:"Unestimable slots enter the planned multiplicity adjustment as p = 1 but are not biological null results. Dashed joint sensitivity ranges use 499 coherent positive genus weights and geographic-block resampling rather than calibrated confidence intervals.",
132:"The tropical slope is 0.02762 on 257 islands but 0.00970 on the 62 High-only eligible islands using broad data. Substituting High-only evidence on those same islands gives 0.00147 (paired change −0.00822, 95% interval [−0.02564, 0.00920], p = 0.3423); High-only covariates give −0.00072. Different evidence rosters change both composition and coverage. Literal-native support (44 islands) is insufficient; this sensitivity was not repeated with WCVP-compatible inputs.",
138:"All 24 slots, including High-only and native sensitivities, are indexed in the complete record. All four atomic-adjustment joint ranges remain positive, whereas the whole-flora minimum-two score range crosses zero.",
140:"With the same island cohort and covariates, the difference between the two depth-specific slopes equals the slope of Dᵢ. The unconditioned component tests form a Holm2 family; adjusted components are descriptive. Figure 4 overlays equal-island means within distance bins and fitted predictions at mean nuisance covariates within central 90% exposure support. Displayed slopes and spatial-cluster standard errors reproduce the recovered fits.",
147:"All 16 cell-support counts are in the complete record (Table S8e). H3b therefore evaluates the composite scores, not the depth-specific symmetry contrast.",
151:"For exploratory island–mainland contrasts, we use the GBIF occurrence-derived target roster (4,505 islands) with Direct evidence and 748 GIFT native mainland comparison regions [28]. Candidate mainland pools were defined by the five nearest geographic regions or ten climate-nearest among geographically filtered regions, with pooled/first-ranked and inclusive/focal-name-disjoint variants. These are potential comparison pools, not established ancestral sources.",
156:"The geographic-block intervals for the differences of contrasts are [0.04827, 0.09228] (all recorded) and [0.01080, 0.10930] (literal native); the first-source-equal estimates remain positive. SC contrasts depend on origin scope, while mating-system selfing shows positive point estimates in both. Other regions lack adequate common-carrier support. These source-relative contrasts address a different quantity from the H1 isolation slopes.",
161:"Broad joint frequency differences have block intervals [8.958, 13.313] pp (radial–deep), [−2.68, −0.05] (bilateral–deep) and [3.82, 6.61] (tubular/bell–deep). Form and symmetry overlap and cannot be summed. The native-scope radial–deep and bilateral–deep contrasts retain their directions. The four candidate-donor variants show a positive tropical-minus-northern contrast, but none of 96 supported residual tests survives Holm correction (minimum 0.384). High-only and native residual analyses lack robust support; requiring all four floral axes reverses the broad tropical radial-minus-bilateral deep source contrast. Thus the contrasts depend on species eligibility. Full covariance intervals, donor variants and geology/source-history comparisons are in the complete record.",
166:"Conditional radial prevalence among deep carriers exceeds the candidate-source value in both northern (+0.17033 [0.14152, 0.19788]) and tropical (+0.11656 [0.08502, 0.14858]) mode-specific cohorts. Joint genus/group weighting retains the northern direction across all four variants, but the tropical direction only for the geographically nearest-five disjoint pool. Neither a robust regional difference nor within-lineage change is established; High-only and native regional samples are insufficient.",
171:"The paired dispersal and life-form adjustments retain positive slopes; neither coefficient change is supported. Nonpaired contextual models likewise show no Holm-supported explanation of the floral contrast. Selected native/nonendemic comparisons show enrichment of water-dispersed species, depletion of wind-dispersed species, and lower perennial-herb prevalence, but do not establish an isolation-associated change explaining the floral contrast. No joint dispersal-plus-life-form fit was performed; all additional models are in the complete record.",
173:"The additional paired-trait models and source-relative comparisons in S8–S9 are documented in full in the complete supplementary record and extended sensitivity archive. High-only and literal-native support remains limited; the joint depth–symmetry GloPL comparison was not estimable.",
184:"Because 996 of 1,248 GloPL sites are continental zero-distance sites, we compared the continuous gradient within positive-distance (offshore) sites against a binary mainland/offshore contrast. Offshore denotes positive corrected coastline distance rather than verified island membership. Distance is restandardized within the restricted cohort; coefficients are not directly comparable in magnitude with the full-sample slope. Tests use finite-publication t inference.",
190:"This exploratory sensitivity supports the continuous offshore gradient; the binary contrast is not significant.",
196:"Appendix S6. H3b Trait scores and pollen limitation",
200:"Each publication contributes total weight one; uncertainty is publication-cluster robust, with two-sided t P values using publication count minus one degrees of freedom. Refitting the recovered inputs reproduced the six score estimates, standard errors and counts in Table S6a.",
209:"Mating system and tube depth had insufficient support for the corresponding atomic tests under the original support criteria.",
210:"H3b is a post-hoc comparison of contemporary pollen limitation among species with different trait states.",
213:"Appendix S14. Native bee richness and floral composition",
214:"We compared native bee richness [29,30] and floral prevalence at comparable geographic isolation in an exploratory analysis. Source bibliographic metadata and rights remain subject to author verification.",
215:"S14.1 Island matching and models",
216:"Of 242 planned richness panels, 225 were fitted and 17 lacked sufficient support. The matched-link analysis includes 28 panels and six source-only geographic comparisons (Tables S14a–c).",
217:"Islands were matched by mutual polygon overlap ≥0.90 (225 matched units). Floral outcomes use single-state High/Medium species-direct evidence. Equal-island linear regressions include log₁₀(native bee richness + 1), corrected log isolation, log area, four climate PCs and published effort, log₁₀(coverage_adj + 0.01), with spatial-block CR1 standard errors and finite-cluster t inference. The same depth cohorts contain 88 islands in 25 blocks (northern midlatitudes) and 115 islands in 45 blocks (tropics). The isolation–richness tests form a two-test Holm family; 14 floral/reproductive endpoints and eight separate SC-adjusted floral endpoints form their own Holm families. Northern shallow/open-tube prevalence declines with increasing bee richness before (β = −0.04782, Holm p = 0.041489) and after SC adjustment (β = −0.04463, Holm p = 0.048682); tropical tests and direct regional contrasts have Holm p = 1. Other endpoints lack adjusted support. Figure 6 shows equal-island binned observations and predictions at mean nuisance covariates within central 90% exposure support, with pointwise 95% intervals for SC-adjusted models. The four displayed fits reproduce the recovered estimates.",
219:"Tables S14a–b and H4_MATCHED_LINK_PANELS.json report the 28 sensitivity slots, including two unestimable native tropical comparisons. Panel P values are nominal; the primary multiplicity families are given above.",
222:"All 26 estimable isolation–richness slopes are negative, but northern raw-effort and plant-richness adjustments lose nominal significance. The high-effort floral subset is too small to fit (47 islands); the High-only SC-adjusted test narrowly exceeds Holm p = 0.05 (0.05076). Genus-equal and strict-geometry sensitivities weaken support. The literal-native northern slope is negative (58 islands), with no estimable native tropical comparison.",
223:"S14.4 Taxonomic composition and alternative explanations",
224:"In northern floras the bee–depth slope (−0.04782) decomposes into genus-reference composition (−0.04198), species loading (+0.00367) and a residual (−0.00951). The literal-native slope (−0.06347) likewise mainly reflects genus-reference composition (−0.06605). Residual tests are unsupported (Holm p = 0.155913 and 0.332107); genus labels are not a phylogeny or evidence of historical colonisation.",
225:"The northern isolation–depth slope is near zero before (β = 0.00138, p = 0.91061) and after (β = −0.00818, p = 0.56836) bee-richness adjustment. Their difference (+0.00955) is an omitted-variable identity, not an estimated mediated effect.",
226:"SC is only one reproductive component; no reproductive endpoint shows robust association with bee richness.",
227:"Bumblebee occurrence and composition measures do not add robust explanatory or blocked cross-validation value. Strict source-supported samples are small; non-detection cannot establish absence.",
228:"EuPollTrait body-size and derived-tongue measures lack robust associations after family-composition and coverage adjustment; derived tongue length is not an independent mouthpart measurement.",
229:"Measured mouthpart data support no island with at least five matched taxa and 50% richness coverage; all 384 planned panels were unestimable.",
230:"Other visitor-channel and network tests are summarised in S10 and S17.",
233:"Alternative visitor-channel and network comparisons lack robust support. None of 20 local guild panels met detection support criteria. The 30-island pollen-limitation and floral bridge had no same-island, same-species matches and intervals crossed zero. Bird, bumblebee, bat, network and origin-uncertainty results remain in the complete record.",
235:"Neither three- nor six-guild functional-substitution measures add explanatory support (21 fits, minimum nominal p = 0.445). Weighting by visitation and single-visit conspecific pollen deposition yields no supported rescue coefficient (18 panels) or blocked cross-validation improvement over geography. Morphological compatibility coverage is sparse (median 1.41–2.39% of exposure-weighted pairs; one island passes the 50% screen). Eleven of 18 morphology panels improve on unrestricted flow, but none improves on geography plus coverage. These analyses do not establish functional substitution; full methods and results are retained in Table S17a and the extended archive.",
238:"H1–H2 describe recorded assemblage composition, H3 experimental pollen limitation and H4 associations with native bee richness. Together they compare complementary aspects of island reproduction, without distinguishing colonisation, lineage sorting and in-situ evolution.",
243:"REVIEWER_DATA.zip provides frozen model tables, 28 H4 panels, figure inputs, rendering code and the full supplementary text. The 46,274-cell redistribution-authorized derivative is distinct from the full 222,688-cell analysis ledger. Aggregate replay does not provide exact raw-data refitting; lawful anonymous access to restricted sources remains unresolved. Source provenance and file locators are preserved in the complete supplementary record.",
}
delete={44,45,46,10,11,12,16,17,18,19,20,21,39,50,51,53,54,55,56,57,58,66,67,83,92,93,94,100,101,102,103,104,109,110,111,112,113,114,115,116,117,118,119,133,179,180,187,188,189,191,192,193,194,202,203,231}
def norm(s):
 s=re.sub(r'^\s*(?:#+\s+|(?:[-*]|[0-9]+\.)\s+)', '',s)
 s=s.replace('**','').replace('`','')
 return ' '.join(unicodedata.normalize('NFKC',s).split())
for i in sorted(set(changes)|delete):
 p=ps[i]; old=p.text
 matches=[j for j,b in enumerate(blocks) if norm(b)==norm(old)]
 # Lists sometimes grouped; match line in a block.
 if not matches:
  for j,b in enumerate(blocks):
   lines=b.splitlines()
   for k,l in enumerate(lines):
    if norm(l)==norm(old):
     if i in delete: lines.pop(k)
     else: lines[k]=re.match(r'^\s*(?:#+\s+|(?:[-*]|[0-9]+\.)\s+)?',l).group()+changes[i]
     blocks[j]='\n'.join(lines);matches=[-1];break
   if matches:break
 if len(matches)>1 and i in delete: matches=matches[:1]
 if len(matches)!=1:
  print('MD MISMATCH',i,old[:100],matches);continue
 if matches[0]>=0:
  j=matches[0];b=blocks[j]
  if i in delete:blocks[j]=''
  else:blocks[j]=re.match(r'^\s*(?:#+\s+|(?:[-*]|[0-9]+\.)\s+)?',b).group()+changes[i]
 if i in delete:p._p.getparent().remove(p._p)
 else:
  # maintain paragraph style; use first run to preserve paragraph typography.
  if p.runs:
   p.runs[0].text=changes[i]
   for r in p.runs[1:]:r.text=''
  else:p.add_run(changes[i])
# Keep table lead-in and first data rows together, especially Table S6b.
from docx.oxml.ns import qn
from docx.text.paragraph import Paragraph
for t in d.tables:
    prev=t._tbl.getprevious()
    if prev is not None and prev.tag==qn('w:p'):
        lead=Paragraph(prev,d._body)
        lead.paragraph_format.keep_with_next=True
        pprev=prev.getprevious()
        if pprev is not None and pprev.tag==qn('w:p'):
            cap=Paragraph(pprev,d._body)
            if cap.style.name.startswith('Heading'): cap.paragraph_format.keep_with_next=True
    for c in t.rows[0].cells:
        for p in c.paragraphs: p.paragraph_format.keep_with_next=True
assert len(d.tables)==17
assert len(d.inline_shapes)==12
d.save(out/'02_Supplementary_information.docx')
(out/'SUPPLEMENTARY_INFORMATION.md').write_text('\n\n'.join(b for b in blocks if b.strip()).rstrip()+'\n')
print('Words',len(md.split()),'->',len((out/'SUPPLEMENTARY_INFORMATION.md').read_text().split()))
