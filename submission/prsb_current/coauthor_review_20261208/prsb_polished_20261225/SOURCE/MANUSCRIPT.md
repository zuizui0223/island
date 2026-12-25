# Reproductive assurance and floral accessibility as alternative routes to reproduction on isolated islands

## Abstract

How do plants maintain reproduction on isolated islands? Using a database of 106,295 angiosperm species, we compared seven traits across 4,379 recorded island floras. Self-compatibility increased with isolation in all four regions (nominal tests). Floral accessibility increased with isolation after conditioning on reproductive assurance in northern high latitudes and the tropics, including a complete-component sensitivity. In paired tropical records, radial symmetry increased with isolation among deep flowers but decreased among shallow flowers, illustrating floral reassembly. Across 2,969 pollen-addition records, limitation increased with isolation. Direct reproductive-assurance (β = −0.298, p = .00417) and floral-accessibility (β = −0.296, p = .02334) scores were each associated with lower contemporary limitation. In northern midlatitudes, fewer native bee species corresponded to greater shallow/open-tube prevalence after adjustment for geographic isolation and self-compatibility. Together, these patterns support two potentially complementary responses to a shared reproductive constraint. Island floras need not simply forego animal-mediated reproduction: reproductive assurance can reduce dependence on pollen delivery, while more accessible flowers can facilitate opportunities for it.

**Keywords:** breeding systems, floral architecture, island biogeography, pollen limitation, reproductive assurance, self-compatibility

## Introduction

Life on an isolated island poses a reproductive problem for plants: access to compatible mates and animal-mediated pollen can be limited. How do plants maintain reproduction under these conditions? Two routes are available. Plants can reduce their dependence on external pollen delivery through reproductive assurance, or maintain access to animal-mediated pollen by developing flowers that visitors can readily use. These routes are not mutually exclusive: even self-fertile flowers can benefit from outcross pollen. We ask whether both routes are expressed in island floras along gradients of isolation.

Baker's law predicts that capacity for uniparental reproduction facilitates establishment after long-distance dispersal, not necessarily that realised selfing rates increase [1,2,3]. Self-compatibility and autofertility are overrepresented on islands [4,5], while colonisation also depends on lifespan, floral symmetry and arrival opportunity [6], and mutualisms influence island plant richness [7]. The extent to which reproductive assurance recurs along continuous isolation gradients across geographic regions remains less well resolved. Self-compatibility permits self-fertilisation but does not ensure autonomous pollen deposition. Island–mainland sister comparisons also reveal contrasting changes in floral size [8,9], and floral trait composition varies with climate and phylogeny [10]. These findings raise the question of whether recurrent reproductive assurance necessarily accompanies a common floral phenotype.

The selfing syndrome connects reduced floral investment and architectural change to increased self-fertilisation [11]; pollination syndromes, by contrast, reflect how combinations of floral traits relate to animal-mediated reproduction [12,13]. More accessible flowers could represent a second response to reproductive constraints rather than merely a by-product of selfing. We test whether floral accessibility retains an isolation association after accounting for measured reproductive assurance. Symmetry and tube depth also constrain distinct dimensions of access, so their joint occurrence can reveal changes that a single scale of floral simplification would obscure.

Pollen-addition experiments connect these floristic patterns to reproduction: they quantify the gain from supplemental pollen, integrating pollen quantity, quality and reproductive context [14,15]. GloPL [16,17] has linked plant traits to limitation [18,19]; we ask whether continental coastline separation, distinct from position within a species' range [20], is associated with limitation and whether both trait scores correspond to lower limitation. Native bee richness provides a complementary axis of pollinator context beyond geographic distance, although richness does not measure service. We address four linked questions: H1, does reproductive assurance recur along isolation gradients, and how do other traits vary? H2, does floral accessibility vary with isolation beyond reproductive assurance? H3, is pollen limitation associated with isolation (H3a), and are both trait scores associated with lower limitation (H3b)? H4, at a given level of isolation, do islands with fewer native bee species support more shallow/open flowers? H4 is a focused, outcome-informed contrast from the broader seven-trait cross-source analysis. Together these questions link the two floristic responses to reproductive function and pollinator context.


## Materials and Methods

### Global island plant database

We extracted GSHHG 2.3.7 high-resolution L1 land polygons [21] (≥5 km², excluding continental land and one continental split component; 8,264 corrected units). We assigned vascular-plant occurrences from 103 coordinate-preserving GBIF block downloads (2-km query buffer; no year cutoff) to the original exact polygons and deduplicated records. The frozen roster contains 1,039,757 distinct island–accepted-species pairs across 4,505 islands and 115,328 names (Appendix S2; Table S12).

We derived the trait-acquisition target list from the island occurrence roster: its 115,328 distinct accepted vascular-plant names were screened to retain 106,295 eligible angiosperms. Structured trait tables and flora/literature descriptions supplied species-level evidence. The source-backed LLM route mapped frozen text to controlled trait values and required a verifiable quotation; rule-based extraction and direct source-table integration also contributed. Genus inference filled remaining gaps separately as Low evidence. The frozen database contains 55,887 High, 47,045 Medium and 119,756 Low species-axis cells (222,688/318,885 resolved, 69.83%) across colour, structure and reproductive assurance. Direct-only sensitivities exclude Low, and H3b uses Direct only (Appendix S2; Figure S9).

Species-level classifiable trait states were joined back to the island roster by accepted species name, counted once per island and aggregated into positive and classifiable species counts or species-score summaries. Geographical covariates were joined by island ID. The H1 union contains 4,379 analytical floras; outcome-specific eligibility varies (Figure 1). H3a instead uses independent GloPL sites and site-level isolation, H3b links Direct species scores to GloPL, and H4 links island floral composition to geometry-matched native bee richness. Missing states do not represent absence.

Of 1,039,757 island-by-species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary frame therefore retains all recorded floras and estimates contemporary composition, not native colonisation or in-situ evolution.

For the floristic-origin sensitivity, accepted names and native distributions from the World Checklist of Vascular Plants (WCVP; [22]) were matched at TDWG level 3. Unresolved records were upgraded only for unambiguous island assignments; introduced records were unchanged. This identifies regional compatibility, not island nativeness (Appendices S2 and S7).

### Geographic isolation and covariates

Isolation is minimum island–continental coastline separation on a mean-radius sphere (6371.0088 km), with both geometries from GSHHG 2.3.7, reconstructed continental siblings and artificial dateline edges omitted. Minimum minor-great-circle arc separation is not an ellipsoidal distance (Appendix S1).

Correcting the mismatch between GSHHG island polygons and coarser Natural Earth continental geometry resolved 1,113 spurious zero distances. The corrected metric is a retrospective measurement repair (Appendix S1).

Plant models use standardised log distance, log area and four climate principal components from WorldClim 2.1 (10 arc-minute, 1970–2000 [23]); deterministic interior sampling, eight bioclimatic variables, elevation and the original raster-verification limit are described in Appendix S12. Spatial-block covariance addresses dependence. Isolation represents source separation and connectivity rather than a randomised treatment.

We assessed recurrence across four predeclared geographic strata: northern mid-latitudes, northern high latitudes, tropics and southern extratropics.

For GloPL, geographic exposure was recomputed from each site's coordinates against the same continental geometry. Sites lying on seeded continental land were assigned zero distance; 996 of 1,248 sites are true continental zeros and remain zero in the corrected baseline.

### H1: recurrence across seven reproductive and floral traits

The primary analysis is broad contemporary island flora with All evidence. Each of seven binary traits is fitted separately in each of four regions by beta-binomial logit regression, adjusting for standardised corrected log isolation, log island area and climate PC1–4. Reproduction, colour and structure are labels, not aggregate scores. Spatial-block sandwich standard errors use a finite-cluster t reference with G−1 degrees of freedom and pointwise 95% intervals. All individual p values are two-sided and unadjusted; no Holm correction is applied. This final inferential specification was selected retrospectively on 4 October 2026 after comparison of alternatives and was not preregistered. Individual significance does not establish family-wise significance or formal differences between regional slopes.

WCVP-compatible flora and Direct-only evidence were analysed separately. Appendix S3.1 details a retrospective analytic-curvature sensitivity conditional on the selected concentration boundary.

A post-hoc paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state species-Direct records. Each island required at least five carriers in each depth class; equal-island regressions used raw H1 log distance, area, climate, carrier count and documented coverage. The eight planned regional contrast slots were Holm-adjusted. Joint genus/geography reweighting ranges describe sensitivity, not confidence intervals (Appendices S8 and S13).

### H1 extension: candidate mainland composition

Using matched carriers and geographically and climatically defined GIFT [24] candidate mainland native floras (not inferred ancestors), we partitioned joint symmetry–depth prevalence into marginal products and covariance, including between- and within-genus components. A climate-disjoint cohort with at least ten carriers per depth group on both sides used a two-factor midpoint decomposition (Appendices S9 and S13).

### H2: floral organisation beyond measured reproductive assurance

The species-level reproductive score, `selfing_core`, uses compatibility, mating system and autonomous-selfing capacity, excluding attraction and architecture traits. We fitted its association with isolation and the associations of `plain_colour` and `generalized_accessible` with isolation conditional on `selfing_core`, area and climate. The accessibility score combines generalised form, actinomorphy and shallow/open tubes. Persistence after conditioning is statistical decomposition, not causal mediation.

A complete-three-component Direct-only sensitivity uses 564 species with all reproductive components informative (2,610 islands before covariate filtering). It tests incomplete score measurement, not formal errors-in-variables correction (Appendix S4).

We analysed five raw colour states and colour × form/depth as joint and colour-conditioned architecture, rather than classifying realised pollinators (Appendix S4).

The tropical paired-trait contrast was also evaluated after conditioning on reproductive traits on identical island masks within each comparison. We used the whole-flora mean or the reproductive-known subset of the paired morphology carriers, with at least ten scored reproductive species. The original eight score-by-roster slots per scope were retained for Holm adjustment; joint reweighting used common genus multipliers for response and reproductive covariate (Appendices S8 and S13).

Separate retrospective dispersal and life-history diagnostics tested alternative assembly explanations on matched masks (Appendix S16).

### H3: reproductive constraints and functional trait correspondence

#### H3a: experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [16,17]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), repeated measurements were aggregated by publication, coordinate and measurement. Each publication had total weight one. The primary model related pollen limitation to standardised corrected log distance, adjusting for geographic context and experimental conditions, with publication-cluster-robust uncertainty.

The post-hoc offshore-only fit restricted the sample to positive distances (not independently verified islands); the two gradients standardise distance separately. Binary mainland/offshore, leave-one-publication-out and measurement-definition checks are in Table S5. Pollen addition measures reproductive constraint, not pollinator abundance or decline.

#### H3b: functional bridge from H2 traits to current pollen limitation

This post-hoc functional analysis exact-matched H2 and GloPL species after case and underscore/space normalisation, without synonym or genus rescue.

The primary H3b predictors were the literal Direct-only species-level H2 scores used in the plant analysis: `selfing_core` and `generalized_accessible`. Both are soft-membership scores scaled from 0 to 1, with higher values representing stronger concordance with reproductive assurance or generalised accessibility, respectively. Missing component traits were not coded as zero.

For each H2 score, we fitted:

`pollen limitation ~ H2 trait score + standardised distance + geographic context + measurement conditions`.

Publications again received equal total weight, with publication-cluster robust uncertainty and a two-sided t reference with the number of publications minus one degrees of freedom. Both scores require at least two informative components.

Atomic-trait sensitivities were retained; colour was not included in the global functional bridge because its direction varied geographically.

### H4: native bee richness and floral composition

Marshall et al. [25,26] already reported island native bee richness declining with isolation. We ask whether their published richness measure covaries with atomic floral traits at comparable geographic isolation in our matched island floras, focusing on the supported shallow/open endpoint within the broader retrospective analysis. This is a post-hoc cross-source integration relative to Article A; the upstream association is a same-roster consistency check, not a new discovery or independent replication. A mutual polygon overlap threshold of 0.90 yielded 225 matched island units. The original seven species-direct single-state high/medium trait endpoints were analysed in northern midlatitude and tropical cohorts with equal-island linear share models, log10(FinalRichNat+1), corrected log isolation, log area, four climate PCs and log10(coverage_adj+0.01) for published sampling coverage. Spatial-block CR1 standard errors used finite-cluster t references. The original 14-test Holm family, separate eight-test SC-conditioned floral family and fixed support gates were retained; the model families and scientific estimates were unchanged. For the shallow/open-tube cohorts, we also report the separate two-test Holm family of isolation–richness slopes and marginal and richness-adjusted isolation–depth slopes on identical rosters (88 northern islands in 25 blocks and 115 tropical islands in 45 blocks). The distance variable is standardised separately within each cohort.

Appendices S10, S14 and S17 describe genus accounting using other-block species references, common-support regional contrasts, origin, evidence and effort sensitivities, permutations and exploratory animal-channel checks. Richness does not measure pollen transfer.

## Results

### H1: self-compatibility recurs while floral associations vary

Primary All evidence supports 17 of 28 individual trait–isolation associations at nominal two-sided P < 0.05 (Figure S11). Self-compatibility increases with isolation in all four regions (Figure 2; P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted P values are reported in Supplementary Table S2.

Candidate-mainland contrasts also distinguished compatibility from mating-system selfing: on 606 northern-midlatitude islands with identical carriers, the selfing contrast exceeded the compatibility contrast by 0.06981 (block interval 0.04827–0.09228), with the same direction in 45 strict recorded-native islands (+0.06057, interval 0.01080–0.10930). Absolute compatibility contrasts differed by origin scope (Table S9a).

A separate post-hoc common-classified-denominator tube-depth audit (Appendix S15) retained negative shallow/open and positive deep-tube associations in southern extratropical All evidence (213 islands; beta = -0.145058 and +0.163814; Holm p = 0.007160 and 0.014159). Direct-only directions were concordant but not Holm-supported; the northern-high shallow/open binary positive sign did not reproduce with the common three-category denominator. Literal-native and latitude-overlap support were insufficient. This is a denominator-sensitive southern pattern, not a demonstrated hemispheric interaction.

The original 112 fits were reported as converged. On refitting, 93 of 112 models met all numerical tolerances, including all four primary self-compatibility models. The 111 converged fits retained the original coefficient signs and nominal significance decisions. All 19 discrepancies occurred at the upper concentration bound. A separate sensitivity analysis conditional on the selected boundary or interior retained signs and nominal decisions for all 112 models (Appendix S3.1, Tables S2b–c).

### H2: accessibility associations beyond measured reproductive traits

The `selfing_core` isolation slope was positive in all four regions in the primary analysis, although nominal support remained concentrated in the tropical and southern strata.

After conditioning on `selfing_core`, the isolation coefficient for `generalized_accessible` remained positive in all four primary strata (Figure 3; Figure S12). With finite-cluster t references and the retained eight-test BH family, q-values were 0.1764 in northern mid-latitudes, 0.00243 in northern high latitudes, 0.01913 in the tropics and 0.2977 in southern extratropical islands. Thus the primary evidence for a selfing-adjusted accessibility response is strongest in northern high latitudes and the tropics. In the Direct-only sensitivity, the tropical accessibility estimate remained nominally positive (finite-cluster p = 0.0475) but did not survive FDR correction (q = 0.1267); it is therefore not treated as a replicated FDR-supported result.

The complete-three-component Direct-only sensitivity restricted construction of the reproductive-assurance score to 564 species but retained a positive isolation coefficient for `generalized_accessible` in all four regions. FDR-adjusted q-values were 0.0508 in northern mid-latitudes, 0.0376 in northern high latitudes, 0.0376 in the tropics and 0.2706 in southern extratropical islands. The corresponding fitted island counts were 1,725, 221, 438 and 157. Thus the conditional accessibility signal in northern high latitudes and the tropics persists when every species contributing to the reproductive-assurance score has all three selfing components directly observed, which weakens a missing-component explanation without eliminating general measurement-error concerns.

Colour responses remained more heterogeneous. Southern adjusted plain colour remained supported after finite-cluster correction (q = 0.00243 in all-analysis and 1.8 × 10^-5 in Direct-only). Raw colour, architecture and colour-conditioned architecture analyses showed region-specific response patterns, including negative northern-high-latitude blue/purple architecture associations and a positive tropical Direct yellow/orange × butterfly/deep-tube pattern. These raw pattern analyses are descriptive and do not establish realised pollinator identity.

### Floral reassembly: depth-dependent symmetry and taxonomic representation (post-hoc H1–H2 extensions)

Tropical floras illustrate how floral traits can be assembled in different combinations. Among 257 islands with paired species-Direct records, radial symmetry increased with isolation in deep flowers (+0.01988) but decreased in shallow/open flowers (−0.00774), with a positive paired slope (0.02762, 95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221). High-only evidence did not reproduce this contrast and literal-native support was insufficient; a robust cross-region difference was not established (Figure 4a,b; Figure S8).

The paired contrast remained positive after whole-flora selfing_core adjustment (244 islands; 0.02796 to 0.01967, Holm p = 0.003613), although its joint reweighting range crossed zero. Four separate SC and autonomous-selfing adjustments retained positive joint ranges. Among morphology carriers with known reproductive states, the SC-adjusted slope was 0.02463 (188 islands; matched baseline 0.02889, Holm p = 0.00004177), and the autonomy-adjusted slope was 0.02089 (106 islands; matched baseline 0.02226, Holm p = 0.00005184). The complete-three-component carrier analysis lacked support. These comparisons show residual associations after measured reproductive conditioning, not causal separation of selective pathways (Figure 4c; Figure S13; Table S8b).

Across 666 tropical islands, radial–deep joint prevalence exceeded candidate mainland pools by 10.989 percentage points (block interval 8.958–13.313 pp), whereas bilateral–deep prevalence was 1.368 points lower; the corresponding native-subset contrasts were +12.63 and −6.58 pp. Of the broad radial–deep covariance difference (+4.018 pp), the between-genus component was +4.057 pp and the within-genus component was −0.039 pp (Figure S13B; Table S9b). The covariance contrast is not the total joint-prevalence contrast. In a separate climate-disjoint comparison (264 northern-midlatitude and 201 tropical islands), the radial–deep joint difference was +5.80 and +10.87 pp, respectively. The tropical-minus-northern difference of +5.07 pp partitions into +4.67 pp for depth prevalence and +0.40 pp for conditional symmetry (Figure S13C; Table S9c). The latter arithmetic does not establish a robust regional contrast: results depend on roster, reference and genus weighting, and the separate genus-grade residual tests did not survive multiplicity correction.

Separate retrospective tropical comparisons with breadth-matched candidate mainland pools showed water-dispersal-coded enrichment (+10.44 pp) and wind-dispersal-coded deficits (−9.23 pp; 91 documented native/nonendemic island floras, geographic source), and perennial-herb deficits (−6.03 pp geographic and −6.02 pp climatic source; 96 common-mask floras). These patterns also occurred outside focal floral carriers. Separate carrier and nonpaired whole-flora adjustments retained positive broad-flora symmetry–depth slopes; changes in slope were unsupported and original S8 slopes on native-context predictor masks lacked support (Appendix S16).

### H3: a shared reproductive constraint and two functional trait correlates

#### H3a: contemporary pollen limitation along isolation gradients

Across 2,969 experiments, pollen limitation increased with corrected isolation (**β = 0.09191, SE = 0.03806; finite-publication two-sided p = 0.01594**; Figure 5a). The post-hoc offshore-only gradient was also positive (**276 cells; 153 publications; 252 sites**; **β = 0.22031, SE = 0.09704; finite-publication p = 0.02459**; Table S5). Both slopes are positive, but their magnitudes are not directly comparable because distance was standardised separately.

The binary mainland/offshore indicator was unsupported; all 153 offshore leave-one-publication-out slopes were positive. Measurement-definition sensitivities were mixed, including an unsupported supplemental-only subset (Supplementary Table S5; Figure S5). These associations support possible pollen-supply constraints, not fewer pollinators or historical decline.

#### H3b: reproductive and floral traits associated with lower pollen limitation

Direct-only `selfing_core` matched 455 species across 409 publications (beta = -0.29830, SE = 0.10352, p = 0.00417); the no-zero-constant sensitivity was supported but supplemental-only was not (p = 0.2907).

Direct-only `generalized_accessible` matched 143 species across 143 publications (beta = -0.29566, SE = 0.12896, p = 0.02334); supplemental-only (p = 0.04239) and no-zero-constant (p = 0.02082) sensitivities were also supported.

Autonomous or delayed selfing showed a strong negative association with current pollen limitation (beta = -0.44492, p = 4.85 × 10^-8), with negative supplemental-only and within-publication sensitivities. Actinomorphy (beta = -0.38076, p = 1.47 × 10^-5) and generalised form (-0.18448, p = 0.04543) were also negative; compatibility alone was imprecise (-0.11885, p = 0.1502). Trait states were not experimentally assigned.

The two response families examined along the island-isolation gradient are associated, in exact-species overlap, with lower current pollen limitation (Figure 5b,c; Figure S6). This functional alignment does not establish that historical pollen limitation caused the observed trait distributions.

The functional comparison pertains to component traits and scores rather than the joint symmetry-by-depth response: the joint morphology fit lacked required support (Table S8e; Appendix S13).

### H4: lower bee richness corresponds to greater northern shallow/open-tube prevalence

Published native bee richness was negatively associated with corrected isolation in both matched shallow/open-tube cohorts (northern midlatitude beta = -0.199732, Holm p = 0.024012; tropical beta = -0.106210, Holm p = 0.010558; Figure S14A). All 26 estimable upstream sensitivity slopes were negative, although northern raw-effort and own-flora-richness adjustments lost nominal support. The source already establishes a general island bee richness gradient.

Among the 14 primary and eight separate SC-conditioned floral endpoint tests, only northern shallow/open-tube prevalence was Holm-supported in each family. At comparable isolation and other covariates, its richness coefficient was -0.047819 (95% pointwise CI -0.077665 to -0.017972; Holm p = 0.041489), and -0.044626 after SC adjustment (CI -0.075243 to -0.014009; Holm p = 0.048682). Tropical estimates were -0.016064 and -0.000662 (both Holm p = 1); the direct regional contrast on common support was unsupported (both Holm p = 1). The northern marginal isolation–depth slope was +0.001375 (p = 0.911), and the richness-adjusted slope -0.008176 (p = 0.568; Figure 6; Figure S14C). Thus distance alone did not capture this northern component of floral accessibility; the comparison does not establish mediation.

Of the northern richness–depth slope, -0.041976 corresponds to genus-equal reference composition, +0.003671 to within-genus species loading and -0.009514 to the residual (Figure S14D). Genus-equal weighting and stricter geometry weakened support; genus-label and residual contrast tests were unsupported. No robust reproductive-assurance association with bee richness was identified. The observed correspondence thus concerns bee diversity and one component of accessibility, not replication of the H2 composite response or measured pollination service (Appendices S10 and S14).

Broader exploratory visitor-composition, contribution and morphology-based models did not establish additional explanatory value for regional floral responses (Appendix S17).

## Discussion

### One reproductive constraint, two functional responses

Island plants need not simply give up on pollinators. Across the world's recorded island floras, greater isolation is associated with recurrent self-compatibility, but also with more accessible floral architecture in some regions. These patterns correspond to two potentially complementary solutions to a common reproductive problem: reducing reliance on external pollen delivery and facilitating animal-mediated reproduction. A self-compatible plant can still benefit from pollen delivered by visitors. The key insight is that recurrent reproductive assurance does not require a universal floral phenotype.

### Recurrent reproductive assurance along isolation gradients

Earlier work established the overrepresentation of self-compatible plants on islands [1,3,4,6]. We extend this comparison along continuous isolation gradients across four geographic regions, including WCVP-compatible floras. Compatibility permits self-fertilisation, mating system describes its realised expression, and autonomous selfing reduces reliance on external pollen vectors. Their distinction matters: on matched northern-midlatitude carriers the selfing contrast with candidate mainland floras exceeded the compatibility contrast, even though broad-cohort compatibility was lower (Table S9a). Baker's law and autonomous reproduction need not represent the same ecological process.

### Floral accessibility beyond reproductive assurance

Increasing accessibility in northern high latitudes and the tropics persists after conditioning on reproductive assurance, including when all three reproductive components are directly observed. Flower openness is known to increase with isolation in Malesian floras [27]; our comparison links access-related architecture to isolation beyond measured reproductive capacity. Tropical floras illustrate why this is not a single axis of simplification: radial symmetry increased with isolation among deep flowers but decreased among shallow/open flowers. Radial–deep flowers were enriched relative to candidate mainland pools. Symmetry, depth, rewards and orientation constrain distinct aspects of visitor behaviour [27,28,29]. The radial–deep covariance difference was dominated by between-genus representation (+4.06 percentage points versus −0.04 within genera; Table S9b), connecting these patterns to geographic trait covariance [10] and functional island biogeography [30]. Changes in representation can favour combinations without parallel within-lineage changes; dispersal and life-form comparisons [31,32,33] did not explain the paired gradient (Appendix S16).

### Reproductive function and pollinator context

Both responses are associated with lower contemporary pollen limitation. Pollen limitation increased with continental isolation, including in offshore-only sites; reproductive assurance (β = −0.29830, p = 0.00417) and floral accessibility (β = −0.29566, p = 0.02334) had similar point estimates on a common score scale. Connecting GloPL trait relationships [18,19] to continuous geographic separation [20] highlights the strong association of autonomous selfing, rather than compatibility alone, with lower limitation. On the animal side, islands with fewer native bee species [25,26] supported more shallow/open flowers in northern midlatitudes at comparable geographic isolation, even after self-compatibility adjustment. This is the region where the H2 isolation–accessibility association was not supported, and the marginal isolation–tube-depth slope was near zero (p = 0.911). Thus native bee richness gives an additional dimension of ecological context not captured by distance alone; it is not an inferred mediator or a replication of the H2 composite association. Genus-reference composition accounts for most of the northern richness–depth association. Visitor interactions vary geographically [34]; local visitor niches shift where long-tongued pollinators are scarce [35], and functional diversity can correspond more closely than taxonomic richness to trait matching and reproduction [36].

### Scope and outlook

Our contemporary assemblages cannot distinguish lineage sorting, founder variation and local evolution; candidate mainland pools are references, not ancestors. GBIF presences are opportunistic, and effort, digitisation and coordinate biases can remain [37,38]; overall trait coverage is 69.83%, and focal-island origin is unresolved for 83.65% of records. WCVP indicates regional compatibility rather than island nativeness. H1 uses retrospective nominal tests and formal regional comparisons lacked support (Appendix S11.1); H2 remains sensitive to score measurement and trait-evidence selection. H3a/b share GloPL; distinct score cohorts do not establish equivalence, supplemental-only sensitivities and tests of buffering and joint morphology lacked support (Appendices S5–S8). H4 is retrospective, richness is not measured pollination service, the direct regional contrast was unsupported and broader visitor-channel models were inconclusive (Appendices S10, S14 and S17). Measuring effective visitation, pollen receipt and reproductive outcomes together on the same island populations would help distinguish the processes generating these two responses.


## Conclusion

Island plants need not simply give up on pollinators. Across recorded island floras, reproductive assurance recurs along isolation gradients, and more accessible floral architectures can also become common. Both functional trait scores correspond to lower contemporary pollen limitation; in northern midlatitudes, native bee richness adds ecological context beyond continental distance. Together these patterns suggest two potentially complementary routes to reproduction under a shared constraint: reducing reliance on external pollen delivery and facilitating animal-mediated reproduction.

## References

1. Baker HG 1955 Self-compatibility and establishment after ‘long-distance’ dispersal. *Evolution*, 9, 347–349. (doi:10.1111/j.1558-5646.1955.tb01544.x).

2. Cheptou PO 2012 Clarifying Baker's Law. *Ann. Bot.*, 109, 633–641. (doi:10.1093/aob/mcr127).

3. Pannell JR, Auld JR, Brandvain Y, Burd M, Busch JW, Cheptou PO, Conner JK, Goldberg EE, Grant AG, Grossenbacher DL et al. 2015 The scope of Baker's law. *New Phytol.*, 208, 656–667. (doi:10.1111/nph.13539).

4. Grossenbacher DL, Brandvain Y, Auld JR, Burd M, Cheptou PO, Conner JK, Grant AG, Hovick SM, Pannell JR, Pauw A et al. 2017 Self-compatibility is over-represented on islands. *New Phytol.*, 215, 469–478. (doi:10.1111/nph.14534).

5. Razanajatovo M, van Kleunen M, Kreft H, Dawson W, Essl F, Pergl J, Pyšek P, Winter M, Weigelt P 2019 Autofertility and self-compatibility moderately benefit island colonization of plants. *Glob. Ecol. Biogeogr.*, 28, 341–352. (doi:10.1111/geb.12854).

6. Zell AN, Miranda CH, Grady EL, Grossenbacher DL, Igić B 2025 Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. *New Phytol.*, 245, 420–432. (doi:10.1111/nph.20234).

7. Delavaux CS, Crowther TW, Bever JD, Weigelt P, Gora EM 2024 Mutualisms weaken the latitudinal diversity gradient among oceanic islands. *Nature*, 627, 335–339. (doi:10.1038/s41586-024-07110-y).

8. Hetherington-Rauth MC, Johnson MTJ 2020 Floral trait evolution of angiosperms on Pacific islands. *Am. Nat.*, 196, 87–100. (doi:10.1086/709018).

9. Ciarle R, Burns KC, Mologni F 2025 Flower size evolution in the Southwest Pacific. *Ann. Bot.*, 136, 287–296. (doi:10.1093/aob/mcaf005).

10. Zhang C, Zhang Q, Sun X, Wang R, Wang H, Zheng P 2026 Biogeographical variation of angiosperm taxonomic traits exhibits a globally consistent structure. *Nat. Plants*, 12, 1707–1724. (doi:10.1038/s41477-026-02358-w).

11. Sicard A, Lenhard M 2011 The selfing syndrome: a model for studying the genetic and evolutionary basis of morphological adaptation in plants. *Ann. Bot.*, 107, 1433–1443. (doi:10.1093/aob/mcr023).

12. Fenster CB, Armbruster WS, Wilson P, Dudash MR, Thomson JD 2004 Pollination syndromes and floral specialization. *Annu. Rev. Ecol. Evol. Syst.*, 35, 375–403. (doi:10.1146/annurev.ecolsys.34.011802.132347).

13. Rosas-Guerrero V, Aguilar R, Martén-Rodríguez S, Ashworth L, Lopezaraiza-Mikel M, Bastida JM, Quesada M 2014 A quantitative review of pollination syndromes: do floral traits predict effective pollinators? *Ecol. Lett.*, 17, 388–400. (doi:10.1111/ele.12224).

14. Knight TM, Steets JA, Vamosi JC, Mazer SJ, Burd M, Campbell DR, Dudash MR, Johnston MO, Mitchell RJ, Ashman TL 2005 Pollen limitation of plant reproduction: pattern and process. *Annu. Rev. Ecol. Evol. Syst.*, 36, 467–497. (doi:10.1146/annurev.ecolsys.36.102403.115320).

15. Harder LD, Aizen MA 2010 Floral adaptation and diversification under pollen limitation. *Philos. Trans. R. Soc. B*, 365, 529–543. (doi:10.1098/rstb.2009.0226).

16. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 Data from: GloPL, a global data base on pollen limitation of plant reproduction. Dryad Digital Repository. (doi:10.5061/dryad.dt437).

17. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 GloPL, a global data base on pollen limitation of plant reproduction. *Sci. Data*, 5, 180249. (doi:10.1038/sdata.2018.249).

18. Burns JH, Bennett JM, Li J, Xia J, Arceo-Gómez G, Burd M, Burkle LA, Durka W, Ellis AG, Freitas L et al. 2019 Plant traits moderate pollen limitation of introduced and native plants: a phylogenetic meta-analysis of global scale. *New Phytol.*, 223, 2063–2075. (doi:10.1111/nph.15935).

19. Bennett JM, Steets JA, Burns JH, Burkle LA, Vamosi JC, Wolowski M, Arceo-Gómez G, Burd M, Durka W, Ellis AG et al. 2020 Land use and pollinator dependency drives global patterns of pollen limitation in the Anthropocene. *Nat. Commun.*, 11, 3999. (doi:10.1038/s41467-020-17751-y).

20. Dawson-Glass E, Hargreaves AL 2022 Does pollen limitation limit plant ranges? Evidence and implications. *Philos. Trans. R. Soc. B*, 377, 20210014. (doi:10.1098/rstb.2021.0014).

21. Wessel P, Smith WHF. 1996 A global, self-consistent, hierarchical, high-resolution shoreline database. *J. Geophys. Res. Solid Earth* 101, 8741–8743. (doi:10.1029/96JB00104).

22. Govaerts R, Nic Lughadha E, Black N, Turner R, Paton A 2021 The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity. *Sci. Data*, 8, 215. (doi:10.1038/s41597-021-00997-6).

23. Fick SE, Hijmans RJ. 2017 WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *Int. J. Climatol.* 37, 4302–4315. (doi:10.1002/joc.5086).

24. Weigelt P, König C, Kreft H 2020 GIFT – A Global Inventory of Floras and Traits for macroecology and biogeography. *J. Biogeogr.*, 47, 16–43. (doi:10.1111/jbi.13623).

25. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Global patterns and drivers of bee richness and endemism on islands. *Nature*. (doi:10.1038/s41586-026-11325-6). Published 18 November 2026.

26. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Data and code from: Global Patterns and Drivers of Bee Richness and Endemism on Islands. Zenodo. (doi:10.5281/zenodo.23222636).

27. Trethowan LA, Jennings L, Bramley G, Briggs M, Clark R, Dawson S, Fontaine M, Heatubun C, Lewis G, Lucas E et al. 2024 Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. *J. Biogeogr.*, 51, 1659–1669. (doi:10.1111/jbi.14751).

28. Keasar T, Bodner L 2025 Do flowers with specialized morphologies produce more nectar and pollen? *Am. J. Bot.*, 112, e70125. (doi:10.1002/ajb2.70125).

29. Jirgal N, Ohashi K 2023 Effects of floral symmetry and orientation on the consistency of pollinator entry angle. *Sci. Nat.*, 110, 19. (doi:10.1007/s00114-023-01845-w).

30. Schrader J, Wright IJ, Kreft H, Westoby M 2021 A roadmap to plant functional island biogeography. *Biol. Rev.*, 96, 2851–2870. (doi:10.1111/brv.12782).

31. Jin L, Li M, Wang ZH, Sauquet H, Onstein RE, de Frens D, Clarke JT, Yan HF, Ge XJ. 2026 Evolutionary history and the global distribution of seed dispersal modes in angiosperms. *New Phytol.*, 250, 1217–1230. (doi:10.1111/nph.70967).

32. Poppenwimer T, Mayrose I, DeMalach N. 2023 Revising the global biogeography of annual and perennial plants. *Nature*, 624, 109–114. (doi:10.1038/s41586-023-06644-x).

33. Poppenwimer T. 2022 LifeForm Trait Database. Version 1. figshare. (doi:10.6084/m9.figshare.20764777.v1).

34. Traveset A, Tur C, Trøjelsgaard K, Heleno R, Castro-Urgal R, Olesen JM 2016 Global patterns of mainland and insular pollination networks. *Glob. Ecol. Biogeogr.*, 25, 880–890. (doi:10.1111/geb.12362).

35. Hiraiwa MK, Ushimaru A 2017 Low functional diversity promotes niche changes in natural island pollinator communities. *Proc. R. Soc. B*, 284, 20162218. (doi:10.1098/rspb.2016.2218).

36. Hiraiwa MK, Ushimaru A 2024 Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. *Funct. Ecol.*, 38, 1296–1308. (doi:10.1111/1365-2435.14527).

37. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. *Ecol. Lett.*, 19, 992–1006. (doi:10.1111/ele.12624).

38. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. *New Phytol.*, 217, 939–955. (doi:10.1111/nph.14855).

## Data and code availability

Original data sources are cited, including all GBIF download identifiers (Table S12). Database 1.0 comprises 222,688 resolved cells; its rights-filtered derivative contains 46,274 cells, including 1,382 of 48,497 reproductive-assurance cells. The full archived ledger and H3b original inputs were hash-verified; all six original H3b result rows reproduced their estimates, standard errors and counts (Table S6a). Strict full H1 numerical replay remains incomplete (Table S2c); Fig. 4 and 6 displayed fits were reproduced. The open derivative alone cannot refit all models. The versioned code archive, source-specific access arrangements and any restricted reviewer-access route remain to be finalised before submission.

**Figure 1. Global scope and analytical workflow.** (a) Recorded island-flora coverage (4,379 analytical floras). (b) GloPL: 1,248 sites and 2,969 records from 919 publications; positive-distance sites are not independently verified islands. (c) Island polygons define the GBIF extraction; the resulting roster provides both the island-by-species records and the species targets for trait acquisition. Source tables and text-based LLM/rule extraction contribute to the evidence-graded database, which is joined back by accepted species name. The three-row table illustrates the schema; the SC bar is an actual pre-covariate aggregate (18 SC, four SI, 20 unclassifiable species). (d) Analysis-specific inputs: H1–H2 use island traits, H3 uses GloPL and Direct-only species scores for H3b, and H4 uses island traits with matched native bee richness. Arrows denote data operations, not causal paths. SC, self-compatibility; SI, self-incompatibility.

**Figure 2. Self-compatibility increases with isolation in all four regions.** Circles show unadjusted equal-island bin means of self-compatible-species prevalence; curves are regional beta-binomial predictions at mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Regional nominal two-sided P values are shown. Full trait models and sensitivities: Figure S11, Table S2.

**Figure 3. Floral accessibility varies with isolation beyond reproductive assurance.** Regional reproductive-assurance and accessibility concordance scores (−1 to 1); accessibility predictions condition on reproductive assurance. Circles show unadjusted equal-island bin means, curves hold covariates at means over central 90% distance support, ribbons are pointwise 95% spatial-cluster intervals. Panel counts refer to accessibility masks; assurance counts are 1,990, 347, 1,103 and 249, respectively. Accessibility q values use the retained eight-test BH family. See Figure S12 and Table S3.

**Figure 4. Tropical floral reassembly depends on tube depth.** (a) Radial prevalence among deep and shallow/open flowers on the same 257 tropical islands (718 species). (b) Paired within-island difference. Circles show equal-island bin means; curves hold covariates at means over central 90% distance support. (c) Paired slope per tenfold (1 + distance), adjusting separately for carrier self-compatibility or autonomy on fixed masks. Ribbons and intervals: pointwise 95% spatial-cluster intervals. High-only and direct regional contrasts were unsupported; see Figure S8 and Tables S8b–c and S9b–c.

**Figure 5. Pollen limitation and the two reproductive routes.** (a) Pollen limitation (exp of mean log pollen-addition response), 1,408 cells from 919 publications. Circles are publication-weighted nuisance-adjusted means at zero distance and four positive-distance quartiles. (b,c) Direct reproductive-assurance and accessibility scores (0–1), respectively, with nuisance-adjusted observed bin means; numbers indicate measurement cells, not species. Curves hold covariates at weighted means; (b,c) span central 90% score support. Ribbons are pointwise 95% publication-cluster intervals; P values use the finite-publication t reference. Species samples differ; see Tables S5–S6.

**Figure 6. Native bee richness and floral accessibility at comparable geographic isolation.** Shallow/open floral prevalence in northern midlatitude and tropical matched cohorts (88 and 115 islands), with and without self-compatibility (SC) adjustment. Circles are unadjusted equal-island bin means; curves hold covariates at means over central 90% support and ribbons show pointwise 95% spatial-cluster intervals. Richness ticks represent log10(richness + 1); Holm P values refer to SC-adjusted models. The direct regional contrast was unsupported; these are conditional associations. Upstream richness gradients and sensitivities: Figure S14 and Appendix S14.
