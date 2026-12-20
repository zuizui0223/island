# Reproductive assurance, floral reassembly and pollination constraints across the world's islands

## Abstract

Island isolation poses a reproductive challenge, but does it impose a single floral syndrome? We examined seven traits across 4,379 recorded island floras using a database of 106,295 angiosperm species. Self-compatibility increased with isolation in all four geographical regions (nominal tests), whereas autonomous selfing and floral architecture followed less uniform patterns. In the tropics, the apparent increase in autonomous selfing was largely consistent with the composition of compatible lineages. Floral accessibility increased with isolation after adjustment for measured reproductive-assurance scores most clearly in northern high latitudes and the tropics; tropical radial symmetry increased among deep rather than shallow flowers. Across 2,969 pollen-addition records, pollen limitation increased with isolation; autonomous selfing and floral accessibility were associated with lower limitation. Native bee richness covaried negatively with shallow/open flower prevalence in the matched northern cohort, even after compatibility adjustment. However, extended tests of potential long-mouthpart pollinator loss on 276 northern islands did not discriminate a continuous redundancy mechanism from a complete-loss mechanism. Together, these results distinguish a recurrent association of reproductive capacity with isolation from a geographically contingent reassembly of floral phenotype. Island floral syndromes need not represent a single trajectory towards selfing and morphological simplification.

**Keywords:** breeding systems, floral architecture, island biogeography, macroecology, pollen limitation, reproductive assurance, self-compatibility

## Introduction

Does geographic isolation impose one floral syndrome on island plants, or favour reproductive assurance while allowing different floral responses? Island colonists may encounter few compatible mates or unreliable pollen delivery. Self-compatibility can alleviate mate limitation, whereas autonomous selfing can reduce dependence on animal vectors. Floral attraction and access may instead depend on the available visitors and on the traits of the colonising flora.

Baker's law concerns the filtering of colonists capable of uniparental reproduction, not necessarily high realised selfing rates [1,2,3]. Self-compatibility permits self-fertilisation but does not necessarily ensure autonomous pollen deposition. Island occurrence is already associated with compatibility and autofertility [4,5], and species-level colonisation models identify interactions with lifespan, floral symmetry and arrival opportunity [6]. Mutualism-associated differences in island plant richness have also been reported [7]. Here we test trait composition within recorded island floras along continuous coastline separation, rather than species-level island occurrence. Island–mainland sister comparisons have revealed family- and archipelago-dependent flower-size changes [8], including contrasting trajectories of animal- and wind-pollinated flowers in the Southwest Pacific [9]. At a broader scale, spatial covariance in taxonomic traits is already known to relate to climate and phylogenetic composition [10].

The selfing syndrome concerns changes in floral investment and architecture associated with a transition towards self-fertilisation [11]. Pollination syndromes instead connect combinations of traits to functional aspects of animal-mediated reproduction [12,13]. We therefore ask whether floral associations persist beyond measured reproductive traits and whether access-related traits change together. Symmetry and tube depth constrain different aspects of access; their joint distribution may reveal structure obscured by a single score. Morphology does not identify realised visitors.

Pollen addition measures the gain in reproduction when extra pollen is supplied, integrating pollen quantity, quality and the reproductive context [14,15]. The GloPL database [16,17] has already been used to relate reproductive traits and pollinator dependence to limitation [18,19]. We instead link continental coastline distance, distinct from position within a species' range [20], to contemporary pollen limitation and examine the functional correspondence of the same traits used in our island analyses. Published native bee richness provides animal-side context, not a measure of effective service.

Four questions test this distinction. H1 asks which reproductive and floral traits recur with isolation across regions, and whether compatibility-conditioned lineage composition accounts for autonomous-selfing patterns. H2 asks whether measured reproductive assurance is sufficient to account for floral architecture, including the contrasting responses of symmetry and tube depth. H3 connects these assemblage patterns to contemporary reproductive constraints through the isolation–pollen limitation gradient (H3a) and the functional correspondence of traits (H3b), with exploratory depth-specific and visitor-specific tests. H4 asks whether the pollinator side of the mutualism helps account for floral composition: first through matched native bee richness, then through increasingly explicit tests of visitor identity, potential reach, source-pool loss and reproductive dependence. The four questions form a sequence of ecological predictions rather than a single fitted historical causal chain; the extended tests are retrospective.

## Materials and Methods

### Global island plant database

We used 8,264 island units from GSHHG 2.3.7 high-resolution geometry [21] after excluding a continental split component. The broad H1 union comprises 4,379 islands (Figure 1), and the trait database 106,295 accepted angiosperm species (Figure S9).

We assigned Global Biodiversity Information Facility (GBIF) records from 103 spatial-block downloads to exact island polygons and deduplicated them globally (Table S12 lists DOIs). Records indicate presence, not standardised absence or abundance. Trait evidence from floras, monographs, public resources and literature retains source provenance; species-direct high/medium evidence takes priority over validated lower-confidence evidence. Missing traits remain missing; family-level inference was not a general fill rule.

The final trait dataset contained 222,688 resolved cells of 318,885 possible species-by-axis cells (69.83%) across three raw evidence axes: flower colour, floral structural complexity and reproductive assurance. The broad all-analysis-eligible evidence scope was used as the primary plant analysis, with species-direct high/medium evidence retained as a Direct-only sensitivity.

Of 1,039,757 island-by-species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary frame therefore retains all recorded floras and estimates contemporary composition, not native colonisation or in-situ evolution.

The sensitivity to floristic origin uses the World Checklist of Vascular Plants (WCVP; [22]). Accepted names and native distributions were matched at TDWG level 3; unresolved records were upgraded only when island assignment was unambiguous and the species was native in that unit. Introduced records were never overwritten. This establishes regional compatibility, not focal-island nativeness. Exact archive and mapping provenance, including the historical inputs recovered from private archives, is documented in Appendices S2 and S7.

### Geographic isolation and covariates

Isolation is minimum island–continental coastline separation on a mean-radius sphere (6371.0088 km), with both geometries from GSHHG 2.3.7, reconstructed continental siblings and artificial dateline edges omitted. Minimum minor-great-circle arc separation is not an ellipsoidal distance (Appendix S1).

The geography audit identified 1,113 broad-H1 islands that had been assigned spurious zero distance when GSHHG island polygons were compared with a coarser Natural Earth continental geometry. Under the source-matched coastline metric, all 1,113 have positive distance. This correction is a post-hoc measurement repair selected as the primary submission baseline, not a new prospective confirmation.

Plant models use standardised log distance, log area and four climate principal components from WorldClim 2.1 (10 arc-minute, 1970–2000 [23]); deterministic interior sampling, eight bioclimatic variables, elevation and the original raster-verification limit are described in Appendix S12. Spatial-block covariance addresses dependence. Isolation represents source separation and connectivity rather than a randomised treatment.

Four predeclared geographic replication strata were analysed separately: northern mid-latitude, northern high-latitude, tropical and southern extratropical islands. These strata were used to assess recurrence of response structure, not to require identical coefficients among regions.

For GloPL, geographic exposure was recomputed from each site's coordinates against the same continental geometry. Sites lying on seeded continental land were assigned zero distance; 996 of 1,248 sites are true continental zeros and remain zero in the corrected baseline.

### H1: seven separate trait responses

The primary analysis is broad contemporary island flora with All evidence. Each of seven binary traits is fitted separately in each of four regions by beta-binomial logit regression, adjusting for standardised corrected log isolation, log island area and climate PC1–4. Reproduction, colour and structure are labels, not aggregate scores. Spatial-block sandwich standard errors use a finite-cluster t reference with G−1 degrees of freedom and pointwise 95% intervals. All individual p values are two-sided and unadjusted; no Holm correction is applied. This final inferential specification was selected retrospectively on 4 October 2026 after comparison of alternatives and was not preregistered. Individual significance does not establish family-wise significance or formal differences between regional slopes.

WCVP-compatible flora and Direct-only evidence are separate sensitivities using identical model and inference rules. A retrospective numerical sensitivity used analytic curvature on the free coordinates of the constrained beta-binomial likelihood and the same spatial-block inference, conditional on the selected concentration boundary (Appendix S3.1).

A post-hoc paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state species-Direct records. Each island required at least five carriers in each depth class; equal-island regressions used raw H1 log distance, area, climate, carrier count and documented coverage. The eight planned regional contrast slots were Holm-adjusted. Joint genus/geography reweighting ranges describe sensitivity, not confidence intervals (Appendices S8 and S13).

As a retrospective extension, we separated the isolation association of autonomous or delayed selfing from the representation of compatible lineages. Equal-island regressions and 9,999 species-coherent label permutations preserve compatibility and WP phylogenetic strata, after excluding documented introduced occurrences. Regional contrasts use a common scale of log isolation. We assessed recorded-native/range-compatible and species-direct subsets, missing-autonomy coverage and influence of individual taxa and blocks (Appendix S17, H1).

### H1 extension: candidate mainland composition

We compared species-Direct traits in recorded island floras with geographically and climatically defined candidate mainland native floras from GIFT [24], using matched carrier sets and reference pools. These pools are not inferred ancestors. We decomposed joint symmetry–depth prevalence into marginal products and covariance, then partitioned the island-minus-source covariance into between- and within-genus components. In a separate climate-disjoint cohort with at least ten carriers in each depth group on both sides, joint radial–deep prevalence equals depth prevalence multiplied by conditional radial prevalence. Its island–source difference was partitioned using the two-factor midpoint identity. These are descriptive composition partitions on different eligible cohorts (Appendices S9 and S13).

### H2: separating reproductive assurance from additional floral change

The species-level reproductive score, `selfing_core`, uses compatibility, mating system and autonomous-selfing capacity, excluding attraction and architecture traits. We fitted its association with isolation and the associations of `plain_colour` and `generalized_accessible` with isolation conditional on `selfing_core`, area and climate. The accessibility score combines generalised form, actinomorphy and shallow/open tubes. Persistence after conditioning is statistical decomposition, not causal mediation.

A complete-three-component Direct-only sensitivity uses 564 species with all reproductive components informative (2,610 islands before covariate filtering). It tests incomplete score measurement, not formal errors-in-variables correction (Appendix S4).

We analysed five raw colour states and colour × form/depth as joint and colour-conditioned architecture, rather than classifying realised pollinators (Appendix S4).

The tropical paired-trait contrast was also evaluated after conditioning on reproductive traits on identical island masks within each comparison. We used the whole-flora mean or the reproductive-known subset of the paired morphology carriers, with at least ten scored reproductive species. The original eight score-by-roster slots per scope were retained for Holm adjustment; joint reweighting used common genus multipliers for response and reproductive covariate (Appendices S8 and S13).

As retrospective alternatives to pollinator-mediated explanations, separate dispersal and life-history diagnostics compared depth-specific carrier composition and nonpaired whole-flora source-relative composition on matched island masks (Appendix S16). These were not joint mediation tests.

### H3: contemporary reproductive constraints and trait compatibility

#### H3a: experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [16,17]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), repeated measurements were aggregated by publication, coordinate and measurement. Each publication had total weight one. The primary model related pollen limitation to standardised corrected log distance, adjusting for geographic context and experimental conditions, with publication-cluster-robust uncertainty.

With 996 of 1,248 GloPL sites correctly assigned continental zero distance, we report the full-sample gradient and a post-hoc offshore gradient restricted to positive-distance measurements. Each model standardizes log distance within its own analytic sample, so coefficient magnitudes cannot be directly compared; positive-distance sites are not independently verified island sites. The offshore fit tests a continuous gradient beyond a mainland/offshore contrast. Binary mainland/offshore, leave-one-publication-out and measurement-definition checks remain in Supplementary Table S5. These are robustness analyses, not separate confirmations. Pollen addition measures reproductive constraint, not pollinator abundance, richness, visitation or decline.

#### H3b: functional bridge from H2 traits to current pollen limitation

H3b was an explicitly post-hoc functional triangulation analysis. Species in the H2 trait dataset were exact-matched to GloPL species after only case normalization and underscore/space normalization; synonym rescue and genus fallback were not used.

The primary H3b predictors were the literal Direct-only species-level H2 scores used in the plant analysis: `selfing_core` and `generalized_accessible`. Both are soft-membership scores scaled from 0 to 1, with higher values representing stronger concordance with reproductive assurance or generalised accessibility, respectively. Missing component traits were not coded as zero.

For each H2 score, we fitted:

`pollen limitation ~ H2 trait score + standardised distance + geographic context + measurement conditions`.

Each publication again received total weight one and uncertainty was publication-cluster robust. A negative H2-score coefficient indicates that species expressing the island-associated trait state more strongly tend to experience lower current experimental pollen limitation, conditional on geographic distance and measured study structure.

We also retained atomic-trait sensitivities. Because the global colour response was geographically heterogeneous and lacked a single directional functional prediction, colour was not promoted into the global H3b bridge.

We further linked directly classified floral depth, recorded visitor portfolios and GloPL supplementation data. A separate single-species study allowed comparisons of pollen receipt within visitor taxon and locality as floral tube length varied. These comparisons distinguish potential access, visitor breadth and pollen delivery; the network and supplementation sites do not form a common mediation cohort (Appendix S17, H3).

### H4: retrospective pollinator-side correspondence

Marshall et al. [25,26] already reported island native bee richness declining with isolation. We ask whether their published richness measure covaries with atomic floral traits in our matched island floras. This is a post-hoc cross-source integration relative to Article A; the upstream association is a same-roster consistency check, not a new discovery or independent replication. A mutual polygon overlap threshold of 0.90 yielded 225 matched island units. The original seven species-direct single-state high/medium trait endpoints were analysed in northern midlatitude and tropical cohorts with equal-island linear share models, log10(FinalRichNat+1), corrected log isolation, log area, four climate PCs and log10(coverage_adj+0.01) for published sampling coverage. Spatial-block CR1 standard errors used finite-cluster t references. The original 14-test Holm family, separate eight-test SC-conditioned floral family and fixed support gates were retained; no outcomes were refitted for this revision. For the shallow/open-tube cohorts, we also report the separate two-test Holm family of isolation–richness slopes and marginal and richness-adjusted isolation–depth slopes on identical rosters (88 northern islands in 25 blocks and 115 tropical islands in 45 blocks). The distance variable is standardised separately within each cohort.

Genus accounting partitions the observed richness–depth slope into genus-equal reference composition, within-genus species loading and a residual, using other spatial blocks' species rather than inferred ancestors. Direct common-support regional contrasts, origin and evidence-grade restrictions, alternative effort models, genus-label permutations, Bombus composition, body-size/derived-mouthpart and directly measured mouthpart coverage were retained as developmental tests. We also retain previously archived bird, moth and interaction-network checks (Appendix S10), without interpreting plant-defined syndromes as observed animal identity. Richness is not abundance, effective pollen transfer or historical loss. Full matched-link panels and the adverse evidence are indexed in Appendix S14.

The H4 extension compared selfing and floral traits on an identical southern roster under joint phylogenetic permutation, then screened recorded mouthpart composition in three focal northern families (Apidae, Syrphidae and Sphingidae). We compared island and independently constructed mainland source windows, accounting for unequal recording and uncertainty in missing mouthparts. A fixed 276-island northern panel with 2010–2021 repeated records was used to estimate detection-adjusted potential reach at a fixed distribution of deep flower depths, contrasting continuous loss of potential functional redundancy with the probability of complete loss. Finally, we tested whether these contrasts changed with source plant dependence on long-mouthpart visitors, using published visitation, single-visit effectiveness and experimental pollinator contribution. These are nested exploratory tests; no unrecorded species or unassessed plant dependence is treated as zero. Spatial inference and plant-clade permutations answer different questions (Appendix S17, H4).

## Results

### H1: recurrent self-compatibility and regional floral associations

The original 112 fits were reported as converged (Figure 2). Primary All evidence supports 17 of 28 individual associations at nominal two-sided P < 0.05. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted P values are reported in Supplementary Table S2.

On refitting, 93 of 112 models met all numerical tolerances, including all four primary self-compatibility models. The 111 converged fits retained the original coefficient signs and nominal significance decisions. All 19 discrepancies occurred at the upper concentration bound. A separate sensitivity analysis conditional on the selected boundary or interior retained signs and nominal decisions for all 112 models (Appendix S3.1, Tables S2b–c).

Candidate-mainland contrasts also distinguished compatibility from mating-system selfing: on 606 northern-midlatitude islands with identical carriers, the selfing contrast exceeded the compatibility contrast by 0.06981 (block interval 0.04827–0.09228), with the same direction in 45 strict recorded-native islands (+0.06057, interval 0.01080–0.10930). Absolute compatibility contrasts differed by origin scope (Table S9a).

A separate post-hoc common-classified-denominator tube-depth audit (Appendix S15) retained negative shallow/open and positive deep-tube associations in southern extratropical All evidence (213 islands; beta = -0.145058 and +0.163814; Holm p = 0.007160 and 0.014159). Direct-only directions were concordant but not Holm-supported; the northern-high shallow/open binary positive sign did not reproduce with the common three-category denominator. Literal-native and latitude-overlap support were insufficient. This is a denominator-sensitive southern pattern, not a demonstrated hemispheric interaction.

The compatibility-conditioned extension sharpened the distinction between reproductive capacity and its expression. After removing documented introductions, the tropical autonomy slope among SC species was +2.19 percentage points per SD of log isolation versus +1.97 under the phylogenetic expectation (471 species, 900 islands; excess +0.21, permutation p = 0.929). In a regional comparison on a common isolation scale, the corresponding excess was +4.01 in the southern extratropics (188 islands, nominal p = 0.0243), −0.26 in northern midlatitudes and +0.21 in the tropics. The direct regional test did not resolve heterogeneity (maxT p = 0.115); the southern estimate attenuated to +1.49 with at least five scored compatible species per island. Thus an apparent tropical increase in autonomy need not indicate enrichment within compatible lineages, whereas the southern result motivates a distinct, but coverage-sensitive, hypothesis (Appendix S17, H1).

### H2: floral associations after conditioning on reproductive traits

The `selfing_core` isolation slope was positive in all four regions in the primary analysis, although nominal support remained concentrated in the tropical and southern strata.

After conditioning on `selfing_core`, the isolation coefficient for `generalized_accessible` remained positive in all four primary strata (Figure 3). With finite-cluster t references and the retained eight-test BH family, q-values were 0.1764 in northern mid-latitudes, 0.00243 in northern high latitudes, 0.01913 in the tropics and 0.2977 in southern extratropical islands. Thus the primary evidence for a selfing-adjusted accessibility response is strongest in northern high latitudes and the tropics. In the Direct-only sensitivity, the tropical accessibility estimate remained nominally positive (finite-cluster p = 0.0475) but did not survive FDR correction (q = 0.1267); it is therefore not treated as a replicated FDR-supported result.

The complete-three-component Direct-only sensitivity restricted construction of the reproductive-assurance score to 564 species but retained a positive isolation coefficient for `generalized_accessible` in all four regions. FDR-adjusted q-values were 0.0508 in northern mid-latitudes, 0.0376 in northern high latitudes, 0.0376 in the tropics and 0.2706 in southern extratropical islands. The corresponding fitted island counts were 1,725, 221, 438 and 157. Thus the conditional accessibility signal in northern high latitudes and the tropics persists when every species contributing to the reproductive-assurance score has all three selfing components directly observed, which weakens a missing-component explanation without eliminating general measurement-error concerns.

Colour responses remained more heterogeneous. Southern adjusted plain colour remained supported after finite-cluster correction (q = 0.00243 in all-analysis and 1.8 × 10^-5 in Direct-only). Raw colour, architecture and colour-conditioned architecture analyses showed region-specific response patterns, including negative northern-high-latitude blue/purple architecture associations and a positive tropical Direct yellow/orange × butterfly/deep-tube pattern. These raw pattern analyses are descriptive and do not establish realised pollinator identity.

### Floral combinations and taxonomic composition: post-hoc extensions of H1–H2

Tropical floras illustrate how floral traits can be assembled in different combinations. Among 257 islands with paired species-Direct records, radial symmetry increased with isolation in deep flowers (+0.01988) but decreased in shallow/open flowers (−0.00774), with a positive paired slope (0.02762, 95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221). High-only evidence did not reproduce this contrast and literal-native support was insufficient; a robust cross-region difference was not established (Figure S8).

The paired contrast remained positive after whole-flora selfing_core adjustment (244 islands; 0.02796 to 0.01967, Holm p = 0.003613), although its joint reweighting range crossed zero. Four separate SC and autonomous-selfing adjustments retained positive joint ranges. Among morphology carriers with known reproductive states, the SC-adjusted slope was 0.02463 (188 islands; matched baseline 0.02889, Holm p = 0.00004177), and the autonomy-adjusted slope was 0.02089 (106 islands; matched baseline 0.02226, Holm p = 0.00005184). The complete-three-component carrier analysis lacked support. These comparisons show residual associations after measured reproductive conditioning, not causal separation of selective pathways (Figure 4A; Table S8b).

Across 666 tropical islands, radial–deep joint prevalence exceeded candidate mainland pools by 10.989 percentage points (block interval 8.958–13.313 pp), whereas bilateral–deep prevalence was 1.368 points lower; the corresponding native-subset contrasts were +12.63 and −6.58 pp. Of the broad radial–deep covariance difference (+4.018 pp), the between-genus component was +4.057 pp and the within-genus component was −0.039 pp (Figure 4B; Table S9b). The covariance contrast is not the total joint-prevalence contrast. In a separate climate-disjoint comparison (264 northern-midlatitude and 201 tropical islands), the radial–deep joint difference was +5.80 and +10.87 pp, respectively. The tropical-minus-northern difference of +5.07 pp partitions into +4.67 pp for depth prevalence and +0.40 pp for conditional symmetry (Figure 4C; Table S9c). The latter arithmetic does not establish a robust regional contrast: results depend on roster, reference and genus weighting, and the separate genus-grade residual tests did not survive multiplicity correction.

Separate retrospective tropical comparisons with breadth-matched candidate mainland pools showed water-dispersal-coded enrichment (+10.44 pp) and wind-dispersal-coded deficits (−9.23 pp; 91 documented native/nonendemic island floras, geographic source), and perennial-herb deficits (−6.03 pp geographic and −6.02 pp climatic source; 96 common-mask floras). These patterns also occurred outside focal floral carriers. Separate carrier and nonpaired whole-flora adjustments retained positive broad-flora symmetry–depth slopes; changes in slope were unsupported and original S8 slopes on native-context predictor masks lacked support (Appendix S16).

### H3: contemporary pollen limitation and reproductive function

#### H3a: contemporary pollen limitation along isolation gradients

Across 2,969 experiments, pollen limitation increased with corrected isolation (**β = 0.09191, SE = 0.03806; finite-publication two-sided p = 0.01594**). The post-hoc offshore-only gradient was also positive (**276 cells; 153 publications; 252 sites**; **β = 0.22031, SE = 0.09704; finite-publication p = 0.02459**; Figure 5A). Both slopes are positive, but their magnitudes are not directly comparable because distance was standardised separately.

The binary mainland/offshore indicator was unsupported; all 153 offshore leave-one-publication-out slopes were positive. Measurement-definition sensitivities were mixed, including an unsupported supplemental-only subset (Supplementary Table S5; Figure S5). These associations support possible pollen-supply constraints, not fewer pollinators or historical decline.

#### H3b: reproductive and floral traits associated with lower pollen limitation

Autonomous or delayed selfing showed a strong negative association with current pollen limitation (beta = -0.44492, p = 4.85 × 10^-8), with negative supplemental-only and within-publication sensitivities. Actinomorphy (beta = -0.38076, p = 1.47 × 10^-5) and generalised form (-0.18448, p = 0.04543) were also negative; compatibility alone was imprecise (-0.11885, p = 0.1502). Trait states were not experimentally assigned.

Direct-only `selfing_core` matched 455 species across 409 publications (beta = -0.29830, SE = 0.10352, p = 0.00417); the no-zero-constant sensitivity was supported but supplemental-only was not (p = 0.2907).

Direct-only `generalized_accessible` matched 143 species across 143 publications (beta = -0.29566, SE = 0.12896, p = 0.02334); supplemental-only (p = 0.04239) and no-zero-constant (p = 0.02082) sensitivities were also supported.

Thus the same two response families enriched along the island-isolation gradient are associated, in exact-species overlap, with lower current pollen limitation (Figure 5B–C). This functional alignment does not establish that historical pollen limitation caused the observed trait distributions.

The functional comparison pertains to component traits and scores rather than the joint symmetry-by-depth response: the joint morphology fit lacked required support (Table S8e; Appendix S13).

In the exploratory depth-specific comparison, mean pollen-limitation log ratios were 0.123, 0.469 and 1.560 for 12 shallow, 38 intermediate and 13 deep-flowered species. The shallow–deep contrast was −1.437 (three-pair Holm p = 0.0352), although adjustment for study measurement method weakened support and a strict within-clade comparison lacked variation. Shallow flowers did not have demonstrably greater recorded visitor-group diversity (229 species, p = 0.364), nor was that diversity associated with lower limitation in the overlapping species. Within two localities of Tritoniopsis revoluta, longer tubes increased pollen receipt more strongly for long-proboscid flies than for shorter-mouthed insects (difference in log slope +0.425 per 10 mm, nominal p = 0.000384); absolute mismatch alone did not predict receipt. This identifies a local visitor-specific functional response rather than a general advantage of shortening flowers (Appendix S17, H3).

### H4: matched pollinator-side evidence and limits of functional identification

Published native bee richness was negatively associated with corrected isolation in both matched shallow/open-tube cohorts (northern midlatitude beta = -0.199732, Holm p = 0.024012; tropical beta = -0.106210, Holm p = 0.010558; Figure 6A). All 26 estimable upstream sensitivity slopes were negative, although northern raw-effort and own-flora-richness adjustments lost nominal support. The source already establishes a general island bee richness gradient.

Among the 14 primary and eight separate SC-conditioned floral endpoint tests, only northern shallow/open-tube prevalence was Holm-supported in each family. Its richness coefficient was -0.047819 (95% pointwise CI -0.077665 to -0.017972; Holm p = 0.041489), and -0.044626 after SC adjustment (CI -0.075243 to -0.014009; Holm p = 0.048682). Tropical estimates were -0.016064 and -0.000662 (both Holm p = 1); the direct regional contrast on common support was unsupported (both Holm p = 1). The northern marginal isolation–depth slope was +0.001375 (p = 0.911), and the richness-adjusted slope -0.008176 (p = 0.568; Figure 6B,C). Their difference is a descriptive omitted-variable identity, not a causal indirect effect.

Of the northern richness–depth slope, -0.041976 corresponds to genus-equal reference composition, +0.003671 to within-genus species loading and -0.009514 to the residual (Figure 6D). Genus-equal weighting and stricter geometry weakened support; genus-label and residual contrast tests were unsupported. No robust reproductive-assurance association with bee richness was identified. Recorded Bombus specificity was unsupported or not estimable; all 384 directly measured mouthpart panels failed coverage gates. Other animal-channel comparisons did not establish a robust guild-specific mechanism. Thus the matched associations concern recorded bee diversity and atomic floral depth, not replication of the regional H2 accessibility result, explanation of the tropical joint architecture, or measured service (Appendices S10 and S14).

The extensions narrowed the plausible explanation for H4. Within compatible southern plants, the matched response of autonomous selfing versus shallow tubes to recorded visitor scarcity was not resolved (89 islands, adjusted p = 0.464); sparse recording and trait coverage prevent an inference of differential filtering. In the selected northern 56-island panel, long-mouthpart hawkmoth scarcity gave a positive shallow-tube excess after controlling for other mouthparts and family composition (+0.525 percentage points per SD), but spatially studentised permutation p = 0.352. Mainland–island lists were nearly nested before effort matching, yet unknown-length species were disproportionately island-only and matched turnover could be reproduced by sampling. Neither mean mouthpart diversity loss nor loss of its upper tail consistently predicted shallow enrichment.

On the fixed 276-island northern panel, detection-adjusted continuous loss and complete-loss probability had jointly adjusted shallow-share slopes of −0.199 and −0.114 percentage points per SD (difference −0.085, spatial/source p = 0.918). Updating the source dependence score from experimental pollinator contribution, visiting frequencies and measured or calibrated visitor efficiency expanded its all-northern candidate-pool support from eight to 29 plant species (273 islands). In the combined observed/calibrated score, the interaction contrast between continuous and complete loss was −0.091 for categorical depth (p = 0.873) and −0.266 for numerical depth (p = 0.738). The calibrated-only numerical-depth contrast pointed towards complete loss (−0.860, clade permutation p = 0.0141; spatial p = 0.436), with better blocked prediction than the continuous-loss model; this was not reproduced in the combined score. Source dependence is measured or estimated for a median 0.26% of the full candidate vascular flora. These tests constrain a simple long-mouthpart-loss account without establishing equivalence or ruling out channel-specific responses (Appendix S17, H4).

A further species-specific test evaluated potential reach at each plant's own numerical flower depth, rather than the fixed reference distribution. Among 39,052 variable source-eligible island–species cells (1,076 plants, 268 islands), comparing the same plant within spatial blocks and controlling island intercepts gave negative but imprecise associations of continuous redundancy loss and complete loss with recorded occurrence (−0.766 and −0.258 percentage points per exposure SD; difference p = 0.753). The 276-island species-fixed comparison and deeper-flower subsets yielded similar directions without robust effects. This distinguishes an assemblage-level change in shallow share from the representation of individual plant species; neither occurrence records nor potential reach establish effective pollination (Appendix S17.4.5).

A separate functional reanalysis of published Japanese field measurements (Hiraiwa and Ushimaru 2024; data doi:10.6084/m9.figshare.25025000.v1) identified a divergence between visitation and pollen delivery. Comparing the same plant species within season across five Izu island and three Honshu sites, the standardized island-by-depth slope was negative for stigma pollen deposition (−0.603 per 10 mm, nominal p = 0.037) but not for visit frequency (+0.162, p = 0.560). The direct standardized endpoint contrast on the same 88 species–site–season cells (10 species; 416 flowers) was −1.127 (95% CI −1.943 to −0.310; p = 0.014), remaining negative after omitting any one species or site. The result suggests that maintaining visitation need not maintain pollination function in deep flowers; the all-matched standardized deposition slope was less precise (p = 0.121), and the study does not identify individual visitor effectiveness or global replacement processes (Appendix S17.4.6).

## Discussion

### H1. A recurrent reproductive capacity, not a universal transition to selfing

The most consistent trait-level result is the positive isolation association of self-compatibility in each of four geographical strata, including WCVP-compatible All analyses. This extends earlier species-occurrence comparisons [1,3,4,6] to the composition of recorded floras along a continuous island-isolation gradient. It does not establish a colonisation filter from present-day occurrence alone. Moreover, compatibility, realised mating strategy and autonomous selfing need not move together. On matched northern-midlatitude carriers, the source-relative selfing contrast exceeded the compatibility contrast, although compatibility was lower than the candidate-source value in the broad cohort (Table S9a). Baker's law and autonomous reproduction thus represent distinct processes whose historical contributions remain unidentified.

The compatibility-conditioned tropical result gives this distinction an assemblage-level interpretation: the observed autonomy gradient can arise largely through representation of compatible lineages, without a detectable further shift towards autonomous selfing within them. The uncertain southern excess points to a possible second filter acting after compatibility, but does not distinguish pollinator limitation from selective documentation. Reproductive capacity is thus a common axis along which isolated floras are assembled; it should not be equated with a uniform independent shift towards autonomous reproduction.

### H2. Floral reassembly is multidimensional

Conditional accessibility associations in northern high latitudes and tropical All analyses suggest that measured reproductive assurance does not exhaust floral composition; this does not rule out residual reproductive confounding. Flower openness is known to increase with isolation in Malesian floras [27]; our comparison asks whether floral associations are reducible to measured reproductive traits and whether access-related states change together. The tropical depth-dependent symmetry contrast and the excess radial–deep combination relative to candidate mainland pools show why a single floral axis can be misleading: greater symmetry-related accessibility can coexist with deeper tubes. Symmetry, depth, rewards and orientation can affect different aspects of visitor behaviour [27,28,29]; the compositional contrast does not identify individual floral evolution or visitor breadth.

The tropical radial–deep covariance contrast was dominated by its between-genus component (+4.06 percentage points versus −0.04 within genera; Table S9b). This complements geographically structured trait covariance [10] and functional island biogeography [30]. Taxonomic representation therefore matters, but this accounting cannot identify colonisation or evolution. Prevalence, covariance and slope contrasts are distinct; evidence grade, carrier completeness and taxonomic adjustment limit generalisation.

Published dispersal and life-form classifications [31,32,33] reveal additional compositional differences outside the focal floral carriers (Appendix S16). Their separate adjustment tests did not establish an explanation of the symmetry–depth gradient. These categories describe representation, not realised seed transport or establishment; hydrochory need not involve seawater. Residual floral associations cannot be attributed to pollinator selection by elimination.

### H3. Distinct routes to reproduction under pollen limitation

Pollen limitation was positively associated with continental isolation in the main and offshore-only GloPL models. Coastline separation differs from within-range position [20]; limitation reflects pollen quantity and quality, mate availability and visitor interactions, not simply pollinator decline. Our contribution beyond earlier GloPL trait comparisons [18,19] is the correspondence with traits measured in island assemblages, using existing experiments.

Autonomous selfing and floral accessibility each have negative exact-species associations with current limitation, whereas compatibility alone has an imprecise association. This is consistent with their functional distinction, not a formal test of coefficient differences. H3a/b share GloPL and are not independent replications. Because evolved traits and assemblage sorting could already alter current limitation, the observed experimental response cannot be treated as the historical selective environment that produced those traits. Neither trait family supported attenuation of the isolation–limitation gradient in the frozen moderation tests (Appendix S7); lower average limitation is not isolation buffering. The supplemental-only isolation sensitivity was unsupported, and the joint-architecture functional comparison lacked support (Figure 5; Appendices S5 and S8).

The depth-specific and single-visit results add a biological reason for expecting heterogeneous architecture: a deep tube can impose a reproductive cost in some contexts while improving pollen receipt for an adapted visitor. A flower that becomes more accessible in one dimension need not become more accessible in all dimensions. This is consistent with the tropical radial–deep combination, but is not a direct experimental explanation of that assemblage pattern. The comparative data do not establish that increasing the number of visitor guilds is the route by which shallow flowers experience lower limitation.

### H4. Pollinator context: richness, potential reach and functional substitution

Published island bee checklists have established a richness–isolation gradient and a relationship with angiosperm richness [25,26]. In our matched northern-midlatitude cohort, lower native bee richness corresponds to greater shallow/open-tube prevalence, including after self-compatibility adjustment. Genus-reference composition accounts for much of this correspondence, a distinct endpoint from tropical joint architecture. Within-genus and residual tests, the near-zero marginal isolation–depth slope and unsupported regional contrast do not establish mediation; H2 and H4 use different reproductive adjustments.

Island network studies show that interaction structure and opportunities can vary with geography [34]. Local studies also show that remaining visitors can shift their floral niches when long-tongued pollinators are scarce [35], and that functional rather than taxonomic pollinator diversity can better track trait matching and reproductive success [36]. Richness cannot establish effective pollen delivery or channel loss; our Bombus and measured-mouthpart tests did not identify those mechanisms. Plant resources may also influence bee richness, and the cross-sectional associations cannot distinguish this reciprocal possibility from a plant response to pollinators or shared environmental and historical drivers. The progressively more explicit reach tests distinguish the disappearance of a visitor species from the loss of its potential function: other visitors may reach the same depth, and an unrecorded species may still be present. After effort and detection correction, neither continuous redundancy loss nor complete reach loss was a robust positive predictor. The dependence-modified analysis yielded an intriguing numerical-depth signal favouring complete loss, but it did not survive spatial inference or transfer to the hybrid score. This supports pursuing a channel-dependent hypothesis rather than treating any decline in taxonomic richness as a universal floral filter. Actual pollen transfer, visitor substitution and source-plant dependence remain the critical distinctions; the available dependence scores cover too few source species to infer the dominance of either mechanism.

### Scope and limitations

Recorded floras and species-level traits do not distinguish lineage sorting, founder variation and local evolution. Candidate mainland pools are contemporary references, not ancestral populations. GBIF records are opportunistic presences, not abundance or complete inventories; effort, digitization, taxonomic interest and coordinate uncertainty may vary with isolation [37,38]. Spatial adjustment does not remove these biases. Trait coverage of 69.83% is uneven among endpoints, and origin remains unresolved for 83.65% of island-by-species records; WCVP indicates regional compatibility rather than island nativeness.

H1 uses retrospective unadjusted tests. The subsequent matched-carrier comparison of reproductive and floral recurrence supported none of six estimable complete regional pairs (Appendix S11.1). H2 is conditional on an imperfectly measured reproductive score; the tropical Direct-only and strict joint-trait sensitivities limit its interpretation. H3a/b share GloPL and have mixed measurement sensitivities and unsupported combination-specific tests. H4 extends a retrospective matched-cohort analysis to nested, partly overlapping records and source pools. The reach model covers only three visitor families, uses a literature-extracted depth reference and conditional detection assumptions, and estimates potential access rather than effective function. Source dependence is partly calibrated from other studies and sparsely represented; neither the clade null nor spatial adjustment establishes causation. Adverse outcomes remain in the SI; no dataset jointly observes establishment history, effective visitation and reproductive consequences on the same complete island population roster.

## Conclusion

Island isolation is associated with a common reproductive capacity but not a common floral phenotype. Self-compatibility recurs across geographical regions, yet the expression of autonomous selfing and the assembly of floral traits depend on the lineages and ecological contexts represented. Floral accessibility can increase without uniform tube shortening or loss of floral complexity. Pollen-addition and visitor-specific observations make these alternative architectures biologically meaningful: the reproductive consequences of a floral configuration depend on how pollen is delivered. The northern bee-richness correspondence, together with the more demanding reach and dependence tests, distinguishes a broad pollinator context from a specific mechanism of function loss. We therefore propose that island syndromes are multidimensional assemblage responses to reproductive challenges, rather than a compulsory sequence of isolation, selfing and floral simplification. Distinguishing shared reproductive demands from the different ways of meeting them offers a framework for testing why island floras diverge in floral architecture.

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

The source citations identify the occurrence, geographical and pollen-addition datasets. A rights-filtered derivative includes 46,274 of the 222,688 resolved species-by-trait-axis cells (including 1,382 of 48,497 reproductive-assurance cells); 176,413 cells await source-specific rights review and one awaits semantic review. The complete trait compilation is not approved for redistribution. The accompanying aggregate tables and figure files support checking reported estimates, but do not provide all observations needed to refit the models. We verified all seven H1 input files against their original hashes. Strict numerical reproduction remained incomplete. Table S2c reports the model-level comparisons, including the failed fit. The permanent code and results archive, source permissions and lawful reviewer-access arrangements will be finalised before submission.
