# Reproductive assurance and floral accessibility as distinct responses to island isolation

## Abstract

Island isolation can constrain plant reproduction, but whether reproductive assurance alone accounts for floral change remains unclear. We combined a trait database of 106,295 angiosperm species with 4,379 recorded island floras. Predicted self-compatible species prevalence increased by 2.7–7.3 percentage points across the regional isolation ranges in all four regions. Floral accessibility increased after accounting for reproductive assurance in northern high latitudes and the tropics. Across tropical isolation gradients, predicted radial prevalence increased from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers; the paired contrast persisted after reproductive adjustment. Across 2,969 pollen-addition records, pollen limitation increased with isolation, while reproductive assurance (β = −0.298, p = 0.004) and accessibility (β = −0.296, p = 0.023) each corresponded to lower limitation. Among matched northern midlatitude islands, fewer native bee species corresponded to more shallow/open flowers at comparable isolation and self-compatibility. Rather than a single selfing syndrome, island floras point to two complementary reproductive routes: reduced reliance on pollinators and greater access for animal visitors.

**Keywords:** breeding systems, floral architecture, island biogeography, pollen limitation, reproductive assurance, self-compatibility

## Introduction

How do plants reproduce on isolated islands? Geographic separation can limit access to compatible mates and animal-mediated pollen. Classic descriptions of the island floral syndrome emphasise self-compatibility and inconspicuous, unspecialised flowers [1,2,3]. Inadequate pollination can favour selfing, which may be accompanied by reduced floral investment [2]. Yet open floral architecture could also sustain animal-mediated pollen transfer, and island floras reflect geographic source pools and ecological filtering [4]. We investigate whether greater reproductive assurance alone accounts for floral change, or whether accessibility to visitors represents a distinct response, and how both trait dimensions relate to pollen limitation and native bee richness.

Baker's law predicts that capacity for uniparental reproduction facilitates establishment after long-distance dispersal [5,6,7]. Self-compatibility and autofertility are overrepresented on islands [8,9], while colonisation also depends on lifespan, floral symmetry and arrival opportunity [10], and mutualisms influence island plant richness [11]. Whether reproductive assurance recurs along a continuous isolation gradient in different geographic regions is important for understanding assemblage formation. Compatibility permits self-fertilisation, mating system describes its realised expression, and autonomous selfing captures pollen transfer without visitors. These are related but distinct aspects of reproductive assurance (H1).

Floral architecture influences which animal visitors can access reproductive organs and rewards. Island–mainland sister comparisons reveal contrasting changes in floral size [12,13], and floral trait composition varies with climate and phylogeny [14]. The selfing syndrome connects reduced floral investment and architectural change to increased self-fertilisation [15], whereas pollination syndromes reflect trait combinations associated with animal-mediated reproduction [16,17]. We examine whether floral accessibility varies with isolation after accounting for reproductive assurance, and whether symmetry and tube depth change together or are reorganised (H2). Even self-fertile plants may benefit from outcross pollen.

Pollen limitation is a functional dimension of island reproduction: pollen-addition experiments quantify reproductive gains from supplemental pollen and integrate pollen quantity, quality and reproductive context [18,19]. GloPL [20,21] has linked plant traits to limitation [22,23]. We ask whether continental coastline separation, distinct from position within a species’ range [24], is associated with pollen limitation (H3a), and whether reproductive-assurance and accessibility scores correspond to lower limitation (H3b).

Pollinator communities represent the animal side of insular reproduction. At comparable geographic isolation, variation in native bee richness may correspond to variation in floral accessibility. We ask whether islands with fewer native bee species have more shallow/open flowers (H4). Together, these four hypotheses address the breeding system, floral architecture, reproductive constraint and pollinator environment of island floras (Figure 1).

## Materials and Methods

### Global island plant database

We extracted GSHHG 2.3.7 high-resolution L1 land polygons [25] (≥5 km², excluding continental land and one continental split component; 8,264 corrected units). We assigned vascular-plant occurrences from 103 coordinate-preserving GBIF block downloads (2-km query buffer; no year cutoff) to the original exact polygons and deduplicated records. The frozen roster contains 1,039,757 distinct island–accepted-species pairs across 4,505 islands and 115,328 names (Appendix S2; Table S12).

The island roster defined 106,295 eligible angiosperm targets. We integrated structured trait tables and flora/literature descriptions using source-table joins, rules and source-backed LLM extraction with verifiable quotations. Genus inference filled remaining gaps separately as Low evidence. The frozen database resolves 222,688 of 318,885 species-axis cells (69.83%) across colour, structure and reproductive assurance (55,887 High and 47,045 Medium, jointly Direct; 119,756 Low; Appendix S2; Figure S9).

We joined classifiable species-level traits back to the island roster by accepted name and geographical covariates by island ID. Species were counted once per island; missing states were excluded from denominators. The H1 union comprises 4,379 floras, with outcome-specific eligibility (Figure 1). H3 uses independent GloPL records (Direct scores for H3b); H4 adds geometry-matched native bee richness.

Of 1,039,757 island-by-species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary frame therefore retains all recorded floras and estimates contemporary composition, not native colonisation or in-situ evolution.

For the floristic-origin sensitivity, accepted names and native distributions from the World Checklist of Vascular Plants (WCVP; [26]) were matched at TDWG level 3. Unresolved records were upgraded only for unambiguous island assignments; introduced records were unchanged. This identifies regional compatibility, not island nativeness (Appendices S2 and S7).

### Geographic isolation and covariates

Isolation is minimum island–continental coastline separation on a mean-radius sphere (6371.0088 km), with both geometries from GSHHG 2.3.7, reconstructed continental siblings and artificial dateline edges omitted. Minimum minor-great-circle arc separation is not an ellipsoidal distance (Appendix S1).

Correcting the mismatch between GSHHG island polygons and coarser Natural Earth continental geometry resolved 1,113 spurious zero distances. The corrected metric is a retrospective measurement repair (Appendix S1).

Plant models use standardised log distance, log area and four climate principal components from WorldClim 2.1 (10 arc-minute, 1970–2000 [27]); deterministic interior sampling, eight bioclimatic variables, elevation and the original raster-verification limit are described in Appendix S12. Spatial-block covariance addresses dependence. Isolation represents source separation and connectivity rather than a randomised treatment.

We assessed recurrence across four predeclared geographic strata: northern mid-latitudes, northern high latitudes, tropics and southern extratropics.

For GloPL, geographic exposure was recomputed from each site's coordinates against the same continental geometry. Sites lying on seeded continental land were assigned zero distance; 996 of 1,248 sites are true continental zeros and remain zero in the corrected baseline.

### H1: reproductive assurance across isolation gradients

We fitted each of seven binary traits separately in four regions using beta-binomial logit regression with standardised corrected log isolation, log island area and climate PC1–4. The primary scope was all recorded flora with All evidence. Spatial-block sandwich standard errors used a finite-cluster t reference with G−1 degrees of freedom and pointwise 95% intervals. Individual p values are two-sided and nominal; the inferential specification was selected retrospectively and was not preregistered (Appendix S3.1).

WCVP-compatible flora and Direct-only evidence were analysed separately. Appendix S3.1 reports numerical replay and concentration-boundary sensitivities.

### H2: floral accessibility beyond measured reproductive assurance

The species-level reproductive score, `selfing_core`, uses compatibility, mating system and autonomous-selfing capacity, excluding attraction and architecture traits. We fitted its association with isolation and the associations of `plain_colour` and `generalized_accessible` with isolation conditional on `selfing_core`, area and climate. The accessibility score combines generalised form, actinomorphy and shallow/open tubes. Persistence after conditioning is statistical decomposition, not causal mediation.

A complete-three-component Direct-only sensitivity uses 564 species with all reproductive components informative (2,610 islands before covariate filtering). It tests incomplete score measurement, not formal errors-in-variables correction (Appendix S4).

We analysed five raw colour states and colour × form/depth as joint and colour-conditioned architecture, rather than classifying realised pollinators (Appendix S4).

### H2 extension: paired floral architecture and mainland composition

A post-hoc paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state species-Direct records. Each island required at least five carriers in each depth class; equal-island regressions used raw H1 log distance, area, climate, carrier count and documented coverage. The eight planned regional contrast slots were Holm-adjusted. Joint genus/geography reweighting ranges describe sensitivity, not confidence intervals (Appendices S8 and S13).

Using matched carriers and geographically and climatically defined GIFT [28] candidate mainland native floras (not inferred ancestors), we partitioned joint symmetry–depth prevalence into marginal products and covariance, including between- and within-genus components. A climate-disjoint cohort with at least ten carriers per depth group on both sides used a two-factor midpoint decomposition (Appendices S9 and S13).

The tropical paired-trait contrast was also evaluated after conditioning on reproductive traits on identical island masks within each comparison. We used the whole-flora mean or the reproductive-known subset of the paired morphology carriers, with at least ten scored reproductive species. The original eight score-by-roster slots per scope were retained for Holm adjustment; joint reweighting used common genus multipliers for response and reproductive covariate (Appendices S8 and S13).

Separate retrospective dispersal and life-history diagnostics tested alternative assembly explanations on matched masks (Appendix S16).

### H3: pollen limitation along isolation and plant trait gradients

#### H3a: experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [20,21]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), repeated measurements were aggregated by publication, coordinate and measurement. Each publication had total weight one. The primary model related pollen limitation to standardised corrected log distance, adjusting for geographic context and experimental conditions, with publication-cluster-robust uncertainty.

The post-hoc offshore-only fit restricted the sample to positive distances (not independently verified islands); the two gradients standardise distance separately. Binary mainland/offshore, leave-one-publication-out and measurement-definition checks are in Table S5. Pollen addition measures reproductive constraint, not pollinator abundance or decline.

#### H3b: reproductive assurance and accessibility in relation to pollen limitation

This post-hoc functional analysis exact-matched H2 and GloPL species after case and underscore/space normalisation, without synonym or genus rescue.

The primary H3b predictors were the literal Direct-only species-level H2 scores used in the plant analysis: `selfing_core` and `generalized_accessible`. Both are soft-membership scores scaled from 0 to 1, with higher values representing stronger concordance with reproductive assurance or generalised accessibility, respectively. Missing component traits were not coded as zero.

For each H2 score, we fitted:

`pollen limitation ~ H2 trait score + standardised distance + geographic context + measurement conditions`.

Publications again received equal total weight, with publication-cluster robust uncertainty and a two-sided t reference with the number of publications minus one degrees of freedom. Both scores require at least two informative components.

Atomic-trait sensitivities were retained; colour was not included in the global functional bridge because its direction varied geographically.

### H4: native bee richness and floral architecture

We matched the published native bee richness of Marshall et al. [29,30] to our island floras using mutual polygon overlap ≥0.90 (225 matched units). In this retrospective seven-trait cross-source analysis, the shallow/open endpoint was selected for focused interpretation. We fitted species-direct single-state High/Medium trait proportions in northern midlatitude and tropical cohorts using equal-island linear models. Predictors were log10(FinalRichNat+1), corrected log isolation, log island area, four climate PCs and log10(coverage_adj+0.01). Spatial-block CR1 standard errors used finite-cluster t references. We retained the original 14-test Holm family and the separate eight-test family conditioning on self-compatibility (SC). For shallow/open tubes, we compared isolation–richness and marginal versus richness-adjusted isolation–depth slopes on identical cohorts (88 northern islands in 25 blocks; 115 tropical islands in 45 blocks), standardising distance within each cohort.

Appendices S10, S14 and S17 describe genus accounting, regional contrasts, effort and evidence sensitivities, and exploratory visitor-channel analyses.

## Results

### H1: self-compatibility increases across all four regions

Self-compatibility increased with isolation in all four regions (Figure 2; nominal P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Across each region’s central 90% distance support, modelled prevalence increased by 2.7–7.3 percentage points. Selfing mating systems increased in the first three regions, and autonomous selfing increased in northern high latitudes and the tropics. In contrast, floral associations depended on the trait and geographic region: for example, shallow/open tubes increased in northern high latitudes but decreased in southern extratropics. Across all seven traits, 17 of 28 associations met nominal P < 0.05 (Figure S11; Table S2).

Self-compatibility also increased in all four WCVP-compatible floras. The full set of trait-specific associations was more sensitive to flora and evidence scope (10 of 28 nominally supported in WCVP All; 15 of 28 in broad Direct and 11 of 28 in WCVP Direct; Table S2).

In northern midlatitudes, the contrast with candidate mainland floras was more positive for realised selfing than for self-compatibility on identical carriers (+6.98 percentage points, 95% block interval 4.83–9.03; 606 islands), with the same direction in the strict recorded-native subset (Table S9a).

The southern decline in shallow/open tubes persisted under a common depth-class denominator in All evidence; the northern-high increase did not (Appendix S15).

Numerical replay and concentration-boundary checks retained the primary self-compatibility results (Appendix S3.1; Tables S2b–c).

### H2: floral accessibility increases beyond reproductive assurance in two regions

After adjusting for reproductive assurance, the isolation coefficient for floral accessibility remained positive in all four regions (Figure 3). The association was supported after false-discovery-rate adjustment in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913), but not in northern midlatitudes or southern extratropics (q = 0.1764 and 0.2977, respectively). The ordinary Direct-only tropical sensitivity retained the positive direction but did not meet the adjusted threshold (q = 0.1267; Figure S12).

The reproductive-assurance score also increased with isolation in all four regions, with nominal support concentrated in the tropical and southern strata (Figure S12).

Restricting reproductive-assurance scores to 564 species with all three reproductive components directly documented retained positive accessibility slopes in all four regions, with adjusted support in northern high latitudes and the tropics (both q = 0.0376). This strengthens the evidence for an accessibility association beyond measured reproductive assurance.

Colour responses were more heterogeneous, including increasing adjusted plain colour in southern extratropical floras (Appendix S4; Figure S12).

### H2 extension: depth-dependent floral reassembly in the tropics (post-hoc)

Tropical floras illustrate that access-related traits can change in opposite directions. Among 257 islands with paired species-Direct records, radial symmetry increased with isolation in deep flowers (+0.01988) but decreased in shallow/open flowers (−0.00774). Predicted radial prevalence rose from 59.8% to 74.9% in deep flowers and fell from 88.6% to 82.7% in shallow/open flowers across the central 90% isolation range. Consequently, the gap in radial prevalence narrowed with isolation (paired slope 0.02762, 95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221; Figure 4a,b).

The paired contrast persisted after adjustment for whole-flora reproductive assurance (244 islands; slope 0.01967, Holm p = 0.003613). On matched morphology-carrier cohorts, the slope changed from 0.02889 to 0.02463 after SC adjustment (188 islands) and from 0.02226 to 0.02089 after autonomous selfing adjustment (106 islands; Figure 4c); both adjusted 95% intervals excluded zero. High-only evidence did not reproduce the contrast; joint reweighting and complete-score sensitivities are reported in Figure S8, Figure S13 and Table S8b.

Compared with candidate mainland pools, 666 tropical island floras had 10.99 percentage points more radial–deep flowers (block interval 8.96–13.31) and 1.37 points fewer bilateral–deep flowers. The radial–deep covariance difference was predominantly between genera (+4.06 points versus −0.04 within genera; Figure S13B; Table S9b). This suggests that taxonomic representation contributes to floral reassembly.

Dispersal and life-form comparisons provide additional context for assembly, but did not account for the paired tropical slope (Appendix S16).

### H3: pollen limitation increases with isolation and declines with trait scores

#### H3a: contemporary pollen limitation along isolation gradients

Across 2,969 pollen-addition records, pollen limitation increased with corrected isolation (β = 0.09191, SE = 0.03806, p = 0.01594; Figure 5a). The positive association persisted in the positive-distance subset (276 cells, 153 publications, 252 sites; β = 0.22031, p = 0.02459; Table S5), although the distance scales are standardised separately.

The positive slope persisted across all 153 leave-one-publication-out fits in the positive-distance subset, with variation across measurement definitions (Table S5; Figure S5).

#### H3b: reproductive and floral traits associated with lower pollen limitation

Both Direct trait scores were associated with lower contemporary pollen limitation (Figure 5b,c): reproductive assurance (455 species, 409 publications; β = −0.29830, SE = 0.10352, p = 0.00417) and floral accessibility (143 species, 143 publications; β = −0.29566, SE = 0.12896, p = 0.02334). Accessibility retained support in supplemental-only and no-zero-constant sensitivities; assurance retained support in the latter only (Table S6).

Autonomous or delayed selfing was strongly associated with lower pollen limitation (β = −0.44492, p = 4.85 × 10⁻⁸), as were actinomorphy (β = −0.38076, p = 1.47 × 10⁻⁵) and generalised form (β = −0.18448, p = 0.04543). Compatibility alone was imprecise (β = −0.11885, p = 0.1502; Figure S6).

The component and composite score results identify trait correlates of pollen limitation; sample support was insufficient for the joint symmetry-by-depth test (Table S8e; Appendix S13).

### H4: fewer bees correspond to more shallow/open flowers in northern midlatitudes

Native bee richness declined with corrected isolation in both matched cohorts (Holm p = 0.024 northern midlatitudes and 0.011 tropics; Figure S14A), consistent with the published richness gradient [29].

At comparable isolation and other covariates, northern islands with fewer native bee species supported more shallow/open flowers (β = −0.047819, 95% CI −0.077665 to −0.017972; Holm p = 0.041489). The association persisted after SC adjustment (β = −0.044626, 95% CI −0.075243 to −0.014009; Holm p = 0.048682; Figure 6). This was the only endpoint supported in both Holm families. The corresponding tropical association and regional contrast were unsupported. In northern midlatitudes, the isolation–depth slope itself was near zero (p = 0.911; Figure S14C).

Genus-reference composition accounted for most of the northern richness–depth association. Sensitivity to geometry and genus weighting, and exploratory visitor-channel analyses, are reported in Appendices S10, S14 and S17.

## Discussion

### Reproductive assurance and floral accessibility as complementary responses

Island floras point to two complementary dimensions of reproduction: greater capacity to reproduce without pollinators and floral architecture that is more accessible to animal visitors. Self-compatibility increased with isolation across all four regions (H1), whereas floral accessibility increased in two regions after accounting for reproductive traits and showed contrasting changes in tropical flower architecture (H2). Pollen limitation rose with isolation but was lower at higher scores for both trait dimensions (H3). In northern midlatitudes, fewer native bee species corresponded to more shallow/open flowers at comparable isolation (H4). Together, these associations extend the classical reproductive-assurance explanation by connecting breeding systems and floral architecture to experimental pollen limitation and pollinator communities.

### H1: self-compatibility recurs across geographic regions

Earlier work established the overrepresentation of self-compatible plants on islands [5,7,8,10]. We extend this comparison along continuous isolation gradients across four geographic regions, including WCVP-compatible floras. Compatibility permits self-fertilisation, mating system describes its realised expression, and autonomous selfing reduces reliance on external pollen vectors. Their distinction matters: on matched northern-midlatitude carriers the selfing contrast with candidate mainland floras exceeded the compatibility contrast, even though broad-cohort compatibility was lower (Table S9a). The recurring association with geographic isolation extends Baker’s law to the composition of recorded floras and reveals which aspects of reproductive assurance recur across climatic regions.

### H2: floral accessibility extends the reproductive-assurance explanation

Flower openness is known to increase with isolation in Malesian floras [31]. Our contribution is to establish that an accessibility association with isolation persists after accounting for measured reproductive capacity in two climatic regions, including when all three reproductive components are directly documented. Tropical floras show why this association is not simply uniform simplification: radial symmetry increases among deep flowers even as it decreases among shallow/open flowers. Symmetry, depth, rewards and orientation constrain distinct aspects of visitor behaviour [31,32,33]. The enrichment of radial–deep flowers relative to candidate mainland pools, and the prominence of between-genus covariance, connect this pattern to geographic trait covariance [14] and functional island biogeography [34]. Dispersal and life-form comparisons [35,36,37] add assembly context (Appendix S16). Together, these findings suggest that floral organisation is more varied than a selfing-associated change in architecture alone would predict.

### H3: both trait scores correspond to lower pollen limitation

Pollen-addition experiments reveal a reproductive consequence of limited pollen receipt: reproduction increases when additional pollen is supplied. The positive isolation–limitation gradient [24] identifies a shared constraint, while the separate negative associations of reproductive assurance and floral accessibility with limitation identify two trait dimensions related to reproductive performance. Our results extend earlier GloPL trait studies [22,23]: autonomous selfing, rather than compatibility alone, is especially closely associated with lower limitation. Accessible floral traits may also maintain opportunities for animal-mediated reproduction. This conjunction brings the geography of pollen limitation and the trait correlates of reproduction into the same comparative framework.

### H4: native bee richness adds an ecological gradient

In northern midlatitudes, islands with fewer native bee species [29,30] have more shallow/open flowers at comparable isolation and SC, even though distance alone does not predict this component. Native bee richness thus captures ecological variation in floral composition beyond geographic separation. Visitor interactions vary geographically [38], local visitor niches can shift where long-tongued pollinators are scarce [39], and functional diversity can correspond more closely than taxonomic richness to trait matching [40]. The geographic and animal-community dimensions of isolation are therefore complementary rather than interchangeable. The reported association was confined to the northern cohort, with no supported direct regional contrast.

### Scope and outlook

Our data describe recorded assemblage composition; colonisation, lineage sorting and local evolution may all contribute to these patterns. GBIF recording is uneven [41,42], trait coverage is 69.83%, and focal-island origin is unresolved for 83.65% of occurrence pairs. Evidence-grade and model sensitivities are reported in the SI; H1 uses nominal retrospective tests, H3 compares separate species cohorts, and H4 uses native bee richness as an ecological proxy. Measuring effective visits, pollen receipt and reproduction in the same island populations would establish how the two trait dimensions contribute to reproduction.

## Conclusion

Island isolation is associated with two distinct reproductive trait dimensions. Self-compatibility recurs across regions, while floral accessibility increases beyond measured reproductive assurance in two regions, with depth-dependent reassembly in tropical floras. Pollen limitation rises with isolation but is lower at higher scores for both trait dimensions, and shallow/open flowers are more prevalent on northern midlatitude islands with fewer native bee species at comparable isolation. Rather than a single selfing syndrome, these patterns point to complementary reproductive routes: reduced dependence on pollinators and greater accessibility to them.

## References

1. Carlquist S 1974 *Island biology*. New York, NY: Columbia University Press. (doi:10.5962/bhl.title.63768).

2. Barrett SCH 1996 The reproductive biology and genetics of island plants. *Phil. Trans. R. Soc. Lond. B*, 351, 725–733. (doi:10.1098/rstb.1996.0067).

3. Ciarle R, Burns KC 2025 The island syndrome in plants on New Zealand’s outlying islands: a review. *N. Z. J. Bot.*, 63, 2300–2324. (doi:10.1080/0028825X.2024.2377418).

4. König C, Weigelt P, Taylor A, Stein A, Dawson W, Essl F, Pergl J, Pyšek P, van Kleunen M, Winter M et al. 2021 Source pools and disharmony of the world’s island floras. *Ecography*, 44, 44–55. (doi:10.1111/ecog.05174).

5. Baker HG 1955 Self-compatibility and establishment after ‘long-distance’ dispersal. *Evolution*, 9, 347–349. (doi:10.1111/j.1558-5646.1955.tb01544.x).

6. Cheptou PO 2012 Clarifying Baker's Law. *Ann. Bot.*, 109, 633–641. (doi:10.1093/aob/mcr127).

7. Pannell JR, Auld JR, Brandvain Y, Burd M, Busch JW, Cheptou PO, Conner JK, Goldberg EE, Grant AG, Grossenbacher DL et al. 2015 The scope of Baker's law. *New Phytol.*, 208, 656–667. (doi:10.1111/nph.13539).

8. Grossenbacher DL, Brandvain Y, Auld JR, Burd M, Cheptou PO, Conner JK, Grant AG, Hovick SM, Pannell JR, Pauw A et al. 2017 Self-compatibility is over-represented on islands. *New Phytol.*, 215, 469–478. (doi:10.1111/nph.14534).

9. Razanajatovo M, van Kleunen M, Kreft H, Dawson W, Essl F, Pergl J, Pyšek P, Winter M, Weigelt P 2019 Autofertility and self-compatibility moderately benefit island colonization of plants. *Glob. Ecol. Biogeogr.*, 28, 341–352. (doi:10.1111/geb.12854).

10. Zell AN, Miranda CH, Grady EL, Grossenbacher DL, Igić B 2025 Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. *New Phytol.*, 245, 420–432. (doi:10.1111/nph.20234).

11. Delavaux CS, Crowther TW, Bever JD, Weigelt P, Gora EM 2024 Mutualisms weaken the latitudinal diversity gradient among oceanic islands. *Nature*, 627, 335–339. (doi:10.1038/s41586-024-07110-y).

12. Hetherington-Rauth MC, Johnson MTJ 2020 Floral trait evolution of angiosperms on Pacific islands. *Am. Nat.*, 196, 87–100. (doi:10.1086/709018).

13. Ciarle R, Burns KC, Mologni F 2025 Flower size evolution in the Southwest Pacific. *Ann. Bot.*, 136, 287–296. (doi:10.1093/aob/mcaf005).

14. Zhang C, Zhang Q, Sun X, Wang R, Wang H, Zheng P 2026 Biogeographical variation of angiosperm taxonomic traits exhibits a globally consistent structure. *Nat. Plants*, 12, 1707–1724. (doi:10.1038/s41477-026-02358-w).

15. Sicard A, Lenhard M 2011 The selfing syndrome: a model for studying the genetic and evolutionary basis of morphological adaptation in plants. *Ann. Bot.*, 107, 1433–1443. (doi:10.1093/aob/mcr023).

16. Fenster CB, Armbruster WS, Wilson P, Dudash MR, Thomson JD 2004 Pollination syndromes and floral specialization. *Annu. Rev. Ecol. Evol. Syst.*, 35, 375–403. (doi:10.1146/annurev.ecolsys.34.011802.132347).

17. Rosas-Guerrero V, Aguilar R, Martén-Rodríguez S, Ashworth L, Lopezaraiza-Mikel M, Bastida JM, Quesada M 2014 A quantitative review of pollination syndromes: do floral traits predict effective pollinators? *Ecol. Lett.*, 17, 388–400. (doi:10.1111/ele.12224).

18. Knight TM, Steets JA, Vamosi JC, Mazer SJ, Burd M, Campbell DR, Dudash MR, Johnston MO, Mitchell RJ, Ashman TL 2005 Pollen limitation of plant reproduction: pattern and process. *Annu. Rev. Ecol. Evol. Syst.*, 36, 467–497. (doi:10.1146/annurev.ecolsys.36.102403.115320).

19. Harder LD, Aizen MA 2010 Floral adaptation and diversification under pollen limitation. *Philos. Trans. R. Soc. B*, 365, 529–543. (doi:10.1098/rstb.2009.0226).

20. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 Data from: GloPL, a global data base on pollen limitation of plant reproduction. Dryad Digital Repository. (doi:10.5061/dryad.dt437).

21. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 GloPL, a global data base on pollen limitation of plant reproduction. *Sci. Data*, 5, 180249. (doi:10.1038/sdata.2018.249).

22. Burns JH, Bennett JM, Li J, Xia J, Arceo-Gómez G, Burd M, Burkle LA, Durka W, Ellis AG, Freitas L et al. 2019 Plant traits moderate pollen limitation of introduced and native plants: a phylogenetic meta-analysis of global scale. *New Phytol.*, 223, 2063–2075. (doi:10.1111/nph.15935).

23. Bennett JM, Steets JA, Burns JH, Burkle LA, Vamosi JC, Wolowski M, Arceo-Gómez G, Burd M, Durka W, Ellis AG et al. 2020 Land use and pollinator dependency drives global patterns of pollen limitation in the Anthropocene. *Nat. Commun.*, 11, 3999. (doi:10.1038/s41467-020-17751-y).

24. Dawson-Glass E, Hargreaves AL 2022 Does pollen limitation limit plant ranges? Evidence and implications. *Philos. Trans. R. Soc. B*, 377, 20210014. (doi:10.1098/rstb.2021.0014).

25. Wessel P, Smith WHF. 1996 A global, self-consistent, hierarchical, high-resolution shoreline database. *J. Geophys. Res. Solid Earth* 101, 8741–8743. (doi:10.1029/96JB00104).

26. Govaerts R, Nic Lughadha E, Black N, Turner R, Paton A 2021 The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity. *Sci. Data*, 8, 215. (doi:10.1038/s41597-021-00997-6).

27. Fick SE, Hijmans RJ. 2017 WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *Int. J. Climatol.* 37, 4302–4315. (doi:10.1002/joc.5086).

28. Weigelt P, König C, Kreft H 2020 GIFT – A Global Inventory of Floras and Traits for macroecology and biogeography. *J. Biogeogr.*, 47, 16–43. (doi:10.1111/jbi.13623).

29. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Global patterns and drivers of bee richness and endemism on islands. *Nature*. (doi:10.1038/s41586-026-11325-6). Published 18 November 2026.

30. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Data and code from: Global Patterns and Drivers of Bee Richness and Endemism on Islands. Zenodo. (doi:10.5281/zenodo.23222636).

31. Trethowan LA, Jennings L, Bramley G, Briggs M, Clark R, Dawson S, Fontaine M, Heatubun C, Lewis G, Lucas E et al. 2024 Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. *J. Biogeogr.*, 51, 1659–1669. (doi:10.1111/jbi.14751).

32. Keasar T, Bodner L 2025 Do flowers with specialized morphologies produce more nectar and pollen? *Am. J. Bot.*, 112, e70125. (doi:10.1002/ajb2.70125).

33. Jirgal N, Ohashi K 2023 Effects of floral symmetry and orientation on the consistency of pollinator entry angle. *Sci. Nat.*, 110, 19. (doi:10.1007/s00114-023-01845-w).

34. Schrader J, Wright IJ, Kreft H, Westoby M 2021 A roadmap to plant functional island biogeography. *Biol. Rev.*, 96, 2851–2870. (doi:10.1111/brv.12782).

35. Jin L, Li M, Wang ZH, Sauquet H, Onstein RE, de Frens D, Clarke JT, Yan HF, Ge XJ. 2026 Evolutionary history and the global distribution of seed dispersal modes in angiosperms. *New Phytol.*, 250, 1217–1230. (doi:10.1111/nph.70967).

36. Poppenwimer T, Mayrose I, DeMalach N. 2023 Revising the global biogeography of annual and perennial plants. *Nature*, 624, 109–114. (doi:10.1038/s41586-023-06644-x).

37. Poppenwimer T. 2022 LifeForm Trait Database. Version 1. figshare. (doi:10.6084/m9.figshare.20764777.v1).

38. Traveset A, Tur C, Trøjelsgaard K, Heleno R, Castro-Urgal R, Olesen JM 2016 Global patterns of mainland and insular pollination networks. *Glob. Ecol. Biogeogr.*, 25, 880–890. (doi:10.1111/geb.12362).

39. Hiraiwa MK, Ushimaru A 2017 Low functional diversity promotes niche changes in natural island pollinator communities. *Proc. R. Soc. B*, 284, 20162218. (doi:10.1098/rspb.2016.2218).

40. Hiraiwa MK, Ushimaru A 2024 Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. *Funct. Ecol.*, 38, 1296–1308. (doi:10.1111/1365-2435.14527).

41. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. *Ecol. Lett.*, 19, 992–1006. (doi:10.1111/ele.12624).

42. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. *New Phytol.*, 217, 939–955. (doi:10.1111/nph.14855).

## Data and code availability

Original data sources and GBIF download identifiers are cited (Table S12). The frozen Database 1.0 and archived inputs are hash-verified; the rights-filtered derivative contains 46,274 of 222,688 resolved cells. Aggregate results and replay diagnostics are provided in Tables S2c and S6a; the open derivative alone cannot refit all models. Versioned reconstruction code and source-specific access arrangements, including any restricted reviewer access, must be finalised before submission.

## Generative AI disclosure (draft for author review)

Generative AI assisted source-text trait extraction, development and review of analysis and figure-generation code, and drafting and substantive editing of the manuscript. The trait extraction and verification workflow is described in Methods and Appendix S2. Final author verification, revision and disclosure of the specific tools and necessary records remain pending.

**Figure 1. Global data and four hypotheses on island plant reproduction.** (a) Recorded island floras. (b) GloPL pollen-addition experiments (252 positive-distance sites; not an island-only sample). (c) Island-derived plant names guide trait extraction; the resulting database is joined to the island roster. H1 assesses reproductive assurance across isolation gradients; H2 assesses floral accessibility and trait reassembly conditional on reproductive traits. H3a uses GloPL and site isolation; H3b joins Direct scores to GloPL. H4 joins native bee richness to species-Direct island trait proportions. High and Medium form the Direct scope; Low denotes genus inference. Arrows show data joins and processing. See Figure S9 for evidence acquisition.

**Figure 2. H1: Self-compatibility increases with isolation in all four regions.** Circles show unadjusted equal-island bin means of self-compatible-species prevalence; curves are regional beta-binomial predictions at mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Regional nominal two-sided P values are shown. Full trait models and sensitivities: Figure S11, Table S2.

**Figure 3. H2: Floral accessibility increases with isolation in two regions after accounting for reproductive assurance.** Accessibility score (−1 to 1; higher values denote more accessible floral traits). Circles show unadjusted equal-island bin means; curves are predictions conditional on reproductive assurance and mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Panel counts refer to accessibility masks. FDR q values use the original eight-test BH family. Separate reproductive-assurance models: Figure S12 and Table S3.

**Figure 4. H2: Tropical floral reassembly depends on tube depth.** (a) Radial prevalence among deep and shallow/open flowers on the same 257 tropical islands (718 species). (b) Paired within-island difference. Circles show equal-island bin means; curves hold covariates at means over central 90% distance support. (c) Paired slopes before and after separate adjustment for carrier self-compatibility (188 islands) and autonomous selfing (106 islands), per tenfold increase in (1 + distance). Each comparison uses identical islands and other covariates. Ribbons and intervals: pointwise 95% spatial-cluster intervals. Evidence and reweighting sensitivities: Figure S8 and Tables S8b–c and S9b–c.

**Figure 5. H3: Pollen limitation increases with isolation and is lower at higher reproductive trait scores.** (a) Pollen limitation (exp of mean log pollen-addition response), 1,408 cells from 919 publications. Circles are publication-weighted nuisance-adjusted means at zero distance and four positive-distance quartiles. (b,c) Direct reproductive-assurance and accessibility scores (0–1), respectively, with nuisance-adjusted observed bin means; numbers indicate measurement cells, not species. Curves hold covariates at weighted means; (b,c) span central 90% score support. Ribbons are pointwise 95% publication-cluster intervals; P values use the finite-publication t reference. The two scores use separate species cohorts; see Tables S5–S6.

**Figure 6. H4: Shallow/open flowers are more prevalent on northern islands with fewer native bee species.** Shallow/open floral prevalence in northern midlatitude and tropical matched cohorts (88 and 115 islands), with and without self-compatibility (SC) adjustment. Circles are unadjusted equal-island bin means; curves hold isolation and other covariates at means over central 90% richness support. Ribbons show pointwise 95% spatial-cluster intervals for SC-adjusted predictions; dashed curves omit SC adjustment. Richness uses a log10(richness + 1) axis; Holm P values refer to SC-adjusted models. Richness gradients, both sets of intervals and regional contrasts: Figure S14 and Appendix S14.
