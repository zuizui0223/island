# Reproductive assurance increases with island isolation while floral architecture diverges across regions

## Abstract

Does island isolation favour a common reproductive strategy while floral architecture responds differently across regions? We analysed 4,379 recorded island floras using a trait database targeting 106,295 angiosperms. Self-compatible species prevalence increased by 2.7–7.3 percentage points across isolation gradients in all four regions. Yet the proportion of shallow/open relative to deep flowers increased in northern high latitudes and decreased in southern extratropics; the North–South contrast persisted directionally across expanded trait databases. Floral accessibility increased with isolation in northern high latitudes and the tropics after accounting for reproductive assurance. In tropical floras, radial prevalence rose from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers. Across 2,969 pollen-addition records, pollen limitation increased with isolation; reproductive assurance (β = −0.298) and accessibility (β = −0.296) were each associated with lower limitation. Northern midlatitude islands with fewer native bee species had more shallow/open flowers at comparable isolation and self-compatibility. These findings reveal a globally recurrent reproductive response alongside geographically distinct configurations of floral architecture.

Keywords: breeding systems, floral architecture, island biogeography, pollen limitation, reproductive assurance, self-compatibility

## Introduction

How consistently do island plants respond to challenges of reproduction? Classic descriptions of island plants combine self-compatibility with inconspicuous, unspecialised flowers [1,2,3]. Yet the two trait dimensions have different functions: self-fertilisation can reduce reliance on pollen transfer between plants, whereas open floral architecture may facilitate access by animal visitors. Island floras also reflect geographic source pools and ecological filtering [4]. If reproductive assurance is a recurring response to isolation but the available pollination environments vary, northern and southern extratropical floras need not change their flowers in the same way. Tropical floras provide a further test of how floral traits are combined. We examine these patterns across the world’s island floras and connect them to experimental pollen limitation and the pollinator environment.

Baker's law predicts that uniparental reproduction facilitates establishment after long-distance dispersal [5,6,7]. Self-compatibility and autofertility are overrepresented on islands, yet previous comparisons found no near–far difference in self-compatibility [8,9]. Breeding system, lifespan, symmetry and arrival opportunity also influence island occurrence [10], and dependence on mutualists disproportionately contributes to the depletion of tropical island plant diversity relative to mainland diversity [11]. We ask whether reproductive assurance increases repeatedly along continuous isolation gradients across four geographic regions, distinguishing self-compatibility (the capacity for self-fertilisation), realised mating system and autonomous selfing (pollen transfer without visitors).

Floral architecture determines how animal visitors approach rewards and reproductive organs; accessible organs may benefit from outcross pollen even if a plant can self-fertilise. Island–mainland comparisons show heterogeneous changes in flower size [12,13] and geographic variation in trait combinations [14]. The selfing syndrome links reduced floral investment to self-fertilisation [15], whereas pollination syndromes link suites of floral traits to animal visitors [16,17]. The association between self-compatibility and radial symmetry in island occurrence [10] raises two questions: does floral accessibility vary with isolation beyond measured reproductive assurance, and do flower traits change together rather than along a single simplification axis? We examine whether accessibility varies in northern and southern extratropical floras and how symmetry and tube depth combine in tropical floras.

Pollen-addition experiments offer a functional link between floristic patterns and reproduction by quantifying the gain from supplemental pollen [18,19]. Global analyses of GloPL [20,21] have related pollen limitation to plant traits, pollinator dependence and land use [22,23]. We ask whether pollen limitation increases with distance from continental coastlines, a geographic dimension distinct from position within a species’ range [24], and whether the same reproductive-assurance and accessibility scores used to characterise island floras are associated with lower experimental pollen limitation.

Geographic separation and the local pollinator community describe different ecological aspects of isolation. At similar distances from continents, islands can differ in native bee richness. We therefore ask whether native bee richness corresponds to shallow/open floral prevalence after accounting for geographic isolation and self-compatibility. Together, the four questions distinguish the recurrence of reproductive assurance, geographic variation and reassembly of floral architecture, their relation to pollen limitation, and the pollinator-community context (figure 1).

## Materials and Methods

### Global island plant database

We extracted GSHHG 2.3.7 high-resolution L1 land polygons [25] (≥5 km², excluding continental land and one continental split component; 8,264 corrected units). We assigned vascular-plant occurrences from 103 coordinate-preserving GBIF block downloads (2-km query buffer; no year cutoff) to the original exact polygons and deduplicated records. The frozen roster contains 1,039,757 distinct island–accepted-species pairs across 4,505 islands and 115,328 names (electronic supplementary material, section S2 and data table D1 (anonymous block counts)).

We built the trait database specifically for the island-derived species universe. The 115,328 accepted vascular-plant names were filtered to 106,295 eligible angiosperm targets (128 initial acquisition shards), with the island–species roster retained for subsequent joins. Sources comprised structured trait datasets, floras and reproductive-biology literature. Initial acquisition proceeded from species- or synonym-direct High evidence to species-specific Medium web descriptions for unresolved tasks; targeted literature and source-table batches augmented both routes.

Structured tables were joined by accepted names; narrative descriptions were coded using trait-specific rules and LLM-assisted extraction. In the evidence-locked route, versioned prompts applied a fixed ontology to archived source text, yielding structured claims with the species, trait, state, source identifier, supporting quotation and confidence. Validation checked taxonomy, trait scope, allowed values, quotation and source identity. Original source lineages were deduplicated, conflicting evidence reconciled, and High prioritised over Medium. Model-only claims did not qualify as Direct without explicit species evidence (section S2).

Remaining gaps were addressed using genus-by-trait inference (Low), including validated rules and historical inference layers; no family-wide or global fallback was used. Missing or unresolved states were retained as missing. The integrated database resolves 222,688 of 318,885 species-axis cells (69.83%) across colour, structure and reproductive assurance: 55,887 High, 47,045 Medium (together 102,932 Direct), and 119,756 Low; 96,197 remain unresolved. We analysed All evidence and repeated key comparisons using Direct evidence (section S2; figure S2).

We joined classifiable species-level trait states back to the retained island roster by accepted name (many-to-one), and joined geographic covariates by island ID. Each species contributed once per island per trait; prevalence was the number of species in the focal state divided by the number classifiable into the two modelled states. The trait-prevalence analysis comprises 4,379 floras, with outcome-specific eligibility (figure 1). We linked independent GloPL experiments to site isolation and Direct species scores, and geometry-matched native bee richness to island traits.

The primary frame comprises recorded floras, including source-backed native and introduced records and records of unresolved origin (83.65%; section S2). It describes contemporary composition rather than native colonisation alone.

For the floristic-origin sensitivity, WCVP native distributions [26] were matched at TDWG level 3 by accepted name. This identifies regional-native-compatible floras rather than exact island nativity (section S3).

### Geographic isolation and covariates

Isolation was the minimum great-circle separation between island and continental coastlines, using consistent GSHHG 2.3.7 geometry (section S1).

Plant models used standardised log distance, log area and four climate principal components derived from WorldClim 2.1 (10 arc-minute, 1970–2000 [27]). We accounted for spatial dependence using spatial-block covariance (section S1).

We assessed recurrence across four predeclared geographic strata: northern mid-latitudes, northern high latitudes, tropics and southern extratropics.

For GloPL, isolation was calculated from study-site coordinates against the same continental coastline; sites located on continental land were assigned zero distance.

### Recurrent reproductive assurance across isolation gradients

We modelled seven trait prevalences separately within each of four regions: self-compatibility (SC versus SI), selfing mating system (predominantly or obligately selfing versus predominantly outcrossing), autonomous selfing (autonomous or delayed versus absent), plain colour (white or green/brown versus yellow/orange, red/pink or blue/purple), generalised form (open radial, brush or composite versus other classified forms), radial versus bilateral symmetry, and shallow/open versus deep tubes. Classification details and fitted outcomes are in section S3. Beta-binomial logit regression used focal-state counts and classifiable-species denominators to accommodate variable island sample sizes and overdispersion, with standardised log isolation, log area and climate PC1–4 as predictors. We required at least 50 islands per outcome. The primary analysis used All evidence and all recorded floras. Spatial-block sandwich standard errors used finite-cluster t (G−1) inference and pointwise 95% intervals. Tests are two-sided, nominal and retrospectively specified (section S3.2).

We repeated the models with WCVP-compatible flora and Direct-only evidence (section S3).

### Regional variation and reassembly of floral architecture

We quantified two non-overlapping species-level trait axes. Reproductive assurance (selfing_core) combines SC, predominantly or obligately selfing mating systems, and autonomous or delayed selfing, each with weight 1. Floral accessibility (generalized_accessible) combines generalised form (weight 1), actinomorphy (0.75) and shallow/open tubes (1). Floral attraction and architecture are excluded from the reproductive score; colour is analysed separately because it describes display rather than physical access. For each component, preferred states received +1, opposed states −1 (section S4).

For species i, the score was the weighted mean of its informative component states: Sᵢ = Σⱼ wⱼxᵢⱼ / Σⱼ wⱼ, where both sums include only informative components j, xᵢⱼ is the signed state and wⱼ its fixed weight. Mixed signatures spanning preferred and opposed states, unclassified states and missing values were excluded; at least two components were required. Thus each species score ranges from −1 to 1. Island scores are arithmetic means across unique scored species, with individual species contributing equally. For the pollen-limitation analysis, the same Direct species score is rescaled as (Sᵢ + 1)/2.

We fitted equal-island linear models of reproductive assurance against isolation, and accessibility against isolation conditional on reproductive assurance, log area and climate PC1–4. Plain-colour prevalence used a beta-binomial model with the same reproductive adjustment. Each regional fit required at least 50 islands. Spatial-block finite-cluster intervals and Benjamini–Hochberg FDR adjustment covered the eight region-by-response tests for accessibility and plain colour within each evidence scope. The accessibility model estimates the isolation association conditional on measured reproductive assurance.

We repeated the Direct-only analysis with all three reproductive components informative, and examined colour and architecture combinations separately (section S4). To compare northern and southern extratropical responses on a common distance scale, we conducted exploratory contrasts of shallow/open-tube log-odds slopes and reproductive-adjusted accessibility slopes using the expanded DB2.0 trait checkpoints v9, v11 and v12. We divided the regional coefficients and standard errors by their within-cohort distance standard deviations before contrasting northern midlatitude and northern high-latitude estimates against the southern extratropical estimate (section S4.6).

#### Paired floral architecture and mainland composition

An exploratory paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state Direct evidence. Each island required at least five species per depth class; equal-island regressions included raw log isolation, area, climate, carrier count and documented coverage, with Holm adjustment over eight regional contrast slots (section S4).

For additional context, we compared joint symmetry–depth prevalence with geographic and climatic GIFT [28] mainland floristic pools, decomposing prevalence into marginal products and covariance, including between- and within-genus components (section S4).

We assessed reproductive adjustment on identical island cohorts using whole-flora scores and morphology carriers with observed reproductive traits. Joint genus/geography reweighting, dispersal and life-form comparisons examined alternative assembly explanations [35,36,37] (section S4).

### Pollen limitation along isolation and trait gradients

#### Isolation and experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [20,21]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), we averaged repeated measurements within publication × coordinate × measurement-condition cells. Each publication received total weight one, divided across its cells. Weighted linear regression related pollen limitation to standardised log(1 + continental distance in km), with geographic-stratum intercepts and GloPL measurement-condition fixed effects (effect-size types 1 and 2, zero-reproduction constant addition, and supplementation level). Uncertainty was publication-cluster robust.

Additional models examined the positive-distance gradient, measurement definitions and sensitivity to individual publications (section S5). Positive-distance sites are not independently verified islands.

#### Trait scores and experimental pollen limitation

For the post-hoc trait–pollen-limitation comparison, we matched scored species to GloPL by exact normalised names (case and underscore/space normalisation).

The two predictors were the Direct-only species scores defined above, transformed from weighted concordance (−1 to 1) to soft membership (0 to 1). Higher values represent stronger reproductive assurance or greater morphological accessibility, respectively.

For each trait score, we fitted:

pollen limitation ~ trait score + standardised distance + geographic context + measurement conditions.

Publications again received equal total weight, with publication-cluster robust uncertainty and a two-sided t reference with the number of publications minus one degrees of freedom. Both scores require at least two informative components.

We also evaluated the supported individual reproductive and architecture traits separately; colour was excluded because its isolation association varied geographically.

### Native bee richness and floral architecture

We matched published native bee richness of Marshall et al. [29,30] to our floras using mutual polygon overlap ≥0.90 (225 matched units). We compared seven species-Direct single-state trait proportions in the northern-midlatitude and tropical cohorts using equal-island linear models. Predictors were log10(native bee richness + 1), log isolation, log area, four climate PCs and log10(coverage_adj + 0.01), the published coverage/effort covariate. Spatial-block CR1 standard errors used finite-cluster t references. Holm adjustment covered the 14 region-by-trait tests and a separate eight-test family conditioning on SC. This exploratory comparison identified shallow/open tubes as the focal association. For this endpoint, we compared the isolation–richness and marginal versus richness-adjusted isolation–depth slopes on matched cohorts (88 northern islands in 25 blocks; 115 tropical islands in 45 blocks), standardising distance within cohort.

Additional analyses examined taxonomy, sampling effort, regional contrasts and alternative pollinator measures (section S6).

## Results

### Reproductive assurance recurs across all four regions

Self-compatibility increased with isolation in all four regions (figure 2; nominal p = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Predicted prevalence increased by 2.7–7.3 percentage points across each region’s central 90% distance support. Selfing mating systems increased in the first three regions and autonomous selfing in northern high latitudes and the tropics; reproductive-assurance scores increased in all four regions (electronic supplementary material, figure S6). In contrast, individual floral associations varied: shallow/open tubes increased in northern high latitudes but decreased in southern extratropics in the binary trait models (figure S4; data table D2).

The four positive self-compatibility associations persisted in WCVP-compatible floras; other trait associations were more sensitive to evidence scope and the classifiable-species denominator (section S3).

Among the same documented species in northern midlatitude floras and candidate mainland pools, realised selfing showed a more positive island–mainland contrast than self-compatibility (+6.98 percentage points, 95% block interval 4.83–9.03; 606 islands; electronic supplementary material, table S3).

### Floral accessibility and tube depth vary across geographic regions

The accessibility–isolation association was positive after conditioning on reproductive assurance in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913; figure 3). Northern midlatitude and southern extratropical slopes were also positive. Restriction to all three directly documented reproductive components retained adjusted support in northern high latitudes and the tropics (q = 0.0376 for each; section S4).

Individual traits reveal a clearer North–South contrast than the composite: among species classifiable as shallow/open or deep, isolated northern high-latitude floras contain proportionally more shallow/open flowers, whereas southern extratropical floras contain proportionally fewer. In the expanded DB2.0 v9 All-evidence checkpoint, raw log-isolation slopes for shallow/open-tube prevalence were more positive in northern midlatitudes and northern high latitudes than in the southern extratropics (differences in log-odds slopes: 0.090 and 0.229; Holm p = 0.0023 and 0.0076). The contrasts were identical in v11 and remained positive but less precise in v12. The Direct-plus-source comparisons and the composite-accessibility contrasts are shown in figure S13 (section S4.6). Colour responses also varied geographically (figure S6).

#### Opposing symmetry responses reorganise tropical floral architecture

The regional accessibility pattern conceals striking differences among floral architectures. Among 257 tropical islands, predicted radial prevalence increased from 59.8% to 74.9% among deep flowers but declined from 88.6% to 82.7% among shallow/open flowers across the central 90% isolation range. The difference in their slopes was 0.02762 (95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221; figure 4a,b).

This reassembly persisted after adjustment for whole-flora reproductive scores and after separate adjustment for self-compatibility or autonomous selfing among matched morphology carriers (figure 4c; the much smaller High-only cohort did not reproduce the contrast, section S4).

Relative to candidate mainland pools, 666 tropical floras contained 10.99 percentage points more radial–deep flowers (block interval 8.96–13.31) and 1.37 points fewer bilateral–deep flowers. The radial–deep covariance difference was predominantly between genera, suggesting that taxonomic representation contributes to floral reassembly (electronic supplementary material, figure S9; table S9).

### Pollen limitation increases with isolation and declines with trait scores

#### Contemporary pollen limitation along isolation gradients

Across 2,969 pollen-addition records, pollen limitation increased with isolation (β = 0.09191, SE = 0.03806, p = 0.01594; figure 5a). The association persisted within positive-distance sites (252 sites; β = 0.22031, p = 0.02459, with distance restandardised within this subset; section S5).

#### Reproductive and floral traits associated with lower pollen limitation

Both Direct trait scores were associated with lower contemporary pollen limitation (figure 5b,c): reproductive assurance (455 species, 409 publications; β = −0.29830, SE = 0.10352, p = 0.00417) and floral accessibility (143 species, 143 publications; β = −0.29566, SE = 0.12896, p = 0.02334).

Autonomous or delayed selfing, radial symmetry and generalised form were also associated with lower pollen limitation; compatibility alone was imprecise (electronic supplementary material, figure S11; section S5).

### Fewer native bee species correspond to more shallow/open flowers in northern midlatitudes

Native bee richness declined with isolation in both matched cohorts, consistent with the published gradient [29] (electronic supplementary material, figure S12A).

At comparable isolation and other covariates, northern islands with fewer native bee species had more shallow/open flowers (β = −0.047819, 95% CI −0.077665 to −0.017972; Holm p = 0.041489). The association persisted after self-compatibility adjustment (β = −0.044626, 95% CI −0.075243 to −0.014009; Holm p = 0.048682; figure 6). The corresponding tropical association and regional contrast were unsupported. In the northern cohort, isolation alone had a near-zero depth association (p = 0.911; electronic supplementary material, figure S12C). The expanded DB2.0 v9 and v11 Direct-plus-source estimates were similar, but the association weakened following the v12 morphology extension (section S6.4).

Genus-reference composition accounted for most of the northern richness–depth association (electronic supplementary material, figure S12D; section S6).

## Discussion

### Shared reproductive assurance and geographically divergent floral architecture

Island floras share a recurrent reproductive response but differ in how their flowers are configured. Self-compatibility increased with isolation across all four regions, yet tube-depth responses diverged between northern and southern extratropical floras. Floral accessibility also increased in northern high latitudes and the tropics after reproductive adjustment, and tropical floral configurations reorganised across the gradient. Both trait dimensions corresponded to lower pollen limitation, while native bee richness was associated with floral openness in northern midlatitudes. These findings extend the idea of a single island syndrome to a shared reproductive constraint expressed through geographically distinct floral assemblages.

### Reproductive assurance as a geographically recurrent response

Self-compatibility was the most geographically recurrent reproductive association. Grossenbacher et al. [8] found self-compatible taxa overrepresented on islands but detected no near–far difference; broader cross-family analyses identified moderate colonisation advantages for self-compatible and autofertile species [9]. Zell et al. [10] linked island occurrence to breeding system and arrival opportunity. Across continuous isolation gradients, our estimates increased by 2.7–7.3 percentage points in every region, including the tropics and southern extratropics, and remained positive in WCVP-compatible floras. This recurrence complements Delavaux et al. [11], who identified mutualist dependence as an important filter contributing to the reduced latitudinal diversity gradient on oceanic islands. Whereas their study addressed the depletion of mutualist-associated species, ours identifies a reproductive trait associated with the composition of increasingly isolated floras. The convergence in self-compatibility is consistent with Baker's law even where mainland diversity and potential mutualist assemblages differ. Autonomous selfing, however, increased most clearly in northern high latitudes and the tropics; compatibility is a capacity, not necessarily visitor-independent pollen transfer (table S3).

### Northern and southern floral architecture, and tropical trait reassembly

Floral architecture shows a different geographic pattern from reproductive assurance. Trethowan et al. [31] found that flower openness increased with isolation in Malesian floras, and Zell et al. [10] showed that floral symmetry and breeding system jointly relate to island occurrence. Here accessibility increased in northern high latitudes and the tropics beyond measured reproductive assurance. The tube-depth comparison identifies a particularly informative difference: northern high-latitude floras become richer in shallow/open flowers, while southern extratropical floras become poorer in them. Northern midlatitude slopes also exceeded southern slopes in the expanded trait checkpoints, although their own distance association was weak. Meanwhile, the southern extratropics showed increasing plain-colour prevalence. The positive composite accessibility slopes across regions thus conceal differences in the floral components that contribute to accessibility. The binary depth pattern depends on the denominator: including intermediate tubes weakens the northern shallow/open increase (section S3.4). The southern depth association weakened under the WCVP restriction, and the latest evidence expansion reduced contrast precision (figure S13). Contrasting geographic source pools and the ecological opportunities they contain could explain why a shared reproductive response does not imply the same flower architecture.

In tropical floras, radial symmetry becomes more frequent among deep flowers but less frequent among shallow/open flowers. Previous Pacific island–mainland studies demonstrated context-dependent changes in floral size [12,13]; our assemblage-level results extend this perspective to joint traits governing floral access and visitor positioning [31,32,33]. The tropical enrichment of radial–deep flowers relative to candidate mainland pools, and the predominantly between-genus covariance contribution, link floral reassembly to island disharmony: König et al. [4] showed that higher taxa are unevenly represented relative to mainland source pools. Differences in lineage representation can therefore reshape the combinations of floral traits found on islands, without requiring uniform simplification within lineages. This perspective connects trait coordination [14] to functional island biogeography [34]; dispersal and life-form contrasts supply additional assembly context [35,36,37]. The depth-specific contrast is well resolved in the tropical cohort; paired-carrier coverage limits comparable inference at northern high latitudes and in the southern extratropics (section S4).

### Pollen limitation links recurrent assurance and floral accessibility

Despite their different geographic patterns, both trait dimensions corresponded to lower pollen limitation in GloPL experiments. Prior work connected pollen limitation to pollinator dependence, plant traits and land use [22,23]; here the same functional scores used in the floristic analyses relate to lower limitation, alongside a positive continental-coast distance gradient distinct from species' range position [24]. Autonomous selfing, radial symmetry and generalised form each show negative associations. Reduced reliance on external pollen transfer and easier structural access to visitors may thus both matter for reproduction in isolated floras. This provides a functional link between the establishment perspective of Baker's law and floral ecology, rather than treating floral form solely as a correlate of selfing. The experimental comparisons describe average limitation in separate scored cohorts, not regional differences in buffering against isolation (tables S14–S16).

### Pollinator-community context of regional floral structure

Equally isolated islands need not offer equivalent opportunities for animal-mediated pollination. Marshall et al. [29,30] documented global bee-richness gradients; here native bee richness declined with isolation in both northern midlatitude and tropical cohorts, yet shallow/open flowers were more frequent on bee-poor islands only in the supported northern comparison at comparable isolation and self-compatibility. The corresponding tropical slope and region contrast were unsupported. Oceanic island networks show fewer interactions and greater plant niche overlap [38], and loss of long-tongued pollinators can shift visitation niches [39] without guaranteeing equivalent pollination function [40]. Global network analyses likewise identify nonlinear, hemispherically asymmetric and taxon-dependent geographic patterns of specialisation, with climate often more informative than latitude alone [41]. These findings motivate interpreting northern, southern and tropical floras in terms of their regional pollinator and plant pools. The northern bee–depth association connects one of the geographically contrasting traits to the contemporary pollinator environment. Our northern genus-reference decomposition further indicates that compositional differences matter. Regional differences in functional visitor composition and morphological matching are plausible ecological contributors to the floral patterns, to be resolved by local interaction and pollen-delivery studies.

### Scope and outlook

These patterns describe contemporary recorded floras, integrating colonisation, lineage sorting and potentially local evolution. Uneven GBIF recording [42,43], 69.83% trait-axis coverage in the reference database and unresolved origin for 83.65% of occurrence pairs delimit inference; WCVP and evidence-grade comparisons address these sources of variation (sections S2–S4). The exploratory North–South comparisons concern specific geographic strata and tube depth, not a pure hemispheric effect or a composite-accessibility interaction. Direct measurements of pollen receipt and reproductive success would clarify how regional plant and visitor pools generate the observed trait combinations.

## Conclusion

Island isolation is associated with a recurrent increase in self-compatibility, but floral architecture follows geographically distinct trajectories. Shallow/open floral prevalence responds differently in northern and southern extratropical floras, while tropical floras reorganise symmetry and tube depth. Both reproductive assurance and accessibility correspond to lower experimental pollen limitation, and native bee richness provides ecological context for floral openness in northern midlatitudes. Together, the results connect island mutualism filtering and floristic disharmony: shared reproductive pressures coexist with different floral configurations.

## References

1. Carlquist S 1974 Island biology. New York, NY: Columbia University Press. (doi:10.5962/bhl.title.63768).

2. Barrett SCH 1996 The reproductive biology and genetics of island plants. Phil. Trans. R. Soc. Lond. B, 351, 725–733. (doi:10.1098/rstb.1996.0067).

3. Ciarle R, Burns KC 2025 The island syndrome in plants on New Zealand’s outlying islands: a review. N. Z. J. Bot., 63, 2300–2324. (doi:10.1080/0028825X.2024.2377418).

4. König C, Weigelt P, Taylor A, Stein A, Dawson W, Essl F, Pergl J, Pyšek P, van Kleunen M, Winter M et al. 2021 Source pools and disharmony of the world’s island floras. Ecography, 44, 44–55. (doi:10.1111/ecog.05174).

5. Baker HG 1955 Self-compatibility and establishment after ‘long-distance’ dispersal. Evolution, 9, 347–349. (doi:10.1111/j.1558-5646.1955.tb01544.x).

6. Cheptou PO 2012 Clarifying Baker's Law. Ann. Bot., 109, 633–641. (doi:10.1093/aob/mcr127).

7. Pannell JR, Auld JR, Brandvain Y, Burd M, Busch JW, Cheptou PO, Conner JK, Goldberg EE, Grant AG, Grossenbacher DL et al. 2015 The scope of Baker's law. New Phytol., 208, 656–667. (doi:10.1111/nph.13539).

8. Grossenbacher DL, Brandvain Y, Auld JR, Burd M, Cheptou PO, Conner JK, Grant AG, Hovick SM, Pannell JR, Pauw A et al. 2017 Self-compatibility is over-represented on islands. New Phytol., 215, 469–478. (doi:10.1111/nph.14534).

9. Razanajatovo M, van Kleunen M, Kreft H, Dawson W, Essl F, Pergl J, Pyšek P, Winter M, Weigelt P 2019 Autofertility and self-compatibility moderately benefit island colonization of plants. Glob. Ecol. Biogeogr., 28, 341–352. (doi:10.1111/geb.12854).

10. Zell AN, Miranda CH, Grady EL, Grossenbacher DL, Igić B 2025 Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. New Phytol., 245, 420–432. (doi:10.1111/nph.20234).

11. Delavaux CS, Crowther TW, Bever JD, Weigelt P, Gora EM 2024 Mutualisms weaken the latitudinal diversity gradient among oceanic islands. Nature, 627, 335–339. (doi:10.1038/s41586-024-07110-y).

12. Hetherington-Rauth MC, Johnson MTJ 2020 Floral trait evolution of angiosperms on Pacific islands. Am. Nat., 196, 87–100. (doi:10.1086/709018).

13. Ciarle R, Burns KC, Mologni F 2025 Flower size evolution in the Southwest Pacific. Ann. Bot., 136, 287–296. (doi:10.1093/aob/mcaf005).

14. Zhang C, Zhang Q, Sun X, Wang R, Wang H, Zheng P 2026 Biogeographical variation of angiosperm taxonomic traits exhibits a globally consistent structure. Nat. Plants, 12, 1707–1724. (doi:10.1038/s41477-026-02358-w).

15. Sicard A, Lenhard M 2011 The selfing syndrome: a model for studying the genetic and evolutionary basis of morphological adaptation in plants. Ann. Bot., 107, 1433–1443. (doi:10.1093/aob/mcr023).

16. Fenster CB, Armbruster WS, Wilson P, Dudash MR, Thomson JD 2004 Pollination syndromes and floral specialization. Annu. Rev. Ecol. Evol. Syst., 35, 375–403. (doi:10.1146/annurev.ecolsys.34.011802.132347).

17. Rosas-Guerrero V, Aguilar R, Martén-Rodríguez S, Ashworth L, Lopezaraiza-Mikel M, Bastida JM, Quesada M 2014 A quantitative review of pollination syndromes: do floral traits predict effective pollinators? Ecol. Lett., 17, 388–400. (doi:10.1111/ele.12224).

18. Knight TM, Steets JA, Vamosi JC, Mazer SJ, Burd M, Campbell DR, Dudash MR, Johnston MO, Mitchell RJ, Ashman TL 2005 Pollen limitation of plant reproduction: pattern and process. Annu. Rev. Ecol. Evol. Syst., 36, 467–497. (doi:10.1146/annurev.ecolsys.36.102403.115320).

19. Harder LD, Aizen MA 2010 Floral adaptation and diversification under pollen limitation. Philos. Trans. R. Soc. B, 365, 529–543. (doi:10.1098/rstb.2009.0226).

20. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 Data from: GloPL, a global data base on pollen limitation of plant reproduction. Dryad Digital Repository. (doi:10.5061/dryad.dt437).

21. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 GloPL, a global data base on pollen limitation of plant reproduction. Sci. Data, 5, 180249. (doi:10.1038/sdata.2018.249).

22. Burns JH, Bennett JM, Li J, Xia J, Arceo-Gómez G, Burd M, Burkle LA, Durka W, Ellis AG, Freitas L et al. 2019 Plant traits moderate pollen limitation of introduced and native plants: a phylogenetic meta-analysis of global scale. New Phytol., 223, 2063–2075. (doi:10.1111/nph.15935).

23. Bennett JM, Steets JA, Burns JH, Burkle LA, Vamosi JC, Wolowski M, Arceo-Gómez G, Burd M, Durka W, Ellis AG et al. 2020 Land use and pollinator dependency drives global patterns of pollen limitation in the Anthropocene. Nat. Commun., 11, 3999. (doi:10.1038/s41467-020-17751-y).

24. Dawson-Glass E, Hargreaves AL 2022 Does pollen limitation limit plant ranges? Evidence and implications. Philos. Trans. R. Soc. B, 377, 20210014. (doi:10.1098/rstb.2021.0014).

25. Wessel P, Smith WHF. 1996 A global, self-consistent, hierarchical, high-resolution shoreline database. J. Geophys. Res. Solid Earth 101, 8741–8743. (doi:10.1029/96JB00104).

26. Govaerts R, Nic Lughadha E, Black N, Turner R, Paton A 2021 The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity. Sci. Data, 8, 215. (doi:10.1038/s41597-021-00997-6).

27. Fick SE, Hijmans RJ. 2017 WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. Int. J. Climatol. 37, 4302–4315. (doi:10.1002/joc.5086).

28. Weigelt P, König C, Kreft H 2020 GIFT – A Global Inventory of Floras and Traits for macroecology and biogeography. J. Biogeogr., 47, 16–43. (doi:10.1111/jbi.13623).

29. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Global patterns and drivers of bee richness and endemism on islands. Nature. (doi:10.1038/s41586-026-11325-6). Published 18 November 2026.

30. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Data and code from: Global Patterns and Drivers of Bee Richness and Endemism on Islands. Zenodo. (doi:10.5281/zenodo.23222636).

31. Trethowan LA, Jennings L, Bramley G, Briggs M, Clark R, Dawson S, Fontaine M, Heatubun C, Lewis G, Lucas E et al. 2024 Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. J. Biogeogr., 51, 1659–1669. (doi:10.1111/jbi.14751).

32. Keasar T, Bodner L 2025 Do flowers with specialized morphologies produce more nectar and pollen? Am. J. Bot., 112, e70125. (doi:10.1002/ajb2.70125).

33. Jirgal N, Ohashi K 2023 Effects of floral symmetry and orientation on the consistency of pollinator entry angle. Sci. Nat., 110, 19. (doi:10.1007/s00114-023-01845-w).

34. Schrader J, Wright IJ, Kreft H, Westoby M 2021 A roadmap to plant functional island biogeography. Biol. Rev., 96, 2851–2870. (doi:10.1111/brv.12782).

35. Jin L, Li M, Wang ZH, Sauquet H, Onstein RE, de Frens D, Clarke JT, Yan HF, Ge XJ. 2026 Evolutionary history and the global distribution of seed dispersal modes in angiosperms. New Phytol., 250, 1217–1230. (doi:10.1111/nph.70967).

36. Poppenwimer T, Mayrose I, DeMalach N. 2023 Revising the global biogeography of annual and perennial plants. Nature, 624, 109–114. (doi:10.1038/s41586-023-06644-x).

37. Poppenwimer T. 2022 LifeForm Trait Database. Version 1. figshare. (doi:10.6084/m9.figshare.20764777.v1).

38. Traveset A, Tur C, Trøjelsgaard K, Heleno R, Castro-Urgal R, Olesen JM 2016 Global patterns of mainland and insular pollination networks. Glob. Ecol. Biogeogr., 25, 880–890. (doi:10.1111/geb.12362).

39. Hiraiwa MK, Ushimaru A 2017 Low functional diversity promotes niche changes in natural island pollinator communities. Proc. R. Soc. B, 284, 20162218. (doi:10.1098/rspb.2016.2218).

40. Hiraiwa MK, Ushimaru A 2024 Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. Funct. Ecol., 38, 1296–1308. (doi:10.1111/1365-2435.14527).

41. Sakhalkar SP, Blüthgen N, Burkle LA, CaraDonna P, Dalsgaard B, Dormann CF, Kaiser-Bunbury CN, Knight TM, Ollerton J, Resasco J et al. 2026 Global patterns in plant–pollinator specialization. Nat. Ecol. Evol., 10, 1886–1899. (doi:10.1038/s41559-026-03170-7).

42. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. Ecol. Lett., 19, 992–1006. (doi:10.1111/ele.12624).

43. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. New Phytol., 217, 939–955. (doi:10.1111/nph.14855).

## Data and code availability

Original sources and GBIF download identifiers are documented in section S1. The rights-filtered derivative contains 46,274 of 222,688 resolved trait cells. The companion archive includes aggregate model results, figure inputs and rendering code; the open derivative alone cannot refit all models. Source-specific access arrangements and versioned reconstruction code remain to be finalised before submission (section S7).

## Generative AI disclosure (draft for author review)

Generative AI assisted source-text trait extraction, development and review of analysis and figure-generation code, and drafting and substantive editing of the manuscript. The trait extraction and verification workflow is described in Methods and section S2. Final author verification, revision and disclosure of the specific tools and necessary records remain pending.

## Figure 1. Global floras, trait evidence and analytical framework

(a) Recorded island floras. (b) GloPL pollen-addition experiments (252 positive-distance sites; not an island-only sample). (c) Island-derived plant names guide trait extraction; the resulting database is joined to the island roster. Island trait prevalences quantify reproductive assurance across isolation gradients (figure 2); composite scores and joint morphology quantify floral accessibility and reassembly (figures 3–4). Pollen-addition experiments link site isolation and Direct species scores to pollen limitation (figure 5). Matched native bee richness and island trait proportions connect the pollinator community to floral architecture (figure 6). High and Medium form the Direct scope; Low denotes genus inference. Arrows show data joins and processing. See electronic supplementary material, figure S2 for evidence acquisition.

## Figure 2. A recurring increase in self-compatibility across all four regions

Circles show unadjusted equal-island bin means of self-compatible-species prevalence; curves are regional beta-binomial predictions at mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Regional nominal two-sided P values are shown. Full trait models and sensitivities: electronic supplementary material, figure S4, data table D2.

## Figure 3. Regional variation in assurance-adjusted floral accessibility

Accessibility score (−1 to 1; higher values denote more accessible floral traits). Circles show unadjusted equal-island bin means; curves are predictions conditional on reproductive assurance and mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Panel counts refer to accessibility masks. FDR q values use the original eight-test BH family. Separate reproductive-assurance models: electronic supplementary material, figure S6 and table S4. The expanded-database North–South comparisons of tube depth and adjusted accessibility are shown in supplementary figure S13.

## Figure 4. Opposing symmetry responses reorganise tropical floral architecture

(a) Radial prevalence among deep and shallow/open flowers on the same 257 tropical islands (718 species). (b) Paired within-island difference. Circles show equal-island bin means; curves hold covariates at means over central 90% distance support. (c) Paired slopes before and after separate adjustment for carrier self-compatibility (188 islands) and autonomous selfing (106 islands), per tenfold increase in (1 + distance). Each comparison uses identical islands and other covariates. Ribbons and intervals: pointwise 95% spatial-cluster intervals. Evidence and reweighting sensitivities: electronic supplementary material, figure S8 and tables S7–S10.

## Figure 5. Pollen limitation increases with isolation and is lower at higher reproductive assurance and accessibility scores

(a) Pollen limitation (exp of mean log pollen-addition response), 1,408 cells from 919 publications. Circles are publication-weighted nuisance-adjusted means at zero distance and four positive-distance quartiles. (b,c) Direct reproductive-assurance and accessibility scores (0–1), respectively, with nuisance-adjusted observed bin means; numbers indicate measurement cells, not species. Curves hold covariates at weighted means; (b,c) span central 90% score support. Ribbons are pointwise 95% publication-cluster intervals; P values use the finite-publication t reference. The two scores use separate species cohorts; see electronic supplementary material, tables S12–S15.

## Figure 6. Floral openness and native bee richness across matched regions

Shallow/open floral prevalence in northern midlatitude and tropical matched cohorts (88 and 115 islands), with and without self-compatibility (SC) adjustment. Circles are unadjusted equal-island bin means; curves hold isolation and other covariates at means over central 90% richness support. Ribbons show pointwise 95% spatial-cluster intervals for SC-adjusted predictions; dashed curves omit SC adjustment. Richness uses a log10(richness + 1) axis; Holm P values refer to SC-adjusted models. Richness gradients, both sets of intervals and regional contrasts: electronic supplementary material, figure S12 and section S6.

