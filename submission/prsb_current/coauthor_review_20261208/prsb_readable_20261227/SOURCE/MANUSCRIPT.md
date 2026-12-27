# Reproductive assurance and floral accessibility as distinct responses to island isolation

## Abstract

How do plants reproduce on isolated islands? Reproductive assurance reduces dependence on pollinators, whereas accessible flowers may facilitate animal-mediated pollen transfer. We combined trait data for 106,295 angiosperm species with 4,379 recorded island floras. Across four regions, predicted prevalence of self-compatible species increased by 2.7–7.3 percentage points along isolation gradients. Floral accessibility increased in northern high latitudes and the tropics even after accounting for reproductive assurance. In tropical floras, predicted radial prevalence increased from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers; this contrast persisted after reproductive adjustment. Across 2,969 pollen-addition records, pollen limitation increased with isolation, whereas higher reproductive-assurance (β = −0.298, p = 0.004) and accessibility (β = −0.296, p = 0.023) scores were each associated with lower limitation. Northern midlatitude islands with fewer native bee species had more shallow/open flowers at comparable isolation and self-compatibility. Island floras thus point to two complementary reproductive routes: reduced dependence on pollinators and greater access for animal visitors.

Keywords: breeding systems, floral architecture, island biogeography, pollen limitation, reproductive assurance, self-compatibility

## Introduction

How do plants reproduce when compatible mates and pollinators are scarce? Islands offer a natural setting in which to examine this question. Classic descriptions of island plants combine self-compatibility with inconspicuous, unspecialised flowers [1,2,3]. These traits need not, however, have the same reproductive function. Self-fertilisation can reduce reliance on pollen transfer between plants, while open floral architecture may facilitate pollen transfer by animal visitors. Island floras also reflect the composition of their geographic source pools and ecological filtering [4]. We ask how these reproductive and floral traits vary with isolation, and how they relate to pollen limitation and the pollinator environment.

Baker's law predicts that the capacity for uniparental reproduction facilitates establishment after long-distance dispersal [5,6,7]. Self-compatibility and autofertility are overrepresented on islands, yet previous comparisons found no near–far difference in self-compatibility [8,9]. Breeding system, lifespan, symmetry and arrival opportunity also influence island occurrence [10], and mutualisms shape insular plant diversity [11]. Whether reproductive assurance increases continuously with isolation across different regions remains an open question. We distinguish self-compatibility (the capacity for self-fertilisation), realised mating system and autonomous selfing (pollen transfer without visitors) to test this prediction.

Floral architecture determines how animal visitors can approach rewards and reproductive organs. A flower with accessible organs may benefit from outcross pollen even if it can self-fertilise. Island–mainland comparisons show that flower size does not change uniformly [12,13], and trait combinations vary geographically [14]. The selfing syndrome links reduced floral investment to self-fertilisation [15], whereas pollination syndromes link suites of floral traits to animal visitors [16,17]. The association between self-compatibility and radial symmetry in island occurrence [10] therefore raises a question: does floral accessibility vary with isolation beyond its association with reproductive assurance? We test this across regions and examine how floral symmetry and tube depth change together.

For either trait dimension to be relevant to reproduction, it should correspond to the reproductive constraint it could alleviate. Pollen-addition experiments quantify the gain from supplemental pollen, integrating limitations in pollen quantity and quality [18,19]. Global analyses of GloPL [20,21] have related pollen limitation to plant traits, pollinator dependence and land use [22,23]. We ask whether pollen limitation increases with distance from continental coastlines, a geographic dimension distinct from position within a species’ range [24], and whether the same trait scores used to characterise island floras are associated with lower experimental pollen limitation.

Finally, geographic separation does not uniquely determine which pollinators occur on an island. At comparable isolation, islands can differ in native bee richness. We ask whether islands with fewer native bee species have more shallow/open flowers. Together, these four questions connect the reproductive and floral composition of island floras with experimental pollen limitation and the animal community (figure 1).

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

### Reproductive assurance across isolation gradients

We modelled seven trait prevalences separately within each of four regions: self-compatibility (SC versus SI), selfing mating system (predominantly or obligately selfing versus predominantly outcrossing), autonomous selfing (autonomous or delayed versus absent), plain colour (white or green/brown versus yellow/orange, red/pink or blue/purple), generalised form (open radial, brush or composite versus other classified forms), radial versus bilateral symmetry, and shallow/open versus deep tubes. Classification details and fitted outcomes are in section S3. Beta-binomial logit regression used focal-state counts and classifiable-species denominators to accommodate variable island sample sizes and overdispersion, with standardised log isolation, log area and climate PC1–4 as predictors. We required at least 50 islands per outcome. The primary analysis used All evidence and all recorded floras. Spatial-block sandwich standard errors used finite-cluster t (G−1) inference and pointwise 95% intervals. Tests are two-sided, nominal and retrospectively specified (section S3.2).

We repeated the models with WCVP-compatible flora and Direct-only evidence (section S3).

### Floral accessibility and architecture beyond reproductive assurance

We quantified two non-overlapping species-level trait axes. Reproductive assurance (selfing_core) combines SC, predominantly or obligately selfing mating systems, and autonomous or delayed selfing, each with weight 1. Floral accessibility (generalized_accessible) combines generalised form (weight 1), actinomorphy (0.75) and shallow/open tubes (1). Floral attraction and architecture are excluded from the reproductive score; colour is analysed separately because it describes display rather than physical access. For each component, preferred states received +1, opposed states −1 (section S4).

For species i, the score was the weighted mean of its informative component states: Sᵢ = Σⱼ wⱼxᵢⱼ / Σⱼ wⱼ, where both sums include only informative components j, xᵢⱼ is the signed state and wⱼ its fixed weight. Mixed signatures spanning preferred and opposed states, unclassified states and missing values were excluded; at least two components were required. Thus each species score ranges from −1 to 1. Island scores are arithmetic means across unique scored species, with individual species contributing equally. For the pollen-limitation analysis, the same Direct species score is rescaled as (Sᵢ + 1)/2.

We fitted equal-island linear models of reproductive assurance against isolation, and accessibility against isolation conditional on reproductive assurance, log area and climate PC1–4. Plain-colour prevalence used a beta-binomial model with the same reproductive adjustment. Each regional fit required at least 50 islands. Spatial-block finite-cluster intervals were used, and Benjamini–Hochberg FDR adjustment covered the eight region-by-response tests for accessibility and plain colour within each evidence scope. These conditional models separate the measured trait associations rather than estimate a causal mediation pathway.

We repeated the Direct-only analysis with all three reproductive components informative, and examined colour and architecture combinations separately (section S4).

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

### Self-compatibility increases across all four regions

Self-compatibility increased with isolation in all four regions (figure 2; nominal p = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Across each region’s central 90% distance support, predicted prevalence increased by 2.7–7.3 percentage points. Selfing mating systems increased in the first three regions, and autonomous selfing increased in northern high latitudes and the tropics. Floral associations were more variable: shallow/open tubes increased in northern high latitudes but decreased in southern extratropics in the binary trait models (electronic supplementary material, figure S4; data table D2).

The four positive self-compatibility associations persisted in WCVP-compatible floras; other trait associations were more sensitive to evidence scope and the classifiable-species denominator (section S3).

Among the same documented species in northern midlatitude floras and candidate mainland pools, realised selfing showed a more positive island–mainland contrast than self-compatibility (+6.98 percentage points, 95% block interval 4.83–9.03; 606 islands; electronic supplementary material, table S3).

### Floral accessibility increases beyond reproductive assurance in two regions

After accounting for reproductive assurance, accessibility increased with isolation in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913; figure 3). Point estimates were also positive in northern midlatitudes and southern extratropics, but neither reached the adjusted significance threshold. Tropical Direct-only support depended on the reproductive-score definition: the ordinary Direct sensitivity had q = 0.1267, whereas restricting reproductive scores to all three directly documented components retained adjusted support in both northern high latitudes and the tropics (q = 0.0376 for each; section S4).

Reproductive-assurance scores increased with isolation in all four regions, whereas colour responses varied geographically (electronic supplementary material, figure S6; section S4).

#### Depth-dependent floral reassembly in the tropics

In tropical floras, access-related traits changed in opposite directions. Among 257 islands, predicted radial prevalence rose from 59.8% to 74.9% among deep flowers but fell from 88.6% to 82.7% among shallow/open flowers across the central 90% isolation range. The difference in their slopes was 0.02762 (95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221; figure 4a,b).

The contrast persisted after whole-flora reproductive adjustment and after separate adjustment for self-compatibility or autonomous selfing among matched morphology carriers (figure 4c). It was not reproduced in the much smaller High-only cohort (section S4).

Relative to candidate mainland pools, 666 tropical floras contained 10.99 percentage points more radial–deep flowers (block interval 8.96–13.31) and 1.37 points fewer bilateral–deep flowers. The radial–deep covariance difference was predominantly between genera, suggesting that taxonomic representation contributes to floral reassembly (electronic supplementary material, figure S9; table S9).

### Pollen limitation increases with isolation and declines with trait scores

#### Contemporary pollen limitation along isolation gradients

Across 2,969 pollen-addition records, pollen limitation increased with isolation (β = 0.09191, SE = 0.03806, p = 0.01594; figure 5a). The association persisted within positive-distance sites (252 sites; β = 0.22031, p = 0.02459, with distance restandardised within this subset; section S5).

#### Reproductive and floral traits associated with lower pollen limitation

Both Direct trait scores were associated with lower contemporary pollen limitation (figure 5b,c): reproductive assurance (455 species, 409 publications; β = −0.29830, SE = 0.10352, p = 0.00417) and floral accessibility (143 species, 143 publications; β = −0.29566, SE = 0.12896, p = 0.02334).

Autonomous or delayed selfing, radial symmetry and generalised form were also associated with lower pollen limitation; compatibility alone was imprecise (electronic supplementary material, figure S11; section S5).

### Fewer native bee species correspond to more shallow/open flowers in northern midlatitudes

Native bee richness declined with isolation in both matched cohorts, consistent with the published gradient [29] (electronic supplementary material, figure S12A).

At comparable isolation and other covariates, northern islands with fewer native bee species had more shallow/open flowers (β = −0.047819, 95% CI −0.077665 to −0.017972; Holm p = 0.041489). The association persisted after self-compatibility adjustment (β = −0.044626, 95% CI −0.075243 to −0.014009; Holm p = 0.048682; figure 6). The corresponding tropical association and regional contrast were unsupported. In the northern cohort, isolation alone had a near-zero depth association (p = 0.911; electronic supplementary material, figure S12C).

Genus-reference composition accounted for most of the northern richness–depth association (electronic supplementary material, figure S12D; section S6).

## Discussion

### Reproductive assurance and floral accessibility as complementary responses

The familiar association between island isolation and reproductive assurance captures only one aspect of island reproduction. Self-compatibility increases across regions, yet the structural accessibility of flowers can vary with isolation beyond measured reproductive assurance. The two trait dimensions also correspond to lower pollen limitation in experimental data, while native bee richness adds an ecological perspective on flower architecture. The distinction matters because reducing the need for pollen transfer by animals and facilitating access for animal visitors are different ways in which the composition of an island flora may relate to reproductive constraints. The two are not mutually exclusive.

### Baker’s law along continuous isolation gradients

Self-compatibility was the most geographically recurrent reproductive association. Grossenbacher et al. [8] found self-compatible taxa to be overrepresented on islands but detected no near–far difference; broader cross-family analyses identified a moderate colonisation advantage for self-compatible and autofertile species [9]. Zell et al. [10] linked island occurrence to breeding system and arrival opportunity. By examining the composition of floras along continuous gradients, our analysis extends these island–mainland and species-occurrence comparisons: modelled self-compatibility increased by 2.7–7.3 percentage points across regional distance ranges. The positive associations also recur in WCVP-compatible floras. Compatibility, realised mating and autonomous pollen transfer are not interchangeable, as the stronger mainland-relative contrast for realised selfing in northern matched carriers illustrates (electronic supplementary material, table S3). Baker’s law thus provides a useful basis for understanding contemporary floristic gradients, while the reproductive traits themselves distinguish capacity for self-fertilisation from pollinator-independent pollen transfer.

### Floral architecture changes beyond reproductive assurance

Open flowers need not be a by-product of selfing. Trethowan et al. [31] documented greater openness with isolation in Malesian floras, while Zell et al. [10] showed that radial symmetry and breeding system interact in island occurrence. Our analysis separates structural accessibility from three reproductive components and finds an isolation association in northern high latitudes and the tropics after conditioning on their composite score. The pattern persists when all three reproductive components are documented directly. This distinguishes structural accessibility from the measured capacity for reproductive assurance.

The tropical results show why a single axis of floral simplification is insufficient. Radial symmetry became more prevalent among deep flowers but less prevalent among shallow/open flowers, narrowing the difference between the two groups. Pacific island–mainland comparisons have identified context-dependent trajectories in floral size [12,13]; our results reveal heterogeneity in the coordination of symmetry and tube depth. These structural traits constrain different aspects of visitor behaviour [31,32,33]. The enrichment of radial–deep flowers relative to candidate mainland pools, and the predominantly between-genus covariance difference, connect this reassembly to geographic trait covariance [14] and functional island biogeography [34]. Dispersal and life-form comparisons [35,36,37] provide further assembly context (section S4.4).

### Experimental pollen limitation connects the two trait dimensions

Why might both reproductive assurance and floral accessibility matter? Across GloPL experiments, higher scores for either trait dimension correspond to lower pollen limitation. Previous analyses of GloPL have linked pollination strategy and plant traits to reproductive performance across native and introduced populations and land-use contexts [22,23]. Our comparison connects these experiments to the trait dimensions used to characterise island floras, and identifies an increase in pollen limitation along the continental-coast distance gradient, distinct from range-position limitation [24]. Autonomous selfing, rather than compatibility alone, is especially closely associated with reduced limitation. Radial symmetry and generalised form show analogous associations. These findings suggest a functional interpretation: fertilisation may be sustained either by reduced reliance on external pollen transfer or by morphology that is potentially accessible to a wider range of visitors. The scores were evaluated in separate species cohorts (electronic supplementary material, tables S14 and S15); they are not estimates of relative causal effectiveness.

### The pollinator community adds a second ecological gradient

Equally isolated islands need not offer the same opportunities for animal-mediated pollination. Marshall et al. [29,30] established global island bee-richness gradients. We find that northern midlatitude islands with fewer native bee species have more shallow/open flowers at comparable isolation and self-compatibility, even where distance alone does not predict this floral component. This resembles the geographic variation in plant–pollinator interactions documented in network studies [38] and insular visitor niche shifts where long-tongued pollinators are scarce [39]. Functional diversity may be more closely related to trait matching than richness [40]. The northern richness–flower association was largely accounted for by genus-reference composition, and we found no corresponding supported tropical association or direct regional contrast. Geographic separation and the animal community thus offer complementary perspectives on floral composition, motivating direct measurements of visitor access and pollen delivery.

### Scope and outlook

Our assemblage data describe recorded floristic composition, to which colonisation, lineage sorting and local evolution may all contribute. GBIF recording is uneven [41,42]; trait coverage is 69.83%, and island-level origin is unresolved for 83.65% of occurrence pairs. Statistical adjustment and evidence-grade sensitivities therefore complement rather than replace direct ecological observations. The trait-prevalence tests are nominal and retrospective; the pollen-limitation scores use separate species cohorts, and native bee richness is a proxy for the pollinator environment. Simultaneous measurements of effective visits, pollen receipt and reproduction in island populations could establish how the two trait dimensions contribute to reproduction.

## Conclusion

The reproductive composition of island floras is not captured by a single selfing syndrome. Self-compatibility increases with isolation across regions, while floral accessibility varies beyond measured reproductive assurance in two regions and floral architecture is reorganised in the tropics. Both trait dimensions correspond to lower experimental pollen limitation, which increases with distance from continental coastlines. In northern midlatitudes, shallow/open flowers are more prevalent on islands with fewer native bee species at comparable isolation. Together, these patterns point to two complementary reproductive routes: reduced dependence on pollinators and greater accessibility to them.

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

41. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. Ecol. Lett., 19, 992–1006. (doi:10.1111/ele.12624).

42. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. New Phytol., 217, 939–955. (doi:10.1111/nph.14855).

## Data and code availability

Original sources and GBIF download identifiers are documented in section S1. The rights-filtered derivative contains 46,274 of 222,688 resolved trait cells. The companion archive includes aggregate model results, figure inputs and rendering code; the open derivative alone cannot refit all models. Source-specific access arrangements and versioned reconstruction code remain to be finalised before submission (section S7).

## Generative AI disclosure (draft for author review)

Generative AI assisted source-text trait extraction, development and review of analysis and figure-generation code, and drafting and substantive editing of the manuscript. The trait extraction and verification workflow is described in Methods and section S2. Final author verification, revision and disclosure of the specific tools and necessary records remain pending.

## Figure 1. Global data and analytical framework for island plant reproduction

(a) Recorded island floras. (b) GloPL pollen-addition experiments (252 positive-distance sites; not an island-only sample). (c) Island-derived plant names guide trait extraction; the resulting database is joined to the island roster. Island trait prevalences quantify reproductive assurance across isolation gradients (figure 2); composite scores and joint morphology quantify floral accessibility and reassembly (figures 3–4). Pollen-addition experiments link site isolation and Direct species scores to pollen limitation (figure 5). Matched native bee richness and island trait proportions connect the pollinator community to floral architecture (figure 6). High and Medium form the Direct scope; Low denotes genus inference. Arrows show data joins and processing. See electronic supplementary material, figure S2 for evidence acquisition.

## Figure 2. Self-compatibility increases with isolation in all four regions

Circles show unadjusted equal-island bin means of self-compatible-species prevalence; curves are regional beta-binomial predictions at mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Regional nominal two-sided P values are shown. Full trait models and sensitivities: electronic supplementary material, figure S4, data table D2.

## Figure 3. Floral accessibility increases with isolation in two regions after accounting for reproductive assurance

Accessibility score (−1 to 1; higher values denote more accessible floral traits). Circles show unadjusted equal-island bin means; curves are predictions conditional on reproductive assurance and mean covariates over central 90% distance support, with pointwise 95% spatial-cluster intervals. Panel counts refer to accessibility masks. FDR q values use the original eight-test BH family. Separate reproductive-assurance models: electronic supplementary material, figure S6 and table S4.

## Figure 4. Tropical floral reassembly depends on tube depth

(a) Radial prevalence among deep and shallow/open flowers on the same 257 tropical islands (718 species). (b) Paired within-island difference. Circles show equal-island bin means; curves hold covariates at means over central 90% distance support. (c) Paired slopes before and after separate adjustment for carrier self-compatibility (188 islands) and autonomous selfing (106 islands), per tenfold increase in (1 + distance). Each comparison uses identical islands and other covariates. Ribbons and intervals: pointwise 95% spatial-cluster intervals. Evidence and reweighting sensitivities: electronic supplementary material, figure S8 and tables S7–S10.

## Figure 5. Pollen limitation increases with isolation and is lower at higher reproductive assurance and accessibility scores

(a) Pollen limitation (exp of mean log pollen-addition response), 1,408 cells from 919 publications. Circles are publication-weighted nuisance-adjusted means at zero distance and four positive-distance quartiles. (b,c) Direct reproductive-assurance and accessibility scores (0–1), respectively, with nuisance-adjusted observed bin means; numbers indicate measurement cells, not species. Curves hold covariates at weighted means; (b,c) span central 90% score support. Ribbons are pointwise 95% publication-cluster intervals; P values use the finite-publication t reference. The two scores use separate species cohorts; see electronic supplementary material, tables S12–S15.

## Figure 6. Shallow/open flowers are more prevalent on northern islands with fewer native bee species

Shallow/open floral prevalence in northern midlatitude and tropical matched cohorts (88 and 115 islands), with and without self-compatibility (SC) adjustment. Circles are unadjusted equal-island bin means; curves hold isolation and other covariates at means over central 90% richness support. Ribbons show pointwise 95% spatial-cluster intervals for SC-adjusted predictions; dashed curves omit SC adjustment. Richness uses a log10(richness + 1) axis; Holm P values refer to SC-adjusted models. Richness gradients, both sets of intervals and regional contrasts: electronic supplementary material, figure S12 and section S6.
