# Reproductive assurance and floral accessibility as distinct responses to island isolation

## Abstract

Island isolation can constrain plant reproduction, but whether reproductive assurance alone accounts for floral change remains unclear. We combined a trait database of 106,295 angiosperm species with 4,379 recorded island floras. Predicted self-compatible species prevalence increased by 2.7–7.3 percentage points across the regional isolation ranges in all four regions. Floral accessibility increased after accounting for reproductive assurance in northern high latitudes and the tropics. Across tropical isolation gradients, predicted radial prevalence increased from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers; the paired contrast persisted after reproductive adjustment. Across 2,969 pollen-addition records, pollen limitation increased with isolation, while reproductive assurance (β = −0.298, p = 0.004) and accessibility (β = −0.296, p = 0.023) each corresponded to lower limitation. Among matched northern midlatitude islands, fewer native bee species corresponded to more shallow/open flowers at comparable isolation and self-compatibility. Rather than a single selfing syndrome, island floras point to two complementary reproductive routes: reduced reliance on pollinators and greater access for animal visitors.

**Keywords:** breeding systems, floral architecture, island biogeography, pollen limitation, reproductive assurance, self-compatibility

## Introduction

How do plants reproduce on isolated islands? Geographic separation can limit access to compatible mates and animal-mediated pollen. Classic descriptions of the island floral syndrome emphasise self-compatibility and inconspicuous, unspecialised flowers [1,2,3]. Inadequate pollination can favour selfing, which may be accompanied by reduced floral investment [2]. Yet open floral architecture could also sustain animal-mediated pollen transfer, and island floras reflect geographic source pools and ecological filtering [4]. We investigate whether greater reproductive assurance alone accounts for floral change, or whether accessibility to visitors represents a distinct response, and how both trait dimensions relate to pollen limitation and native bee richness.

Baker's law predicts that capacity for uniparental reproduction facilitates establishment after long-distance dispersal [5,6,7]. Self-compatibility and autofertility are overrepresented on islands, but Grossenbacher et al. found no difference in self-compatibility between near and far islands [8,9]. Island occurrence also depends on the interplay of breeding system, lifespan, symmetry and arrival opportunity [10], while mutualisms influence insular plant diversity [11]. We therefore ask whether reproductive assurance recurs along continuous island-level isolation gradients across geographic regions. Compatibility permits self-fertilisation, mating system describes its realised expression, and autonomous selfing enables pollen transfer without visitors. We distinguish these three components (H1).

Floral architecture influences access to organs and rewards by animal visitors. The absence of a universal reduction in flower size in island–mainland comparisons [12,13] and geographic trait covariance [14] suggest that insular floral change is multidimensional. The selfing syndrome links reduced floral investment to self-fertilisation [15], while pollination syndromes reflect combinations of traits associated with animal-mediated reproduction [16,17]. The interaction between self-compatibility and radial symmetry in island occurrence [10] raises a complementary question: does floral accessibility vary with island isolation even after accounting for reproductive assurance? We test this association across regions and ask whether floral symmetry and tube depth are reorganised together (H2). Even self-fertile plants may benefit from outcross pollen.

Pollen-addition experiments quantify the reproductive gain from supplemental pollen, integrating limitations in pollen quantity and quality [18,19]. Global analyses using GloPL [20,21] link pollen limitation to plant traits, pollinator dependence and land use [22,23]. We use the same experimental resource to connect the geography and trait composition of island floras to reproductive function: does pollen limitation increase with continental coastline separation, distinct from position within a species’ range [24] (H3a), and are the reproductive-assurance and accessibility scores used in our flora analysis associated with lower experimental pollen limitation (H3b)?

Pollinator communities represent the animal side of insular reproduction. At comparable geographic isolation, variation in native bee richness may correspond to variation in floral accessibility. We ask whether islands with fewer native bee species have more shallow/open flowers (H4). Together, these four hypotheses address the breeding system, floral architecture, reproductive constraint and pollinator environment of island floras (Figure 1).

## Materials and Methods

### Global island plant database

We extracted GSHHG 2.3.7 high-resolution L1 land polygons [25] (≥5 km², excluding continental land and one continental split component; 8,264 corrected units). We assigned vascular-plant occurrences from 103 coordinate-preserving GBIF block downloads (2-km query buffer; no year cutoff) to the original exact polygons and deduplicated records. The frozen roster contains 1,039,757 distinct island–accepted-species pairs across 4,505 islands and 115,328 names (Appendix S2; Table S12).

We built the trait database specifically for the island-derived species universe. The 115,328 accepted vascular-plant names were filtered to 106,295 eligible angiosperm targets (128 initial acquisition shards), with the island–species roster retained for subsequent joins. Sources comprised structured trait datasets, floras and reproductive-biology literature. Initial acquisition proceeded from species- or synonym-direct High evidence to species-specific Medium web descriptions for unresolved tasks; targeted literature and source-table batches augmented both routes.

Structured tables were joined by accepted names, and narrative descriptions were coded with trait-specific rules and LLM-assisted extraction. In the evidence-locked LLM route, frozen source text and versioned prompts specified allowed trait values; structured claims recorded taxon, trait, value, source-chunk identifier, verbatim supporting quotation and confidence. Validation checked taxon and trait scope, ontology values, quotation matches and source hashes. We deduplicated original source lineages, reconciled conflicting statements and prioritised High over Medium evidence. Model-only claims did not qualify as Direct evidence without explicit species sources. The historical ChatGPT batches lack complete frozen context; see Appendix S2 for their provenance.

Remaining gaps were addressed using genus-by-trait inference (Low), including validated rules and historical inference layers; no family-wide or global fallback was used. Missing or unresolved states were retained as missing. The integrated database resolves 222,688 of 318,885 species-axis cells (69.83%) across colour, structure and reproductive assurance: 55,887 High, 47,045 Medium (together 102,932 Direct), and 119,756 Low; 96,197 remain unresolved. We analysed All evidence and repeated key comparisons using Direct evidence (Appendix S2; Figure S9).

We joined classifiable species-level trait states back to the retained island roster by accepted name (many-to-one), and joined geographic covariates by island ID. Each species contributed once per island per trait; prevalence was the number of species in the focal state divided by the number classifiable into the two modelled states. The H1 union comprises 4,379 floras, with outcome-specific eligibility (Figure 1). H3 joins independent GloPL experiments to site isolation or Direct species scores; H4 joins geometry-matched native bee richness to island traits.

Of 1,039,757 island-by-species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary frame therefore retains all recorded floras and estimates contemporary composition, not native colonisation or in-situ evolution.

For the floristic-origin sensitivity, accepted names and native distributions from the World Checklist of Vascular Plants (WCVP; [26]) were matched at TDWG level 3. Unresolved records were upgraded only for unambiguous island assignments; introduced records were unchanged. This identifies regional compatibility, not island nativeness (Appendices S2 and S7).

### Geographic isolation and covariates

Isolation was measured as the minimum minor-great-circle separation between island and continental coastlines on a mean-radius sphere (6371.0088 km), using GSHHG 2.3.7 for both geometries. Continental siblings were reconstructed and artificial dateline edges omitted (Appendix S1).

Using consistent high-resolution geometries resolved 1,113 spurious zero distances caused by the earlier mismatch between GSHHG and Natural Earth coastlines (Appendix S1).

Plant models used standardised log distance, log area and four climate principal components from WorldClim 2.1 (10 arc-minute, 1970–2000 [27]); climate extraction and raster provenance are described in Appendix S12. We accounted for spatial dependence using spatial-block covariance.

We assessed recurrence across four predeclared geographic strata: northern mid-latitudes, northern high latitudes, tropics and southern extratropics.

For GloPL, geographic exposure was recomputed from each site's coordinates against the same continental geometry. Sites lying on seeded continental land were assigned zero distance; 996 of 1,248 sites are true continental zeros and remain zero in the corrected baseline.

### H1: reproductive assurance across isolation gradients

We modelled seven trait prevalences separately within each of four regions: self-compatibility (SC versus SI), selfing mating system (predominantly or obligately selfing versus predominantly outcrossing), autonomous selfing (autonomous or delayed versus absent), plain colour (white or green/brown versus yellow/orange, red/pink or blue/purple), generalised form (open radial, brush or composite versus other classified forms), radial versus bilateral symmetry, and shallow/open versus deep tubes. Classification details and fitted outcomes are in Appendix S3. Beta-binomial logit regression used focal-state counts and classifiable-species denominators to accommodate variable island sample sizes and overdispersion, with standardised log isolation, log area and climate PC1–4 as predictors. We required at least 50 islands per outcome. The primary analysis used All evidence and all recorded floras. Spatial-block sandwich standard errors used finite-cluster t (G−1) inference and pointwise 95% intervals. Tests are two-sided, nominal and retrospectively specified (Appendix S3.1).

WCVP-compatible flora and Direct-only evidence were analysed separately. Appendix S3.1 reports numerical replay and concentration-boundary sensitivities.

### H2: floral accessibility beyond measured reproductive assurance

We quantified two non-overlapping species-level trait axes. Reproductive assurance (selfing_core) combines SC, predominantly or obligately selfing mating systems, and autonomous or delayed selfing, each with weight 1. Floral accessibility (generalized_accessible) combines generalised form (weight 1), actinomorphy (0.75) and shallow/open tubes (1). Floral attraction and architecture are excluded from the reproductive score; colour is analysed separately because it describes display rather than physical access. For each component, preferred states received +1, opposed states −1 (Appendix S4).

For species i, the score was the weighted mean of its informative component states: Sᵢ = Σⱼ wⱼxᵢⱼ / Σⱼ wⱼ, where both sums include only informative components j, xᵢⱼ is the signed state and wⱼ its fixed weight. Mixed signatures spanning preferred and opposed states, unclassified states and missing values were excluded; at least two components were required. Thus each species score ranges from −1 to 1. Island scores are arithmetic means across unique scored species, with individual species contributing equally. For H3b, the same Direct species score is rescaled as (Sᵢ + 1)/2.

We fitted equal-island linear models of reproductive assurance against isolation, and accessibility against isolation conditional on reproductive assurance, log area and climate PC1–4. Plain-colour prevalence used a beta-binomial model with the same reproductive adjustment. Each regional fit required at least 50 islands. Spatial-block finite-cluster intervals were used, and Benjamini–Hochberg FDR adjustment covered the eight region-by-response tests for accessibility and plain colour within each evidence scope. These conditional models separate the measured trait associations rather than estimate a causal mediation pathway.

To evaluate sensitivity to incomplete reproductive scores, we repeated the Direct-only analysis with 564 species having all three informative reproductive components (2,610 islands before covariate filtering; Appendix S4).

We also examined five raw colour states, joint colour × architecture prevalence and architecture conditional on colour (Appendix S4).

### H2 extension: paired floral architecture and mainland composition

A post-hoc paired-trait comparison estimated the difference in isolation slopes for radial symmetry among species with deep versus shallow/open tubes, using single-state species-Direct records. Each island required at least five carriers in each depth class; equal-island regressions used raw H1 log distance, area, climate, carrier count and documented coverage. The eight planned regional contrast slots were Holm-adjusted. Joint genus/geography reweighting ranges describe sensitivity, not confidence intervals (Appendices S8 and S13).

Using matched carriers and geographically and climatically defined GIFT [28] mainland native floristic comparison pools, we partitioned joint symmetry–depth prevalence into marginal products and covariance, including between- and within-genus components. A climate-disjoint cohort with at least ten carriers per depth group on both sides used a two-factor midpoint decomposition (Appendices S9 and S13).

The tropical paired-trait contrast was also evaluated after conditioning on reproductive traits on identical island masks within each comparison. We used the whole-flora mean or the reproductive-known subset of the paired morphology carriers, with at least ten scored reproductive species. The original eight score-by-roster slots per scope were retained for Holm adjustment; joint reweighting used common genus multipliers for response and reproductive covariate (Appendices S8 and S13).

Dispersal and life-history diagnostics examined alternative assembly explanations on matched islands (Appendix S16).

### H3: pollen limitation along isolation and plant trait gradients

#### H3a: experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [20,21]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), we averaged repeated measurements within publication × coordinate × measurement-condition cells. Each publication received total weight one, divided across its cells. Weighted linear regression related pollen limitation to standardised log(1 + continental distance in km), with geographic-stratum intercepts and GloPL measurement-condition fixed effects (effect-size types 1 and 2, zero-reproduction constant addition, and supplementation level). Uncertainty was publication-cluster robust.

We repeated the model within positive-distance sites, standardising distance within that subset, and compared its slope with the binary continental/positive-distance contrast. These post-hoc checks, leave-one-publication-out fits and measurement-definition sensitivities are reported in Table S5. Positive-distance sites are not independently verified island sites.

#### H3b: reproductive assurance and accessibility in relation to pollen limitation

For the post-hoc trait–pollen-limitation comparison, we matched H2 species to GloPL by exact normalised names (case and underscore/space normalisation).

The two predictors were the Direct-only species scores defined under H2, transformed from weighted concordance (−1 to 1) to soft membership (0 to 1). Higher values represent stronger reproductive assurance or greater morphological accessibility, respectively.

For each H2 score, we fitted:

`pollen limitation ~ H2 trait score + standardised distance + geographic context + measurement conditions`.

Publications again received equal total weight, with publication-cluster robust uncertainty and a two-sided t reference with the number of publications minus one degrees of freedom. Both scores require at least two informative components.

We also evaluated the supported individual reproductive and architecture traits separately; colour was excluded because its isolation association varied geographically.

### H4: native bee richness and floral architecture

We matched published native bee richness of Marshall et al. [29,30] to our floras using mutual polygon overlap ≥0.90 (225 matched units). We compared seven species-Direct single-state trait proportions in the northern-midlatitude and tropical cohorts using equal-island linear models. Predictors were log10(native bee richness + 1), log isolation, log area, four climate PCs and log10(coverage_adj + 0.01), the published coverage/effort covariate. Spatial-block CR1 standard errors used finite-cluster t references. Holm adjustment covered the 14 region-by-trait tests and a separate eight-test family conditioning on SC. This exploratory comparison identified shallow/open tubes as the focal association. For this endpoint, we compared the isolation–richness and marginal versus richness-adjusted isolation–depth slopes on matched cohorts (88 northern islands in 25 blocks; 115 tropical islands in 45 blocks), standardising distance within cohort.

Appendices S10, S14 and S17 describe genus accounting, regional contrasts, effort and evidence sensitivities, and exploratory visitor-channel analyses.

## Results

### H1: self-compatibility increases across all four regions

Self-compatibility increased with isolation in all four regions (Figure 2; nominal P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern midlatitudes, northern high latitudes, the tropics and southern extratropics, respectively). Across each region’s central 90% distance support, modelled prevalence increased by 2.7–7.3 percentage points. Selfing mating systems increased in the first three regions, and autonomous selfing increased in northern high latitudes and the tropics. In contrast, floral associations depended on the trait and geographic region: for example, shallow/open tubes increased in northern high latitudes but decreased in southern extratropics. Across all seven traits, 17 of 28 associations met nominal P < 0.05 (Figure S11; Table S2).

Self-compatibility also increased in all four WCVP-compatible floras. The full set of trait-specific associations was more sensitive to flora and evidence scope (10 of 28 nominally supported in WCVP All; 15 of 28 in broad Direct and 11 of 28 in WCVP Direct; Table S2).

In northern midlatitudes, the contrast with candidate mainland floras was more positive for realised selfing than for self-compatibility on identical carriers (+6.98 percentage points, 95% block interval 4.83–9.03; 606 islands), with the same direction in the strict recorded-native subset (Table S9a).

The southern decline in shallow/open tubes persisted under a common depth-class denominator in All evidence; the northern-high increase did not (Appendix S15).

Self-compatibility associations were also retained in the numerical and concentration-boundary sensitivity analyses (Appendix S3.1; Tables S2b–c).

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

Grossenbacher et al. [8] found self-compatible taxa to be overrepresented on islands but detected no near–far difference; a broader cross-family analysis found a moderate colonisation advantage for self-compatible and autofertile species [9]. Zell et al. [10] identified breeding system and arrival opportunity as major predictors of island occurrence, with limited interaction between the two. Our analysis addresses a different scale: the composition of recorded floras along continuous isolation gradients rather than the probability of individual species occurring on islands. The positive SC association recurs in four regions, with predicted increases of 2.7–7.3 percentage points across regional distance ranges, including recurrent positive associations in WCVP-compatible floras. Compatibility, mating system and autonomous selfing differ in their functional meaning; on northern matched carriers, the contrast with mainland pools was stronger for realised selfing than for compatibility (Table S9a). These results extend Baker’s law from the enrichment of self-compatible island taxa to the gradient of contemporary floristic composition, while distinguishing capacity for self-fertilisation from pollinator-independent pollen transfer.

### H2: floral accessibility extends the reproductive-assurance explanation

Trethowan et al. [31] documented greater flower openness with isolation in Malesian floras, while Zell et al. [10] showed that radial symmetry and breeding system interact in island occurrence. We extend these findings by quantifying morphological accessibility separately from three reproductive components and testing its isolation association conditional on their composite score. The positive association in northern high latitudes and the tropics persists with complete reproductive-component information. Rather than treating openness as an incidental correlate of selfing, this reveals a distinguishable dimension of insular floral composition. Pacific island–mainland studies have already shown context-dependent floral size trajectories [12,13]; our tropical data reveal a different form of heterogeneity, in the coordination of symmetry and depth. Radial prevalence increases among deep flowers but decreases among shallow/open flowers, and the paired contrast remains after reproductive adjustment. Symmetry, depth, rewards and orientation constrain different aspects of visitor behaviour [31,32,33]. Enrichment of radial–deep flowers relative to candidate mainland pools and between-genus covariance link floral reassembly to geographic trait covariance [14] and functional island biogeography [34]; dispersal and life-form comparisons [35,36,37] complement this assembly perspective (Appendix S16).

### H3: both trait scores correspond to lower pollen limitation

Previous GloPL analyses link pollination strategy and plant traits to pollen limitation across native and introduced populations and land-use contexts [22,23]. Here we connect two trait scores derived for island-flora comparisons to experimental reproductive performance in the same global experimental resource. The positive coast-distance association adds a geographic dimension distinct from range-position limitation [24], and both reproductive assurance and structural accessibility correspond to lower average limitation. Autonomous selfing, rather than compatibility alone, is especially closely associated with reduced limitation; radial symmetry and generalised form show analogous associations. These results give a functional interpretation to the two trait axes: fertilisation can be sustained through reduced dependence on external pollen transfer or through morphology potentially accessible to a wider range of visitors. The separate score cohorts and measurement sensitivities define the strength of each association (Table S6).

### H4: native bee richness adds an ecological gradient

Marshall et al. [29,30] established global island bee-richness gradients; our comparison asks how this animal-community dimension relates to plant floral composition. In northern midlatitudes, islands with fewer native bee species have more shallow/open flowers at comparable geographic isolation and SC, even though distance alone does not predict this component. This complements network-based work showing geographic variation in interactions [38] and insular visitor niche shifts where long-tongued pollinators are scarce [39]. Functional diversity can correspond more closely than richness to trait matching [40]. Geographic separation and the composition of the surrounding pollinator community thus provide complementary ecological perspectives on insular floral composition. The northern association and its genus-reference component motivate direct measurements of effective pollinator access; the corresponding tropical association and direct regional contrast were not supported.

### Scope and outlook

Our assemblage data describe recorded floristic composition, to which colonisation, lineage sorting and local evolution may all contribute. GBIF recording is uneven [41,42]; trait coverage is 69.83%, and island-level origin is unresolved for 83.65% of occurrence pairs. Statistical adjustment and evidence-grade sensitivities therefore complement rather than replace direct ecological observations. H1 uses nominal retrospective tests; H3 compares separate species cohorts, and H4 uses native bee richness as a proxy for the pollinator environment. Simultaneous measurements of effective visits, pollen receipt and reproduction in island populations could establish how the two trait dimensions contribute to reproduction.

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
