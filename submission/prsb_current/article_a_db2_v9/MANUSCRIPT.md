# Reproductive assurance increases with island isolation while floral architecture diverges across regions

## Abstract

Do isolated island floras share a reproductive strategy while differing in floral architecture? Using 4,379 island floras and a trait database targeting 106,295 angiosperms, we found that self-compatibility increased with isolation across four geographic regions. Selfing mating systems also increased across three northern and tropical strata. Floral accessibility increased beyond measured reproductive assurance, most clearly in northern high latitudes and the tropics, with a weaker northern-midlatitude association. Yet shallow/open flowers increased in northern high latitudes and decreased in southern extratropics. Among 342 tropical floras, radial symmetry increased within deep flowers but decreased within shallow/open flowers; this contrast persisted after reproductive adjustment. Experimental pollen limitation increased with isolation, and both reproductive assurance and accessibility were associated with lower limitation (β = −0.315 and −0.383). Northern midlatitude islands with fewer native bee species supported more shallow/open flowers at comparable isolation and self-compatibility in the species-source evidence analysis. Thus recurrent reproductive assurance coexists with geographically distinct floral configurations, linking island assembly with the ecology of pollen supply.

Keywords: breeding systems; floral architecture; island biogeography; pollen limitation; reproductive assurance; pollination

## Introduction

Island colonisation imposes a recurrent reproductive challenge: arriving plants must reproduce when compatible mates and animal visitors may be scarce. Classic descriptions of island plants link uniparental reproduction to reduced investment in elaborate flowers [1,2,3]. Yet reproductive capacity and floral architecture address different aspects of the same challenge. Self-fertilisation can reduce dependence on pollen exchange, whereas accessible flowers can maintain opportunities for animal-mediated pollen transfer. The availability of these opportunities varies among regional plant and animal pools, so floras need not acquire the same floral configuration as isolation increases.

Baker's law predicts an establishment advantage for plants capable of uniparental reproduction [4,5,6]. Previous global analyses support the overrepresentation of self-compatible and autofertile plants on islands, although differences along isolation gradients have been less clear [7,8]. Island occurrence also reflects the interplay of breeding system, lifespan, floral symmetry and arrival opportunity [9]. Mutualist dependence can filter tropical island plant diversity [10], raising the question of whether reproductive assurance recurs even where floristic and pollinator pools differ strongly. Distinguishing compatibility, realised mating system and autonomous selfing is essential: they describe different stages between the potential for self-fertilisation and independence from visitors.

Floral architecture, by contrast, determines access to rewards and reproductive organs and need not simply follow changes in mating system. Island–mainland comparisons reveal heterogeneous changes in flower size [11,12]; selfing syndromes and pollination syndromes connect traits to different aspects of reproduction [13,14,15]. We test whether floral accessibility varies beyond measured reproductive assurance and whether the components of accessibility are reorganised in different regional floras. This approach extends floral-trait studies of individual archipelagos to continuous isolation gradients across the world's island floras. Regional floras may already differ in their representation of particular flower colours and architectures because they draw from different evolutionary and pollinator pools.

Two complementary observations can connect these floristic patterns to ecology. Pollen-addition experiments quantify the reproductive gains obtainable from additional pollen [16,17,18,19,20,21]. We test whether limitation increases along the continental-isolation gradient and whether reproductive assurance and accessibility both correspond to lower limitation. Native bee richness describes another dimension of the pollination environment; at comparable isolation, bee-poor islands may support a different representation of shallow/open flowers. Together these analyses connect breeding systems, floral architecture, pollen limitation and pollinator communities (figure 1).

## Materials and methods

### Island floras and the trait database

We extracted islands ≥5 km² from GSHHG 2.3.7 [22] and assigned GBIF plant occurrences to island polygons. The analytical roster comprised 4,379 floras and 1,037,175 unique island–species pairs (figure 1).

We compiled a species-level trait database for 106,295 angiosperm targets from structured datasets, floras and reproductive literature. Large language model (LLM)-assisted extraction linked botanical descriptions to a fixed trait ontology, with checks on names, sources, allowed states and conflicting claims. The frozen DB2.0 V9 resolved 231,879 of 318,885 species-axis combinations (72.72%). All combines species-source records and genus-level inference; Direct + source excludes genus inference. We joined states to the island roster and calculated equal-species trait prevalences using classifiable records. The floras represent recorded assemblages rather than exclusively native colonisation histories (electronic supplementary material, S1).

### Isolation and regional analyses

Isolation is minimum separation from continental coastlines. Models included log island area and four WorldClim 2.1 climate principal components [23] and were fitted separately in northern midlatitudes, northern high latitudes, tropics and southern extratropics.

We fitted regional beta-binomial logit regressions to seven binary traits: self-compatibility (SC), selfing mating system, autonomous or delayed selfing, plain colour, generalised form, radial symmetry and shallow/open tubes. We used classifiable species denominators, within-fit standardised covariates and spatial-block cluster uncertainty (table S1).

We quantified two species-level scores (−1 to 1). Reproductive assurance combines compatibility, mating system and autonomous selfing (equal weights); floral accessibility combines generalised form, radial symmetry and shallow/open tubes (weights 1, 0.75 and 1). For species i, Sᵢ = Σwⱼxᵢⱼ / Σwⱼ, with informative states coded +1 or −1 and at least two informative components. Island scores are equal-species means. We modelled accessibility with isolation, area and climate before and after adjusting for reproductive assurance, using spatial-block sandwich errors. Common-unit North–South contrasts tested regional differences (tables S2 and S3).

To test tropical trait reassembly, we compared radial prevalence in deep and shallow/open flowers on the same island (at least five species per depth class). Models included raw log isolation, area, climate, paired-carrier count and coverage. We repeated the paired difference models with reproductive-assurance adjustment on matched cohorts; additional adjustments and multiplicity control are detailed in tables S4 and S5. Regional white-flower composition provides context independently of the accessibility score (table S6).

### Experimental pollen limitation

We used the version-pinned Global Pollen Limitation (GloPL) pollen-addition experiments [18,19]. The log response ratio compares reproductive output after supplemental pollen addition with natural pollen receipt, so positive values indicate limitation. Across 2,969 experiment rows we averaged repeat measurements within publication × site × measurement-condition cells (1,408 cells, 1,248 sites, 919 publications). We modelled limitation against standardised log continental distance, context and measurement conditions, with publication weights summing to one per publication and publication-cluster robust uncertainty. Sites on continental land have zero separation.

We matched exact normalised accepted species names to Direct + source trait scores, rescaled from −1–1 to 0–1, using all eligible GloPL records and the same two-component minimum. Separate models related limitation to each score, isolation, geographic context and measurement conditions. These are separate eligible cohorts and the V9 score tests use normal-reference two-sided p values.

### Native bee richness and flower depth

We geometry-matched published island native bee richness [24,25] to 225 geographic units using mutual polygon overlap ≥0.90. For the focal northern-midlatitude and tropical cohorts we related shallow/open prevalence among classifiable shallow/open or deep flowers to log₁₀(native bee richness + 1), log isolation, area, four climate PCs and the published effort covariate; models with and without SC were compared. At least ten classifiable species per relevant trait were required. Spatial-block CR1 standard errors use finite-cluster t reference. Because richness is not pollen delivery, the analysis contextualises the floral response rather than testing a causal chain from isolation to bees to morphology.

## Results

### Reproductive assurance recurs across geographic regions

Self-compatibility increased with isolation in all four regions (All; β = 0.056–0.170; figure 2). Predominantly or obligately selfing mating systems also increased in both northern strata and the tropics, where autonomous selfing increased as well. Direct + source reproduced positive compatibility estimates, all three mating-system associations and tropical autonomy, although northern-midlatitude compatibility was imprecise. A positive northern-high-latitude autonomy association also emerged in Direct + source (table S1).

### Floral accessibility differs beyond reproductive assurance

After reproductive-assurance adjustment, accessibility increased most clearly in northern high latitudes (β = 0.115, p = 0.00016) and the tropics (0.049, p = 0.020), with a weaker positive northern-midlatitude association (0.022, nominal p = 0.049; figure 3a). Southern extratropical estimates were positive but imprecise in All; Direct + source supported positive southern, tropical and northern-high-latitude associations (table S2).

Yet the components of accessibility did not change in parallel. Shallow/open flowers increased in northern high latitudes (β = 0.364) and decreased in southern extratropics (−0.224; figure 3b), in both evidence scopes. Common-unit comparisons confirmed greater depth slopes in both northern strata relative to southern extratropics (All Holm p = 0.0023 and 0.0076; figure 3c; table S3). By contrast, composite accessibility did not show a clear hemispheric slope difference. Southern floras also contained the largest share of exclusively white flowers (25.5% in All; table S6).

### Tropical floral architectures are reorganised

In 342 tropical floras (Direct + source), radial flowers became more prevalent within deep flowers but less prevalent within shallow/open flowers (figure 4a). The paired difference increased with isolation by 3.39 percentage points per log-distance unit (95% CI 2.45–4.33; Holm p = 3.66 × 10⁻⁹). The contrast persisted after accounting for whole-flora reproductive assurance on the same 321 islands (figure 4c); additional adjustment for compatibility and autonomous selfing yielded similar results (tables S4 and S5). Thus isolation corresponded to the reorganisation of trait combinations, rather than a uniform increase in radial symmetry.

### Both trait dimensions correspond to lower pollen limitation

Pollen limitation increased with continental isolation (β = 0.092, p = 0.016; figure 5a). Both Direct + source trait scores corresponded to lower experimental limitation: reproductive assurance (β = −0.315, p = 0.0012; 488 species) and floral accessibility (−0.383, p = 0.0022; 175 species; figure 5b,c). Together they connect the two dimensions of floristic change to reproductive performance (table S7).

### Native bee richness provides regional ecological context

At comparable isolation, climate, area, sampling effort and self-compatibility, northern-midlatitude islands with fewer native bee species supported more shallow/open flowers (Direct + source: −4.55 percentage points per tenfold increase in (richness + 1), 95% CI −7.59 to −1.51; 89 islands). The All estimate was also negative but imprecise, and tropical associations were weak (figure 6; table S8).

## Discussion

### Shared reproductive assurance without uniform floral change

Across the world's island floras, reproductive assurance recurs along isolation gradients while floral architecture is reorganised regionally. The global consistency of self-compatibility extends Baker's law beyond island–mainland contrasts [4,7,8]. Selfing mating systems increase in three regions, and tropical autonomous selfing adds evidence that the response extends beyond compatibility. Delavaux et al. [10] identified mutualist dependence as a filter on oceanic island diversity; our results highlight reproductive traits that may facilitate establishment and persistence under such a filter, even where animal-mediated pollen transfer remains available. The distinct responses of compatibility and autonomous selfing show that the capacity to self-fertilise and independence from visitors are not interchangeable.

### Northern openness, southern depth and the role of regional species pools

Northern midlatitude floras show a modest positive accessibility–isolation association, complemented by a clearer relationship between native bee richness and shallow/open flowers at comparable geographic separation. Geographic isolation and pollinator community composition describe different ecological dimensions: visitation niches can expand when functional diversity declines [26], and network specialisation varies geographically [27,28]. Accessible flowers could therefore retain opportunities for pollen delivery even in self-compatible floras. In northern high latitudes, the increase in shallow/open flowers and radial symmetry reinforces the broader accessibility pattern.

Southern extratropical floras illustrate a different configuration: generalised form and plain colour increase alongside decreasing shallow/open prevalence. They also contain a greater share of exclusively white flowers than northern floras (table S6). New Zealand illustrates the opportunities associated with small, pale flowers and diverse visitors [29,30,31]; conspicuous Southern Ocean flowers likewise demonstrate the diversity of southern pollination systems [32]. This contrast, together with the geographic restructuring of island floras [33], suggests that regional source pools and visitor availability shape the combinations of traits retained along isolation gradients.

### Tropical reassembly across diverse pollination systems

Tropical reassembly offers an especially clear example: radial prevalence shifts in opposite directions within deep and shallow flowers, even after accounting for whole-flora breeding-system composition. In addition to bees, warm-region plant communities contain flower-visiting butterflies, moths, birds and bats, with marked geographical variation in their representation [34]. Tropical butterfly visitation networks [35] illustrate the additional opportunities for long-proboscid visitors, while the global comparison of generalist bird pollination [36] suggests that reliable avian visitors can sustain floral functions on oceanic islands alongside self-compatibility. Comparisons of Caribbean Gesneriaceae reveal more generalised and bat-mediated systems on islands without uniformly greater autonomous selfing [37]. Together these studies show that changing pollinator communities need not favour a single form of flower.

A deep flower may remain functional for long-proboscid visitors or appropriate bird pollinators even when the identity of its predominant visitor changes. Conversely, an open flower can admit multiple visitor types. The depth–symmetry reorganisation in our tropical floras is consistent with these different opportunities; we do not assign the observed combinations to particular guilds. Flower openness has been linked to isolation in Malesia [38], and flower shape and symmetry can jointly affect reward production and visitor positioning [39,40]. By demonstrating opposing symmetry shifts across depth classes within the same island, our results place floral reassembly alongside recurrent tropical reproductive assurance. This connects the functional ecology of pollinator access with island disharmony [33]: differences in lineage representation, establishment and retention can reorganise trait combinations across island floras.

### A functional link through pollen supply

Experimental pollen limitation gives these floristic gradients a functional context. Both reproductive assurance and accessibility correspond to smaller gains from pollen supplementation [16,17,18,19,20,21]. Self-fertilisation can maintain reproduction when compatible external pollen is scarce, whereas accessible flowers retain opportunities for animal-mediated pollen delivery. The two dimensions need not be alternatives: plants can combine reproductive independence with opportunities for outcrossing. A shared association with lower pollen limitation thus connects recurrent assurance with diverse regional architectures.

Our comparisons concern recorded assemblages, not within-lineage evolution, and include species of unresolved nativity [41,42]. The retrospective V9 choice and evidence-scope sensitivity are documented in S1 and S5. Regional fly, butterfly and bird examples are literature-based; only bee richness is directly included in the pollinator models. Paired measurements of visitation, pollen delivery, reproductive output and mainland source pools would distinguish the processes underlying regional floral configurations.

## Conclusion

Reproductive assurance increases with isolation, but floras do not necessarily converge on the same floral architecture. Region-specific shifts in depth, form and symmetry coexist with the negative association of reproductive assurance and accessibility with pollen limitation. Native bee richness provides an ecological counterpart to northern floral openness, while tropical reassembly and southern floral depth reveal how a shared reproductive challenge can produce different floral configurations in geographically distinct species pools.

## Data and code availability

The frozen V9 state table and island analysis inputs were recovered in owner custody and the focal models replayed. The repository provides aggregate tables, figure-rendering code, source/replay references and the frozen-input manifest. Restricted rows and exact trait-linked island records are not redistributed here; source-specific access and reviewer reproduction arrangements remain to be finalised before submission.

## Generative AI disclosure (author review)

Generative AI assisted source-text trait extraction, coding, analysis and figure-generation code, and substantive drafting and editing. Authors must verify the data, analyses and text and complete the journal-specific disclosure before submission.

## Figure captions

**Figure 1.** Global sampling and linked analyses. Map symbols encode counts of recorded floras in 10° cells. Species-level trait states are joined to island rosters and independently to GloPL experiments.

**Figure 2.** Recurrent breeding-system responses (All). (a) Equal-island binned self-compatibility and beta-binomial predictions at average covariates. (b) Standardised logit slopes with spatial-cluster 95% intervals for all three breeding traits. Additional curves and evidence-scope comparisons: supplementary figure S1 and table S1.

**Figure 3.** Floral response beyond reproductive assurance. (a) All accessibility slopes before and after assurance adjustment. (b) Shallow/open logit slopes in both scopes. (c) North-minus-south depth-slope contrasts on the original common log-distance scale. Intervals are pointwise 95%; see supplementary figure S2 and tables S1–S3.

**Figure 4.** Tropical reassembly of radial symmetry across floral depth (Direct + source). (a) Observed binned prevalence and marginal fitted lines for the same 342 islands. (b) Paired depth-class slopes and their difference. (c) Before/after reproductive-assurance adjustment in the same 321 islands. Spatial-cluster 95% intervals; additional adjustments: table S5.

**Figure 5.** Island isolation and functional trait scores in relation to experimental pollen limitation. Points show publication-weighted bin means; symbol size and labels indicate measurement-cell counts. Lines show marginal fitted responses; lower panels show model coefficients with normal-reference 95% intervals. Isolation is per SD; traits are per unit of the 0–1 score. The three cohorts differ.

**Figure 6.** Native bee richness and shallow/open flowers. Equal-island binned means, marginal model lines and SC-adjusted slopes with spatial-cluster 95% intervals. Panels (a,b) share axes; pp = percentage points. Evidence scopes use their respective eligible cohorts.

## References

1. Carlquist S 1974 Island biology. New York, NY: Columbia University Press. (doi:10.5962/bhl.title.63768).

2. Barrett SCH 1996 The reproductive biology and genetics of island plants. Phil. Trans. R. Soc. Lond. B, 351, 725–733. (doi:10.1098/rstb.1996.0067).

3. Ciarle R, Burns KC 2025 The island syndrome in plants on New Zealand’s outlying islands: a review. N. Z. J. Bot., 63, 2300–2324. (doi:10.1080/0028825X.2024.2377418).

4. Baker HG 1955 Self-compatibility and establishment after ‘long-distance’ dispersal. Evolution, 9, 347–349. (doi:10.1111/j.1558-5646.1955.tb01544.x).

5. Cheptou PO 2012 Clarifying Baker's Law. Ann. Bot., 109, 633–641. (doi:10.1093/aob/mcr127).

6. Pannell JR, Auld JR, Brandvain Y, Burd M, Busch JW, Cheptou PO, Conner JK, Goldberg EE, Grant AG, Grossenbacher DL et al. 2015 The scope of Baker's law. New Phytol., 208, 656–667. (doi:10.1111/nph.13539).

7. Grossenbacher DL, Brandvain Y, Auld JR, Burd M, Cheptou PO, Conner JK, Grant AG, Hovick SM, Pannell JR, Pauw A et al. 2017 Self-compatibility is over-represented on islands. New Phytol., 215, 469–478. (doi:10.1111/nph.14534).

8. Razanajatovo M, van Kleunen M, Kreft H, Dawson W, Essl F, Pergl J, Pyšek P, Winter M, Weigelt P 2019 Autofertility and self-compatibility moderately benefit island colonization of plants. Glob. Ecol. Biogeogr., 28, 341–352. (doi:10.1111/geb.12854).

9. Zell AN, Miranda CH, Grady EL, Grossenbacher DL, Igić B 2025 Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. New Phytol., 245, 420–432. (doi:10.1111/nph.20234).

10. Delavaux CS, Crowther TW, Bever JD, Weigelt P, Gora EM 2024 Mutualisms weaken the latitudinal diversity gradient among oceanic islands. Nature, 627, 335–339. (doi:10.1038/s41586-024-07110-y).

11. Hetherington-Rauth MC, Johnson MTJ 2020 Floral trait evolution of angiosperms on Pacific islands. Am. Nat., 196, 87–100. (doi:10.1086/709018).

12. Ciarle R, Burns KC, Mologni F 2025 Flower size evolution in the Southwest Pacific. Ann. Bot., 136, 287–296. (doi:10.1093/aob/mcaf005).

13. Sicard A, Lenhard M 2011 The selfing syndrome: a model for studying the genetic and evolutionary basis of morphological adaptation in plants. Ann. Bot., 107, 1433–1443. (doi:10.1093/aob/mcr023).

14. Fenster CB, Armbruster WS, Wilson P, Dudash MR, Thomson JD 2004 Pollination syndromes and floral specialization. Annu. Rev. Ecol. Evol. Syst., 35, 375–403. (doi:10.1146/annurev.ecolsys.34.011802.132347).

15. Rosas-Guerrero V, Aguilar R, Martén-Rodríguez S, Ashworth L, Lopezaraiza-Mikel M, Bastida JM, Quesada M 2014 A quantitative review of pollination syndromes: do floral traits predict effective pollinators? Ecol. Lett., 17, 388–400. (doi:10.1111/ele.12224).

16. Knight TM, Steets JA, Vamosi JC, Mazer SJ, Burd M, Campbell DR, Dudash MR, Johnston MO, Mitchell RJ, Ashman TL 2005 Pollen limitation of plant reproduction: pattern and process. Annu. Rev. Ecol. Evol. Syst., 36, 467–497. (doi:10.1146/annurev.ecolsys.36.102403.115320).

17. Harder LD, Aizen MA 2010 Floral adaptation and diversification under pollen limitation. Philos. Trans. R. Soc. B, 365, 529–543. (doi:10.1098/rstb.2009.0226).

18. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 Data from: GloPL, a global data base on pollen limitation of plant reproduction. Dryad Digital Repository. (doi:10.5061/dryad.dt437).

19. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 GloPL, a global data base on pollen limitation of plant reproduction. Sci. Data, 5, 180249. (doi:10.1038/sdata.2018.249).

20. Burns JH, Bennett JM, Li J, Xia J, Arceo-Gómez G, Burd M, Burkle LA, Durka W, Ellis AG, Freitas L et al. 2019 Plant traits moderate pollen limitation of introduced and native plants: a phylogenetic meta-analysis of global scale. New Phytol., 223, 2063–2075. (doi:10.1111/nph.15935).

21. Bennett JM, Steets JA, Burns JH, Burkle LA, Vamosi JC, Wolowski M, Arceo-Gómez G, Burd M, Durka W, Ellis AG et al. 2020 Land use and pollinator dependency drives global patterns of pollen limitation in the Anthropocene. Nat. Commun., 11, 3999. (doi:10.1038/s41467-020-17751-y).

22. Wessel P, Smith WHF. 1996 A global, self-consistent, hierarchical, high-resolution shoreline database. J. Geophys. Res. Solid Earth 101, 8741–8743. (doi:10.1029/96JB00104).

23. Fick SE, Hijmans RJ. 2017 WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. Int. J. Climatol. 37, 4302–4315. (doi:10.1002/joc.5086).

24. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Global patterns and drivers of bee richness and endemism on islands. Nature. (doi:10.1038/s41586-026-11325-6). Published 18 November 2026.

25. Marshall L, Ascher JS, Whittaker RJ, Orr MC, Hughes AC, Schrader J, Weigelt P, Kreft H, Vereecken NJ. 2026 Data and code from: Global Patterns and Drivers of Bee Richness and Endemism on Islands. Zenodo. (doi:10.5281/zenodo.23222636).

26. Hiraiwa MK, Ushimaru A 2017 Low functional diversity promotes niche changes in natural island pollinator communities. Proc. R. Soc. B, 284, 20162218. (doi:10.1098/rspb.2016.2218).

27. Traveset A, Tur C, Trøjelsgaard K, Heleno R, Castro-Urgal R, Olesen JM 2016 Global patterns of mainland and insular pollination networks. Glob. Ecol. Biogeogr., 25, 880–890. (doi:10.1111/geb.12362).

28. Sakhalkar SP, Blüthgen N, Burkle LA, CaraDonna P, Dalsgaard B, Dormann CF, Kaiser-Bunbury CN, Knight TM, Ollerton J, Resasco J et al. 2026 Global patterns in plant–pollinator specialization. Nat. Ecol. Evol., 10, 1886–1899. (doi:10.1038/s41559-026-03170-7).

29. Castro I, Robertson AW 1997 Honeyeaters and the New Zealand forest flora: the utilisation and profitability of small flowers. N. Z. J. Ecol., 21, 169–179. (https://newzealandecology.org/nzje/2025).

30. Primack RB 1983 Insect pollination in the New Zealand mountain flora. N. Z. J. Bot., 21, 317–333. (doi:10.1080/0028825X.1983.10428561).

31. Campbell DR, Bischoff M, Lord JM, Robertson AW 2010 Flower color influences insect visitation in alpine New Zealand. Ecology, 91, 2638–2649. (doi:10.1890/09-0941.1).

32. Lord JM 2015 Patterns in floral traits and plant breeding systems on Southern Ocean Islands. AoB Plants 7, plv095. (doi:10.1093/aobpla/plv095).

33. König C, Weigelt P, Taylor A, Stein A, Dawson W, Essl F, Pergl J, Pyšek P, van Kleunen M, Winter M et al. 2021 Source pools and disharmony of the world’s island floras. Ecography, 44, 44–55. (doi:10.1111/ecog.05174).

34. IPBES 2016 The assessment report on pollinators, pollination and food production. Potts SG, Imperatriz-Fonseca VL, Ngo HT (eds). Bonn, Germany: IPBES Secretariat. (doi:10.5281/zenodo.3402856).

35. Martínez-Adriano CA, Díaz-Castelazo C, Aguirre-Jaimes A 2018 Flower-mediated plant-butterfly interactions in an heterogeneous tropical coastal ecosystem. PeerJ, 6, e5493. (doi:10.7717/peerj.5493).

36. Abrahamczyk S 2019 Comparison of the ecology and evolution of plants with a generalist bird pollination system between continents and islands worldwide. Biol. Rev., 94, 1658–1671. (doi:10.1111/brv.12520).

37. Martén-Rodríguez S, Quesada M, Castro AA, Lopezaraiza-Mikel M, Fenster CB 2015 A comparison of reproductive strategies between island and mainland Caribbean Gesneriaceae. J. Ecol., 103, 1190–1204. (doi:10.1111/1365-2745.12457).

38. Trethowan LA, Jennings L, Bramley G, Briggs M, Clark R, Dawson S, Fontaine M, Heatubun C, Lewis G, Lucas E et al. 2024 Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. J. Biogeogr., 51, 1659–1669. (doi:10.1111/jbi.14751).

39. Keasar T, Bodner L 2025 Do flowers with specialized morphologies produce more nectar and pollen? Am. J. Bot., 112, e70125. (doi:10.1002/ajb2.70125).

40. Jirgal N, Ohashi K 2023 Effects of floral symmetry and orientation on the consistency of pollinator entry angle. Sci. Nat., 110, 19. (doi:10.1007/s00114-023-01845-w).

41. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. Ecol. Lett., 19, 992–1006. (doi:10.1111/ele.12624).

42. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. New Phytol., 217, 939–955. (doi:10.1111/nph.14855).
