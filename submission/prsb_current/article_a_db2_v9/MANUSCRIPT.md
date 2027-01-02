# Reproductive assurance increases with island isolation while floral architecture diverges across regions

## Abstract

Do isolated island floras share a reproductive strategy while differing in floral architecture? Using 4,379 island floras and a trait database targeting 106,295 angiosperms, we found that self-compatibility increased with isolation across four geographic regions. Selfing mating systems also increased across three northern and tropical strata. Floral accessibility increased beyond measured reproductive assurance, most clearly in northern high latitudes and the tropics, with a weaker northern-midlatitude association. Yet shallow/open flowers increased in northern high latitudes and decreased in southern extratropics. Among 342 tropical floras, radial symmetry increased within deep flowers but decreased within shallow/open flowers; this contrast persisted after reproductive adjustment. Experimental pollen limitation increased with isolation, and both reproductive assurance and accessibility were associated with lower limitation (β = −0.315 and −0.383). Northern midlatitude islands with fewer native bee species supported more shallow/open flowers at comparable isolation and self-compatibility in the species-source evidence analysis. Thus recurrent reproductive assurance coexists with geographically distinct floral configurations, linking island assembly with the ecology of pollen supply.

Keywords: breeding systems; floral architecture; island biogeography; pollen limitation; reproductive assurance; pollination

## Introduction

Island colonisation imposes a recurrent reproductive challenge: arriving plants must reproduce when compatible mates and animal visitors may be scarce. Classic descriptions of island plants link uniparental reproduction to reduced investment in elaborate flowers [1,2,3]. Yet reproductive capacity and floral architecture address different aspects of the same challenge. Self-fertilisation can reduce dependence on pollen exchange, whereas accessible flowers can maintain opportunities for animal-mediated pollen transfer. The availability of these opportunities varies among regional plant and animal pools, so floras need not acquire the same floral configuration as isolation increases.

Baker's law predicts an establishment advantage for plants capable of uniparental reproduction [4,5,6]. Previous global analyses support the overrepresentation of self-compatible and autofertile plants on islands, although differences along isolation gradients have been less clear [7,8]. Island occurrence also reflects the interplay of breeding system, lifespan, floral symmetry and arrival opportunity [9]. Mutualist dependence can filter tropical island plant diversity [10], raising the question of whether reproductive assurance recurs even where floristic and pollinator pools differ strongly. Distinguishing compatibility, realised mating system and autonomous selfing is essential: they describe different stages between the potential for self-fertilisation and independence from visitors.

Floral architecture, by contrast, determines access to rewards and reproductive organs and need not simply follow changes in mating system. Island–mainland comparisons reveal heterogeneous changes in flower size [11,12]; selfing syndromes and pollination syndromes connect traits to different aspects of reproduction [13,14,15]. We test whether floral accessibility varies beyond measured reproductive assurance and whether the components of accessibility are reorganised in different regional floras. This approach extends floral-trait studies of individual archipelagos to continuous isolation gradients across the world's island floras. Regional floras may already differ in their representation of particular flower colours and architectures because they draw from different evolutionary and pollinator pools.

Two complementary observations can connect these floristic patterns to ecology. Pollen-addition experiments quantify the reproductive gains obtainable from additional pollen [16,17,18,19,20,21]. We test whether limitation increases along the continental-isolation gradient and whether reproductive assurance and accessibility both correspond to lower limitation. Native bee richness describes another dimension of the pollination environment; at comparable isolation, bee-poor islands may support a different representation of shallow/open flowers. Together these questions link recurrent breeding-system responses, regional floral architecture, contemporary pollen limitation and the pollinator community (figure 1).

## Materials and methods

### Island floras and the trait database

We extracted GSHHG 2.3.7 L1 land polygons [22] ≥5 km², excluding continental land and one continental split component, giving 8,264 geographic units. We assigned vascular-plant occurrences from 103 coordinate-preserving GBIF block downloads (2-km query buffer; no year cutoff) to the original polygons and deduplicated island–accepted-species records. The original roster comprises 1,039,757 distinct pairs across 4,505 islands and 115,328 names. The frozen analytical union comprises 4,379 floras and 1,037,175 pairs.

We filtered the island-derived names to 106,295 angiosperm targets. Trait acquisition integrated structured tables, floras and species-specific reproductive literature, using accepted names and explicitly reconciled synonyms. Versioned LLM-assisted extraction coded archived botanical descriptions into a fixed trait ontology, with source-linked supporting evidence, taxonomic and state validation, and reconciliation of competing claims. Species-specific High and Medium evidence forms the historical Direct layer; genus-by-trait inference supplies Low evidence without family-wide or global fallback. The expanded database integrates additional published sources with the original records, retaining original values where source disagreement remains unresolved. We froze DB2.0 V9: 231,879 of 318,885 target species-axis combinations (72.72%) resolved across colour, structure and reproductive assurance; 326,805 atomic records in All and 180,662 in Direct + source. Atomic records are individual trait states rather than species-axis cells. The latter scope excludes historical genus inference but includes reviewed source additions; it is not identical to the historical Direct-only grade. Missing and unclassifiable values do not contribute to trait denominators. In the frozen All table, 2,532 old atomic signatures fail the ontology check and are left unclassifiable where the focal state rules do not recognise them; none occur in Direct + source. We have not silently repaired or promoted these records.

We joined species-level states back to the island–species roster, then geographic covariates by island ID. Species contribute equally to island prevalence and each species contributes at most once per trait. The recorded floras include native, introduced and unresolved-origin records and represent present assemblages rather than exact island-native colonisation histories.

### Isolation and regional analyses

Isolation is minimum separation from continental coastlines using the corrected GSHHG geometry. Models include log area and four WorldClim 2.1 climate principal components [23]. We use four predeclared geographic strata: northern midlatitudes, northern high latitudes, tropics and southern extratropics. Response-specific eligibility and geographically clustered uncertainty account for variable observations and spatial dependence.

We estimated seven separate binary trait prevalences: self-compatibility (SC versus SI), selfing mating system (predominantly or obligately selfing versus predominantly outcrossing), autonomous or delayed selfing versus absent; plain colour, generalised form, radial versus bilateral symmetry, and shallow/open versus deep tubes. Regional beta-binomial logit regressions used focal-species counts and classifiable species denominators; predictors were standardised within each fit. Spatial-block sandwich standard errors used finite-cluster t inference; a minimum of 50 islands was required. We report all 28 outcomes per evidence scope (electronic supplementary material, table S1); individual tests are exploratory, nominal two-sided.

We quantified two distinct species-level scores, each ranging from −1 to 1. Reproductive assurance combines compatibility, mating system and autonomous selfing (equal weights). Floral accessibility combines generalised form, actinomorphy and shallow/open tubes (weights 1, 0.75 and 1). For species i, Sᵢ = Σwⱼxᵢⱼ / Σwⱼ, where informative states are coded +1 or −1 and only informative components enter either sum; at least two components are required. Mixed signatures spanning opposite states and unclassified traits are excluded. Island scores are equal-species means. We modelled accessibility with standardised isolation, area, climate and measured reproductive assurance, using equal island weights and spatial-block sandwich errors. The V9 replay uses normal-reference two-sided p values for this composite model; intervals are pointwise normal intervals. Comparison across evidence scopes and formal common-unit North–South contrasts (table S3) distinguish a regional trend from evidence for a regional difference.

For tropical reassembly, we retained species with single-state radial/bilateral symmetry and shallow/open or deep tubes, excluding intermediate tubes. Islands required at least five carriers per depth class. The paired response is radial prevalence among deep flowers minus radial prevalence among shallow/open flowers within the same island. Regional equal-island regressions use raw log isolation, area, climate, log paired-carrier count and paired coverage (fraction of recorded flora with classifiable paired traits). A minimum of 50 islands and ten blocks was required. We adjusted eight regional paired and marginal difference slots per scope using Holm; unestimable slots count as p = 1. Tropical models were repeated on matched cohorts with additional whole-flora reproductive-assurance, SC or autonomous-selfing estimates (at least ten informative species). These examine whether architecture differs beyond measured reproductive capacity, rather than identifying a mechanism within individual species.

To characterise regional floristic composition independently of the accessibility score, we summarised two colour endpoints: exclusively white recorded signatures and signatures containing white among one or more recognised colour states. We calculated their equal-island mean prevalences among floras with at least ten classifiable colour records, repeating the description with five and twenty species thresholds (table S6). These are present-day regional composition summaries, not adjusted isolation effects or ancestral reconstructions.

### Experimental pollen limitation

We used the version-pinned GloPL pollen-addition experiments [18,19]. The log response ratio compares reproductive output after supplemental pollen addition with natural pollen receipt, so positive values indicate limitation. Across 2,969 experiment rows we averaged repeat measurements within publication × site × measurement-condition cells (1,408 cells, 1,248 sites, 919 publications). We modelled limitation against standardised log continental distance, context and measurement conditions, with publication weights summing to one per publication and publication-cluster robust uncertainty. Sites on continental land have zero separation.

We matched exact normalised accepted species names to Direct + source trait scores, rescaled from −1–1 to 0–1, using all eligible GloPL records and the same two-component minimum. Separate models related limitation to each score, isolation, geographic context and measurement conditions. These are separate eligible cohorts and the V9 score tests use normal-reference two-sided p values.

### Native bee richness and flower depth

We geometry-matched published island native bee richness [24,25] to 225 geographic units using mutual polygon overlap ≥0.90. For the focal northern-midlatitude and tropical cohorts we related shallow/open prevalence among classifiable shallow/open or deep flowers to log₁₀(native bee richness + 1), log isolation, area, four climate PCs and the published effort covariate; models with and without SC were compared. At least ten classifiable species per relevant trait were required. Spatial-block CR1 standard errors use finite-cluster t reference. Because richness is not pollen delivery, the analysis contextualises the floral response rather than testing a causal chain from isolation to bees to morphology.

## Results

### Reproductive assurance recurs across geographic regions

Self-compatibility increased with isolation in all four regions (figure 2; All β = 0.056, 0.136, 0.122 and 0.170 in northern midlatitudes, northern high latitudes, tropics and southern extratropics, respectively; nominal p = 0.0090, 0.0086, 0.0068 and 0.0157). The response was not confined to compatibility. Predominantly or obligately selfing mating systems increased in northern midlatitudes (β = 0.047, p = 0.0017), northern high latitudes (0.070, p = 0.0103) and the tropics (0.327, p = 0.0083). Autonomous selfing increased in the tropics (0.102, p = 0.0311). Direct + source evidence retained all three mating-system associations and tropical autonomy, with a further positive autonomy association in northern high latitudes. Compatibility associations retained positive signs, although the Direct + source northern-midlatitude estimate was weaker (p = 0.222). Fifteen of 28 All trait–region tests and 14 of 28 Direct + source tests had nominal p < 0.05 (table S1).

Floral components exhibited a different pattern. Generalised form increased in northern midlatitudes, tropical and southern extratropical floras in All, radial symmetry increased in northern high latitudes, and plain colour increased in southern extratropics. Shallow/open prevalence increased in northern high latitudes (β = 0.364, p = 0.036) but decreased in the southern extratropics (−0.224, p = 0.00054). Both opposing depth associations were retained in Direct + source.

### Floral accessibility differs beyond reproductive assurance

The All accessibility estimates conditional on reproductive assurance were positive in all strata (figure 3). Northern high latitudes had the clearest association (β = 0.115, p = 0.00016), followed by the tropics (0.049, p = 0.020); northern midlatitudes showed a weaker positive association (0.022, nominal p = 0.049). The southern extratropical slope was positive but imprecise (0.052, p = 0.221). Direct + source retained clear northern-high and tropical associations; northern-midlatitude p = 0.097 and southern-extratropical p = 0.032. The evidence scopes therefore do not establish a southern absence of composite response.

By contrast, a common-unit comparison of binary tube-depth log-odds identified positive northern-minus-southern contrasts (All midlatitudes 0.090, 95% CI 0.040–0.140, Holm p = 0.0023; high latitudes 0.229, 0.084–0.374, Holm p = 0.0076). Composite accessibility contrasts did not establish a corresponding hemispheric difference (table S3). Thus geographic divergence is best resolved for a particular architectural component rather than as a universal North–South division in the composite score.

Regional colour composition also differed. Across islands with at least ten informative species, the mean exclusively white share was 14.1%, 17.0%, 23.9% and 25.5% in northern midlatitudes, northern high latitudes, tropics and southern extratropics, respectively (All). Direct + source gave 15.0%, 18.5%, 26.6% and 29.3%. Southern extratropical floras had the highest exclusively white share under both scopes, including at alternative five- and twenty-species thresholds. In contrast, the broader white-containing category peaked in the tropics (59.0% All; 55.5% Direct + source; table S6).

In 342 tropical floras containing 1,387 paired trait species (Direct + source), radial prevalence rose within deep flowers (β = 0.0254 per raw log-distance unit) but fell within shallow/open flowers (−0.00849). The same-island difference increased (β = 0.0339, 95% CI 0.0245–0.0433, Holm p = 3.66 × 10⁻⁹; figure 4). The All analysis gave a similar contrast in 363 floras (0.0340). On matched reproductive-known cohorts, additional whole-flora assurance (321 islands), SC (341) and autonomy (340) adjustments retained positive differences of 0.0288, 0.0295 and 0.0292, respectively. Joint trait reassembly, rather than a uniform increase in radial symmetry, therefore characterises the tropical response.

### Both trait dimensions correspond to lower pollen limitation

Pollen limitation increased with continental isolation (β = 0.0919, p = 0.0157; figure 5). The two Direct + source functional scores each showed negative associations with experimental limitation after adjusting for isolation and measurement context: reproductive assurance (β = −0.315, p = 0.00124, 488 species) and floral accessibility (−0.383, p = 0.00215, 175 species). Both included species with at least two informative components. The two trait axes are associated with reproduction even though they need not change in parallel among island floras.

### Native bee richness provides regional ecological context

At comparable isolation, climate, area, sampling effort and self-compatibility, northern-midlatitude islands with fewer native bee species supported more shallow/open flowers in Direct + source (β = −0.0455 per log₁₀ richness unit, 95% CI −0.0759 to −0.0151, p = 0.00496; 89 islands). The All estimate had the same negative direction but greater uncertainty (−0.0279, p = 0.0847; 90 islands). In tropical floras, the corresponding Direct + source association was weak (−0.0055, p = 0.843; 115 islands). These results identify an association with the contemporary animal community corresponding to the northern architectural response (figure 6).

## Discussion

### Shared reproductive assurance without uniform floral change

Island floras show a geographically recurrent increase in reproductive assurance, expressed not only through self-compatibility but also through selfing mating systems and, particularly in tropical floras, autonomous selfing. Floral architecture changes more selectively: northern and southern floras differ in tube-depth responses, and tropical floras redistribute symmetry across depth classes. Both reproductive dimensions also correspond to less experimental pollen limitation. This combination extends classical descriptions of island syndromes into a functional and geographic account of how plants retain reproductive opportunities.

The reproducibility of self-compatibility across regions extends Baker's law from an island–mainland contrast to an isolation continuum [4,7,8]. The concomitant increase in selfing mating systems supports the relevance of reproductive independence beyond capacity alone. Autonomous selfing in the tropics is especially informative because these floras may have substantial animal-mediated pollination opportunities yet still benefit from reproduction without visitors. Delavaux et al. [10] identified mutualistic dependence as a filter on oceanic island diversity; our results reveal complementary variation in a trait that may help plants persist under that filter. The different regional outcomes for autonomous selfing show why compatibility and visitor independence should not be collapsed into a single trait.

### Northern openness, southern depth and the role of regional species pools

In northern midlatitudes, two perspectives converge on floral architecture. The isolation association of composite accessibility is positive but small after reproductive adjustment, whereas the native bee analysis shows that shallow/open flowers are more prevalent on bee-poor islands at comparable geographic separation. The latter connects one component of accessibility to the contemporary pollinator fauna; it does not establish that the isolation coefficient is mediated by bees. This distinction matters because physical distance and animal community composition are different ecological dimensions of isolation. Island visitation niches can expand when functional diversity declines [26], and network studies report considerable geographic variation in specialisation [27,28]. Flowers accessible to more visitor types could therefore remain useful even in floras containing many self-compatible plants. This association identifies an ecological dimension of northern floral change, against which the varied southern and tropical architectures can be interpreted.

The southern extratropics illustrate a different configuration of floral traits: increasing generalised form and plain colour coexist with decreasing shallow/open prevalence. This combination can partly offset the component responses in composite accessibility. Moreover, white-only species represent a greater share of recorded southern than northern floras (table S6), so the geographical contrasts involve both current floristic composition and responses along isolation gradients. New Zealand provides an instructive regional example of a flora rich in small, pale, relatively unspecialised flowers [29]. In montane New Zealand, 75 of 82 well-sampled plant species received visitors from multiple insect orders, and flies accounted for approximately 71% of the individuals recorded in the comparative survey [30]. Experiments also show that hoverflies and native bees distinguish floral colours in context-dependent ways [31]; white flowers are therefore not a diagnostic proxy for fly pollination. Bird visits to apparently insect-adapted flowers in New Zealand [29] and conspicuous flowers on Southern Ocean islands [32] further illustrate the diversity of southern pollination systems.

Australasia, southern South America and Southern Ocean islands draw from different regional floras and animal communities, rather than forming a single southern pollination syndrome. Unequal family representation from mainland source pools [33] can change the palette of traits available for colonisation. Our descriptive differences in flower colour are consistent with this starting-composition perspective, although colour at arrival and historical source pools were not observed. The northern–southern tube-depth contrast suggests that loss of a particular morphological configuration is not a necessary consequence of increasing reproductive assurance. Regional differences in the retained pollinators and the relative abundance of pre-existing floral architectures offer a biogeographic explanation for why individual traits can change in different directions.

### Tropical reassembly across diverse pollination systems

Tropical reassembly offers an especially clear example: radial prevalence shifts in opposite directions within deep and shallow flowers, even after accounting for whole-flora breeding-system composition. In addition to bees, warm-region plant communities contain flower-visiting butterflies, moths, birds and bats, with marked geographical variation in their representation [34]. Tropical butterfly visitation networks [35] illustrate the additional opportunities for long-proboscid visitors, while the global comparison of generalist bird pollination [36] suggests that reliable avian visitors can sustain floral functions on oceanic islands alongside self-compatibility. Comparisons of Caribbean Gesneriaceae reveal more generalised and bat-mediated systems on islands without uniformly greater autonomous selfing [37]. Together these studies show that changing pollinator communities need not favour a single form of flower.

A deep flower may remain functional for long-proboscid visitors or appropriate bird pollinators even when the identity of its predominant visitor changes. Conversely, an open flower can admit multiple visitor types. The depth–symmetry reorganisation in our tropical floras is consistent with these different opportunities; we do not assign the observed combinations to particular guilds. Flower openness has been linked to isolation in Malesia [38], and flower shape and symmetry can jointly affect reward production and visitor positioning [39,40]. By demonstrating opposing symmetry shifts across depth classes within the same island, our results place floral reassembly alongside recurrent tropical reproductive assurance. This connects the functional ecology of pollinator access with island disharmony [33]: differences in lineage representation, establishment and retention can reorganise trait combinations across island floras.

### A functional link through pollen supply

The common direction of the two trait-score associations with pollen limitation suggests why both reproductive assurance and flower accessibility recur. Self-fertilisation can maintain reproduction when compatible external pollen is scarce; access by animal visitors can offer opportunities for additional pollen delivery. Pollen addition directly quantifies the gain from additional pollen [16,17,18,19,20,21], making the finding a link between the floristic gradients and measured reproductive performance rather than a morphological description alone. Their negative associations do not imply that each species has the same strategy or that either trait eliminates dependence on visitors. In this light, reproductive assurance and floral accessibility need not be alternatives: the former can buffer unreliable pollen exchange, whereas the latter can retain opportunities for pollen delivery through the regional animal community. Their shared associations with experimental pollen limitation make the geographical differences in architecture biologically meaningful without requiring a common pollinator guild.

The patterns concern present recorded assemblages, with uneven observation and unresolved nativity [41,42]. Evidence-scope sensitivity, especially for bee richness, and the post-exploratory choice of the V9 checkpoint are documented in the supplement. The V9 trait ledger does not contain species-level pollination guilds; bee richness provides animal-side evidence only for the matched northern-midlatitude and tropical cohorts. Thus the regional guild examples are literature-based interpretations, not measured fly, butterfly or bird effects in our models. Trait scores and bee richness do not observe actual visitor effectiveness or within-lineage change. Future paired island studies of visitation, stigma pollen delivery, reproductive output and source pools can distinguish the biological pathways behind the geographic configurations.

## Conclusion

Isolation favours recurrent reproductive assurance, but floras do not necessarily converge on the same floral architecture. Region-specific shifts in depth, form and symmetry coexist with the negative association of reproductive assurance and accessibility with pollen limitation. Native bee richness provides an ecological counterpart to northern floral openness, while tropical reassembly and southern floral depth reveal how a shared reproductive challenge can produce different floral configurations in geographically distinct species pools.

## Data and code availability

The frozen V9 state table and island analysis inputs were recovered in owner custody and the focal models replayed. The repository provides aggregate tables, figure-rendering code, source/replay references and the frozen-input manifest. Restricted rows and exact trait-linked island records are not redistributed here; source-specific access and reviewer reproduction arrangements remain to be finalised before submission.

## Generative AI disclosure (author review)

Generative AI assisted source-text trait extraction, coding, analysis and figure-generation code, and substantive drafting and editing. Authors must verify the data, analyses and text and complete the journal-specific disclosure before submission.

## Figure captions

**Figure 1.** Global sampling, source-to-database workflow and linked ecological analyses. The map shows counts of recorded floras in 10° geography cells; panels show four region counts and the data joins.

**Figure 2.** A recurrent response in breeding systems. Three traits and four regions, All evidence. Points are equal-island means within isolation quantile bins; curves are beta-binomial predictions at average standardised covariates over central 90% isolation support. Insets give standardised logit slopes. Full uncertainty and Direct + source comparisons are in table S1.

**Figure 3.** Accessibility conditional on reproductive assurance. All panels show nuisance-adjusted binned means and marginal model lines; axis scales differ among panels. Panel (e) compares the standardised slopes with pointwise normal-reference 95% intervals across both evidence scopes.

**Figure 4.** Tropical reassembly of symmetry across floral depth. Deep and shallow/open radial percentages use the same 342 islands; points are observed bin means, lines are marginalised fitted slopes. Paired differences and matched before/after whole-flora reproductive adjustments show pointwise spatial-cluster 95% intervals.

**Figure 5.** Isolation increases experimental pollen limitation; higher reproductive assurance and accessibility correspond to lower limitation. Publication-weighted binned means and model predictions marginalised over the observed covariate distribution. Scores range from 0 to 1 and use distinct eligible species cohorts.

**Figure 6.** Native bee richness and shallow/open floral prevalence. Observed equal-island binned means and model slopes marginalised over covariates including SC in northern midlatitudes and tropics. Panel (c) gives spatial-cluster 95% intervals. All and Direct + source use their respective eligible cohorts.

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
