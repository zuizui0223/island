> **AUTHOR-EDITING WORKING COPY — NOT FOR SUBMISSION.** Mechanical citation conversion and AI-assisted condensation of an existing AI-assisted review. Human scientific and prose verification, journal-specific requirements, full reference validation, data rights/access and declaration remain pending. All scientific claims remain tied to the frozen source; no new analysis.

# Island isolation is associated with recurrent reproductive assurance but regionally contingent floral change

## Abstract

Island isolation provides a natural setting for examining how repeated constraints are expressed in the functional composition of biological communities. We compiled trait data for 106,295 angiosperm species and modelled seven reproductive and floral traits across 4,379 recorded island floras in four regions, adjusting for area, climate and spatial clustering. Self-compatibility increased with isolation in all four regions, including regional-native-compatible floras. Floral associations varied by region and trait: reproductive-adjusted accessibility increased in northern high latitudes and the tropics in the primary evidence scope. Tropical floras had a 10.99-percentage-point higher share of radial–deep species than candidate mainland pools, and symmetry responses depended on tube depth (evidence-grade sensitive). Joint profiles improved held-out composition prediction beyond identical marginal probabilities in 13 of 19 estimable species-direct panels. Pollen limitation increased with isolation across 2,969 experimental records, and reproductive-assurance and accessibility scores were associated with lower current limitation. Recurrent self-compatibility and regionally contingent floral assembly characterise geographically isolated island floras. Joint trait profiles reveal dimensions of functional composition that single traits miss. Associations with contemporary pollen limitation provide a reproductive-constraint context for interpreting this multidimensional island syndrome.

**Keywords:** breeding systems, floral architecture, island biogeography, macroecology, pollen limitation, reproductive assurance, self-compatibility

## Introduction

Island isolation provides a natural setting in which to examine how repeated constraints are expressed in the functional composition of biological communities. The floral island syndrome links reproductive independence to changes in display and visitor access. Yet reproduction with limited compatible pollen and interactions with visitors represent distinct functional dimensions. Recurrent associations with reproductive traits can coexist with geographically contingent associations with flower colour, symmetry and architecture. The question is therefore how reproductive traits and floral phenotypes are assembled together across islands.

Baker's law predicts an advantage for colonists capable of uniparental reproduction when mates or pollen donors are scarce [1,2,3]. Self-compatibility permits self-fertilization, whereas autonomous selfing can provide reproduction without a pollen vector. Earlier comparisons established enrichment of self-compatibility and autofertility among island colonists [4,5]. Breeding system, floral symmetry and arrival opportunity jointly predict island occurrence [6], and mutualism dependence filters island plant richness [7]. These studies motivate comparison of reproductive and floral associations along a continuous mainland-isolation gradient within contemporary assemblages. Sister-taxon comparisons also indicate that floral size changes do not follow a single trajectory [8].

The selfing syndrome connects shifts toward self-fertilization with floral display or architecture [9]. Pollination syndromes connect combinations of colour, symmetry, depth and other features with potential visitor interactions [10,11]. We ask whether floral associations with isolation extend beyond those statistically accounted for by recorded reproductive traits, and whether joint states reveal structure beyond marginal frequencies. Comparing joint states, functional diversity, source-relative composition and held-out predictions distinguishes dimensions of assemblage organization. Conditional associations are not causal mediation and may reflect source composition, lineage representation and unmeasured traits.

Contemporary pollen limitation supplies a functional context. Pollen-addition experiments quantify the reproductive gain from supplementation, integrating pollen quantity and quality, mate availability and pollinator service [12,13]. The global GloPL database provides geographically distributed observations [14,15], and previous analyses linked reproductive mode and floral generalization to pollen limitation [16,17]. Continental coastline distance describes a different gradient from within-range position [18]. Exact-species trait comparisons examine whether the traits represented in isolated floras have functional associations consistent with reproductive constraints.

We compare seven reproductive, colour and structural traits across four geographic regions using GBIF-observed island floras. H1 identifies recurrent and region-dependent associations with isolation. H2 examines additional floral associations after reproductive conditioning; exploratory extensions characterize candidate-mainland contrasts, joint composition, diversity and taxonomic prediction. H3 evaluates geographical associations with pollen limitation, and H4 examines post-hoc associations of island-related traits with current limitation in exact-species comparisons. These complementary analyses address assemblage composition and reproductive function, not a historical causal sequence.

## Materials and Methods

### Global island plant database

We used a corrected global analysis universe of **8,264 island units**. Candidate units originated from GSHHG 2.3.7 high-resolution island geometry [19]. A geography audit identified one continental split component that had been retained as an island; excluding it yielded the corrected 8,264-unit universe and a broad H1 union of 4,379 islands. The trait database retained the same taxonomic and provenance structure, containing 106,295 accepted angiosperm species.

Observed island floras were assembled from Global Biodiversity Information Facility (GBIF) occurrence records assigned to island units. The original acquisition campaign used 103 spatial-block downloads, with exact-polygon assignment and global deduplication. All 103 recorded download DOIs are listed in electronic supplementary material, table S14 (Appendix S14). These are reports of presence, not standardized absence or abundance measurements. Trait evidence was assembled source by source from floras, monographs, public trait resources and primary literature. Every accepted record retained source provenance. Species-direct high- and medium-confidence evidence had priority, while validated lower-confidence evidence was used only where direct evidence was unavailable. Missing trait information was retained as missing rather than converted to trait absence, and family-level inference was not used as a general fill rule.

The final trait dataset contained 222,688 resolved cells of 318,885 possible species-by-axis cells (69.83%) across three raw evidence axes: flower colour, floral structural complexity and reproductive assurance. The broad all-analysis-eligible evidence scope was used as the primary plant analysis, with species-direct high/medium evidence retained as a Direct-only sensitivity.

The primary H1 sampling frame deliberately retained all observed island-flora records, irrespective of floristic origin, to avoid discarding the majority of records whose origin status was unresolved. Among 1,039,757 island-by-species records in the analysis ledger, 150,531 were source-backed native, 19,442 were source-backed introduced and 869,784 (83.65%) had unresolved origin status. The all-observed analysis therefore estimates trait composition in the contemporary observed flora; it is not, by itself, an analysis of native colonization or in-situ evolution. WCVP regional-native compatibility is the sole active floristic-origin sensitivity.

Because those strict subsets were severely support-limited, we additionally performed a regional-native compatibility sensitivity using the World Checklist of Vascular Plants (WCVP; [20]). Accepted species were exact-matched to the WCVP bulk names table, and native distributions were read at TDWG level 3. An unresolved island-by-species record was upgraded to regional-native-compatible only when the focal island mapped unambiguously to one TDWG level-3 unit and WCVP listed that accepted species as native in the same unit. Source-backed introduced records were never overwritten. The WCVP archive used for this replay had SHA-256 `d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa`. This procedure establishes regional native compatibility rather than exact island-level nativeness. The earlier complementary-origin and TDWG-area analyses are archived provenance diagnostics and are not included as additional active flora partitions in this replay.

### Geographic isolation and covariates

The primary geographic exposure is the minimum separation between island and continental coastlines measured on a mean-radius sphere (R = 6371.0088 km). Island and continental geometries were taken from the same GSHHG 2.3.7 high-resolution archive. Continental siblings were reconstructed before distance calculation, artificial dateline split edges were omitted, and distance was calculated as the minimum minor-great-circle arc separation between coastline segments. This is a spherical coastline distance, not a WGS84 ellipsoidal distance.

The geography audit identified 1,113 broad-H1 islands that had been assigned spurious zero distance when GSHHG island polygons were compared with a coarser Natural Earth continental geometry. Under the source-matched coastline metric, all 1,113 have positive distance. This correction is a post-hoc measurement repair selected as the primary submission baseline, not a new prospective confirmation.

Plant models used standardized log distance, log island area and climate PC1-PC4. The archived environmental acquisition code used WorldClim 2.1 at 10 arc-minute resolution (1970–2000 climate normals [21]), with deterministic interior polygon sampling (up to 64 points per island, representative-point fallback), island medians of BIO1, BIO4, BIO5, BIO6, BIO12, BIO15, BIO18, BIO19 and elevation, and four principal components fitted on complete islands from the standardised environmental variables. Appendix S14 documents the source and processing chain; the original raster bytes have not been reverified. Spatial dependence was addressed with spatial-block cluster-robust covariance. Distance is interpreted as a composite gradient of source separation, connectivity and colonization opportunity rather than as a randomized treatment.

Four predeclared geographic replication strata were analysed separately: northern mid-latitude, northern high-latitude, tropical and southern extratropical islands. These strata were used to assess recurrence of response structure, not to require identical coefficients among regions.

For GloPL, geographic exposure was recomputed from each site's coordinates against the same continental geometry. Sites lying on seeded continental land were assigned zero distance; 996 of 1,248 sites are true continental zeros and remain zero in the corrected baseline.

### H1: seven separate trait responses

The primary analysis is broad contemporary island flora with All evidence. Each of seven binary traits is fitted separately in each of four regions by beta-binomial logit regression, adjusting for standardized corrected log isolation, log island area and climate PC1–4. Reproduction, colour and structure are labels, not aggregate scores. Spatial-block sandwich standard errors use a finite-cluster t reference with G−1 degrees of freedom and pointwise 95% intervals. All individual p values are two-sided and unadjusted; no Holm correction is applied. This final inferential specification was selected retrospectively on 4 October 2026 after comparison of alternatives and was not preregistered. Individual significance does not establish family-wise significance or formal differences between regional slopes.

WCVP regional-native-compatible flora is the sole active origin sensitivity; Direct-only is a separate evidence-quality sensitivity. Both use the identical model and inference rule. WCVP compatibility retains existing source-native records and upgrades unresolved records only under accepted TDWG-L3 native-range compatibility; introduced records are not overwritten. This establishes regional compatibility rather than exact focal-island nativity. H2–H4 and their previously defined functional covariates are unchanged.

A post-hoc extension tested paired, single-state species-Direct symmetry and depth records. Within each island, we contrasted radial prevalence among deep versus shallow/open flowers, requiring ≥5 species per depth group, and estimated the difference's slope against the same log-isolation exposure using equal-island regression with area, climate, carrier count and coverage. Eight regional contrast slots received Holm adjustment. We decomposed the difference into its two depth-specific slopes and assessed High-only, literal-native and joint genus/geography reweighting sensitivities (Appendix S8). Post-hoc diagnostics compared local genus-margin expectations with held-block, species-disjoint genus-profile predictions. Unique donor species provided smoothed four-cell trait probabilities; the observed target genus roster and its species counts supplied mixture weights. Donor-supported and unsupported residual components were assessed by evaluation-only replacement of predicted cell proportions (Appendix S8.7–S8.9).

### H1 extension: candidate mainland composition

We compared species-level Direct states in the project's observed island floras with candidate mainland native floras from GIFT ([22]; Appendix S9). These are geographic reference pools, not identified ancestors or GIFT island checklists. Geographic nearest-five and geographically filtered climate-nearest pools, inclusive and focal-name-excluded donors, and source and spatial-block weighting follow each archived exploratory design. For reproductive strategy, common carriers had both compatibility and mating-system states plus the required morphology; equal samples of 20 species per side yielded the difference between two island-minus-source contrasts. For paired morphology, we distinguished joint prevalence from symmetry conditional on depth and partitioned joint differences into marginal and covariance components. Eligibility and origin/grade sensitivities differ among comparisons.

### H2: separating reproductive assurance from additional floral change

We first defined a species-level reproductive-assurance score, `selfing_core`, using self-incompatibility/compatibility, mating system and autonomous-selfing capacity only. Flower colour, form, symmetry, tube depth and flower size were excluded from this score.

The reproductive-assurance response was evaluated as:

`selfing_core ~ isolation + island area + climate`.

We then asked whether floral responses persisted after reproductive assurance was conditioned on:

`plain_colour ~ isolation + selfing_core + island area + climate`

and

`generalized_accessible ~ isolation + selfing_core + island area + climate`.

The `generalized_accessible` score summarizes open/generalized floral form, actinomorphy and shallow/open tube depth. Persistence of an isolation coefficient after adjustment for `selfing_core` was interpreted as evidence that the floral response is not reducible to measured reproductive assurance. This is a conditional decomposition rather than a formal causal mediation analysis.

As a reliability sensitivity to incomplete mediator measurement, we rebuilt the Direct-only `selfing_core` score using only species for which self-incompatibility/compatibility, mating system and autonomous-selfing capacity were all observed and informative. This complete-three-component score was available for 564 Direct-only species and produced island-level scores on 2,610 islands before model covariate filtering. We then refitted the same `generalized_accessible ~ isolation + selfing_core + island area + climate` model. This sensitivity tests whether missing selfing components explain the conditional accessibility signal; it is not a formal errors-in-variables correction.

To avoid assigning plants to named pollinator syndromes from a single composite score, we additionally analysed raw reported colour states and raw architecture. Five colour states were analysed after adjustment for `selfing_core`: white, red/pink, yellow/orange, blue/purple and green/brown/inconspicuous. We then tested raw colour × floral-form and colour × tube-depth combinations both as joint prevalence and as conditional architecture given colour. These analyses evaluate display-architecture reorganization but do not identify realized pollinator identity.

For the tropical paired-trait response we compared identical island masks before and after adjusting for the original Direct selfing_core or separate reproductive traits, using whole-flora means or the reproductive-known subset of morphology carriers. Holm adjustment retained all eight planned score/roster slots per evidence scope. Repeated genus contributions to both trait aggregates were reweighted coherently with spatial blocks; these ranges are sensitivity distributions, not confidence intervals (Appendix S8).

### H2 extension: functional assembly and taxonomic dependence

On endpoint-specific, single-state Direct carriers, we evaluated marginal and joint nominal Rao diversity (under each archived with- or without-replacement definition), mutual information and Hamming-neighbourhood coverage of rare versus common recorded profiles. Fixed species and genus counts and common genus identities distinguish richness from taxonomic representation. Corrected-isolation regressions assessed measured coverage and reproductive conditioning; coherent whole-profile genus exchanges retained repeated species assignments. Source-relative repertoire comparisons used expected profile occupancy in matched finite samples, separating within-roster sampling mismatch from squared between-roster occupancy differences. Hierarchical with-replacement categorical diversity separated local alpha, within-group beta, between-group beta and gamma; matched-size and first-ranked versus pooled source analyses tested reference sensitivity. These post-hoc analyses retain their original cohorts, corrections, nulls and unsupported panels (Appendices S10–S12), not independent tests of evolutionary change. Additional held-block joint-profile comparisons use identical predicted marginal trait probabilities and recorded genus composition; a separate publisher-data diagnostic uses GIFT native checklists, NHM floral trait data [23], and published floral symmetry data [24,25], with source-specific coding and support gates (Appendix S13).

### H3: experimental pollen limitation

We used the version-pinned GloPL database of pollen-supplementation experiments [14,15]. Pollen limitation was represented by the log response ratio of reproduction after supplemental pollen addition to reproduction under natural pollen receipt; positive values therefore indicate that reproduction increases when pollen is added.

Across 2,969 experimental rows (1,408 measurement cells; 1,248 sites; 919 publications), repeated measurements were aggregated by publication, coordinate and measurement. Each publication had total weight one. The primary model related pollen limitation to standardized corrected log distance, adjusting for geographic context and experimental conditions, with publication-cluster-robust uncertainty.

With 996 of 1,248 GloPL sites correctly assigned continental zero distance, we report the full-sample gradient and a post-hoc offshore gradient restricted to positive-distance measurements. Each model standardizes log distance within its own analytic sample, so coefficient magnitudes cannot be directly compared; positive-distance sites are not independently verified island sites. The offshore fit tests a continuous gradient beyond a mainland/offshore contrast. Binary mainland/offshore, leave-one-publication-out and measurement-definition checks remain in Supplementary Table S5. These are robustness analyses, not separate confirmations. Pollen addition measures reproductive constraint, not pollinator abundance, richness, visitation or decline.

### H4: functional bridge from H2 traits to current pollen limitation

H4 was an explicitly post-hoc functional triangulation analysis. Species in the H2 trait dataset were exact-matched to GloPL species after only case normalization and underscore/space normalization; synonym rescue and genus fallback were not used.

The primary H4 predictors were the literal Direct-only species-level H2 scores used in the plant analysis: `selfing_core` and `generalized_accessible`. Both are soft-membership scores scaled from 0 to 1, with higher values representing stronger concordance with reproductive assurance or generalized accessibility, respectively. Missing component traits were not coded as zero.

For each H2 score, we fitted:

`pollen limitation ~ H2 trait score + standardized distance + geographic context + measurement conditions`.

Each publication again received total weight one and uncertainty was publication-cluster robust. A negative H2-score coefficient indicates that species expressing the island-associated trait state more strongly tend to experience lower current experimental pollen limitation, conditional on geographic distance and measured study structure.

We also retained atomic-trait sensitivities. Because the global colour response was geographically heterogeneous and lacked a single directional functional prediction, colour was not promoted into the global H4 bridge.

## Results

### H1: recurrent reproductive responses with regional floral differences

All 112 fits converged. Primary All evidence supports 17 of 28 individual associations at nominal two-sided P < 0.05. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted P values are reported in Supplementary Table S2.

The exploratory tropical paired-trait contrast was positive (257 islands, 718 species; slope 0.02762, 95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221). Radial prevalence increased among deep flowers (+0.01988) but decreased among shallow/open flowers (−0.00774). The deep component and paired difference retained positive joint genus/geography sensitivity ranges; the shallow component did not. High-only (62 islands) did not reproduce the contrast; literal-native support was insufficient (44 islands). Thus this is a documented tropical assemblage response, not a demonstrated cross-region difference (Figure S8; Tables S8a,c,d). Local genus margins reproduced the slope exactly, but no genus–grade stratum supported a coherent joint-variation test. Held-out non-tropical genus profiles improved conditional-contrast RMSE (0.251 to 0.160), yet predicted a slope of only 0.00397; other tropical donors gave 0.00371. Residual accounting assigned positive components to both donor-supported and unsupported genera (Appendix S8.7–S8.9).

Candidate-mainland comparisons add a distinct reproductive contrast. On identical trait-known carrier sets in 606 northern-midlatitude islands, the source-relative mating-system selfing contrast exceeded the compatibility contrast by 0.06981 (block interval 0.04827–0.09228); the difference was also positive for 45 strict recorded-native islands (0.06057, 0.01080–0.10930). Absolute compatibility contrasts reversed across origin scopes. In 666 tropical islands, radial–deep joint prevalence exceeded candidate mainland pools by 10.99 percentage points, whereas bilateral–deep prevalence was lower by 1.37 points; the 96-island literal-native subset had the same raw directions (+12.63, −6.58 points). A later regional genus-grade null family did not support residual effects after correction. Conditional prevalence and joint prevalence also depended on depth eligibility and donor definitions (Appendix S9). These are source comparisons, not further isolation slopes.

### H2: floral accessibility is not reducible to reproductive assurance

The `selfing_core` isolation slope was positive in all four regions in the primary analysis, although nominal support remained concentrated in the tropical and southern strata.

After conditioning on `selfing_core`, the isolation coefficient for `generalized_accessible` remained positive in all four primary strata. With finite-cluster t references and the retained eight-test BH family, q-values were 0.1764 in northern mid-latitudes, 0.00243 in northern high latitudes, 0.01913 in the tropics and 0.2977 in southern extratropical islands. Thus the primary evidence for a selfing-adjusted accessibility response is strongest in northern high latitudes and the tropics. In the Direct-only sensitivity, the tropical accessibility estimate remained nominally positive (finite-cluster p = 0.0475) but did not survive FDR correction (q = 0.1267); it is therefore not treated as a replicated FDR-supported result.

The complete-three-component Direct-only sensitivity reduced the selfing mediator to 564 species but retained a positive isolation coefficient for `generalized_accessible` in all four regions. FDR-adjusted q-values were 0.0508 in northern mid-latitudes, 0.0376 in northern high latitudes, 0.0376 in the tropics and 0.2706 in southern extratropical islands. The corresponding fitted island counts were 1,725, 221, 438 and 157. Thus the conditional accessibility signal in northern high latitudes and the tropics persists when every species contributing to the reproductive-assurance score has all three selfing components directly observed, which weakens a missing-component explanation without eliminating general measurement-error concerns.

Colour responses remained more heterogeneous. Southern adjusted plain colour remained supported after finite-cluster correction (q = 0.00243 in all-analysis and 1.8 × 10^-5 in Direct-only). Raw colour, architecture and colour-conditioned architecture analyses showed region-specific response patterns, including negative northern-high-latitude blue/purple architecture associations and a positive tropical Direct yellow/orange × butterfly/deep-tube pattern. These raw pattern analyses are descriptive and do not establish realized pollinator identity.

The corrected H2 results therefore support a partially separable floral response: accessibility estimates remained positive after reproductive-assurance adjustment in all four regions, but FDR support was concentrated in northern high latitudes and the tropics. The strength and detailed form of the additional floral response are geographically contingent (Figure 5).

On 244 matched tropical islands, adjustment for whole-flora selfing_core reduced the paired slope from 0.02796 to 0.01967 (Holm p = 0.00361); its joint genus/geography range crossed zero. Four separate SC/autonomy adjustments retained positive contrasts under joint reweighting, including reproductive-known morphology-carrier subsets (188 and 106 islands; adjusted slopes 0.02463 and 0.02089). The additional response is not absorbed by these measured atomic reproductive traits, although High-only and native robustness remain unresolved (Figure S8; Table S8b).

Exploratory functional-space analyses further distinguished composition from diversity. Relative to candidate mainland pools, northern-midlatitude floras had lower marginal and joint nominal Rao Q (−0.02571 and −0.01420; 743 islands). Tropical rare-minus-common profile coverage was lower even at equal 15 species and genera (−0.03669; 106 islands); a separate identical-five-genus cohort did not retain a negative contrast. Under corrected isolation and coverage adjustment, northern mutual information increased (+0.02003, BY q = 0.02353; 742 islands) and tropical marginal Q decreased (−0.01108, q = 0.00850; 105 islands). These directions persisted after same-morphology-roster reproductive adjustment, but baseline slopes lacked BY support and coherent genus-null tests did not support the focal residuals (Appendix S10).

Matched-size repertoire mismatch with candidate sources was greater in tropical than northern floras for colour–form and symmetry–depth (+0.13458 and +0.12907). All four original primary genus-grade tests were unsupported. A subsequent sampling-baseline partition yielded a positive symmetry–depth systematic-distance regional residual (+0.01296, Holm p = 0.028 within two post-result endpoints), without native or High-only confirmation. Hierarchical diversity offsets between alpha and beta changed when sampling size and pooled versus first-ranked references were controlled. Four-axis and six-pair primary null families were unsupported, and requiring complete morphology reversed the broad tropical joint architecture contrast. Thus neither uniform contraction nor a robust change in trait coupling was established (Appendices S10–S11). In strict Direct matched-marginal holdouts, joint profiles improved both prediction scores in 13/19 estimable panels but association-slope error in only 9/19 (Appendix S13). Direct animal-channel tests did not identify a mechanism (Appendix S12).

### H3: independent pollen-limitation context for island isolation

Across 2,969 experiments, pollen limitation increased with corrected isolation (**β = 0.09191, SE = 0.03806; finite-publication two-sided p = 0.01594**). The post-hoc offshore-only gradient was also positive (**276 cells; 153 publications; 252 sites**; **β = 0.22031, SE = 0.09704; finite-publication p = 0.02459**; Figure 6A). Both slopes are positive, but their magnitudes are not directly comparable because distance was standardized separately.

The binary mainland/offshore indicator was unsupported; all 153 offshore leave-one-publication-out slopes were positive. Measurement-definition sensitivities were mixed, including an unsupported supplemental-only subset (Supplementary Table S5; Figure S5). These associations support possible pollen-supply constraints, not fewer pollinators or historical decline.

### H4: island-associated response traits are linked to lower current pollen limitation

At the atomic-trait level, autonomous selfing provided the strongest functional association. This contrast has a direct reproductive-assurance prediction: a plant capable of setting seed through autonomous self-pollination can gain less from experimentally added external pollen than a plant requiring pollen delivery. Species with autonomous or delayed selfing had lower current pollen limitation after adjustment for distance, broad context and measurement structure (beta = -0.44492, finite-publication p = 4.85 × 10^-8). The direction remained negative in supplemental-only and within-publication analyses (Supplementary Information). This is positive functional evidence, but autonomous-selfing capacity was not experimentally assigned, so it cannot establish that selfing evolved in response to island isolation. Actinomorphy was also strongly negative (beta = -0.38076, finite-publication p = 1.47 × 10^-5), generalized form was weaker but supported (beta = -0.18448, finite-publication p = 0.04543), and self-compatibility was negative but imprecise (beta = -0.11885, finite-publication p = 0.1502).

The literal H2-to-H4 bridge gave the same overall interpretation. The Direct-only `selfing_core` score matched 455 GloPL species across 409 publications and was negatively associated with current pollen limitation (**beta = -0.29830, SE = 0.10352, finite-publication p = 0.00417**). The association remained supported in the no-zero-constant sensitivity, whereas the supplemental-only subset remained negative but unsupported (finite-publication p = 0.2907).

The Direct-only `generalized_accessible` score matched 143 GloPL species across 143 publications. Higher accessibility was associated with lower current pollen limitation (**beta = -0.29566, SE = 0.12896, finite-publication p = 0.02334**). The supplemental-only sensitivity was also negative (finite-publication p = 0.04239), and the no-zero-constant sensitivity remained supported (p = 0.02082).

Thus the same two response families enriched along the island-isolation gradient are associated, in exact-species overlap, with lower current pollen limitation (Figure 6B-C). This functional alignment does not establish that historical pollen limitation caused the observed trait distributions.

A further exact-species symmetry-by-depth H4 comparison failed all four support gates before model fitting (32 global, eight tropical matched species). The original H4 score bridge therefore does not test the new combination-specific response (Table S8e).

## Discussion

### Recurrent reproductive traits provide a common dimension of island assembly

Self-compatibility increased with isolation in each of the four regional broad All analyses, and the direction and nominal support recurred in WCVP-compatible floras. This extends the established association between island occurrence and reproductive filtering to a continuous separation gradient in recorded assemblages [1,3,4,6]. Compatible self-fertilization is possible without necessarily removing dependence on pollen delivery. The greater source-relative representation of selfing mating systems than compatibility on matched northern-midlatitude carriers further illustrates that these reproductive dimensions contain different information. Their interpretation is at the assemblage level rather than a transition between breeding systems within a lineage.

### Regionally contingent floral assembly is expressed in trait combinations

Reproductive-adjusted accessibility associations in northern high latitudes and the tropics suggest that recorded reproductive traits alone do not exhaust the geographical organization of floral phenotype. This complements the selfing syndrome. In tropical floras, the higher representation of radial–deep combinations relative to candidate mainland pools and the depth-dependent symmetry association with isolation illustrate multidimensional assembly: an apparently generalizing state can occur together with a deep tube. The implications of a single state depend on the traits with which it occurs. Symmetry, tube length, floral rewards and orientation can jointly influence visits [26,27,28]. These combinations motivate hypotheses about visitor interactions rather than assignments of effective pollinators.

Northern-midlatitude source-relative diversity, tropical representation of rare profiles and regional repertoire mismatch illustrate different dimensions of functional structure. The rare-profile comparison highlights the potential importance of genus identity as well as richness. Together with reference and sampling-size analyses, these comparisons motivate separate treatment of marginal and joint diversity, profile representation and reference dependence in functional island biogeography [29]. Floral syndromes are best considered combinations of traits rather than a universal ordered scale from specialized to generalized flowers [10,11].

Held-out predictions illustrate the value of trait combinations. With identical genus counts and predicted marginal probabilities, incorporating joint probabilities improved both prediction scores for many trait pairs. For colour–symmetry, the improvement recurred in four regions under strict Direct evidence, with partial corroboration from separately published trait and checklist data. Much of this gain was recoverable from a pooled donor association; genus-specific profiles added information in numerous comparisons. The matched-fallback analysis further distinguished common within-genus association from genus-specific profiles (Appendix S13). Composition skill was more consistent than slope recovery, distinguishing information about assemblage structure from information about geographical response.

### Contemporary pollen limitation connects composition with reproductive function

The positive isolation association in GloPL, including the offshore-only model, provides a complementary ecological context for the recurrent reproductive and contingent floral patterns. Continental separation captures an exposure distinct from within-range position [18]. Reproductive constraints can reflect altered interactions as well as availability of pollen donors and visitors [30,31,32].

The exact-species H4 associations link the two trait families to contemporary reproductive outcomes. Autonomous selfing had the clearest atomic association with lower pollen limitation, consistent with reproductive autonomy reducing the gain from supplementation. Actinomorphy, generalized form and the accessibility score also showed negative associations, complementing prior trait–limitation studies [16,17]. Thus H1–H2 describe composition, H3 a geographical reproductive-constraint association and H4 functional alignment (Figure 3). This framework connects reproductive function and multidimensional floral assembly without establishing historical selection or pollinator replacement.

### Scope and limitations

Recorded floras and species-level traits do not distinguish lineage sorting, founder variation and local evolution. Candidate mainland pools are contemporary references, not ancestral populations. GBIF records are opportunistic presences, not abundance or complete inventories; effort, digitization, taxonomic interest and coordinate uncertainty may vary with isolation [33,34]. Spatial adjustment does not remove these biases. Trait coverage of 69.83% is uneven among endpoints, and origin remains unresolved for 83.65% of island-by-species records; WCVP indicates regional compatibility rather than island nativeness.

H1 tests retrospective pointwise associations, not differences in regional recurrence between trait families. Matched-carrier comparisons did not establish such a difference. Tropical conditional architecture and several functional-space results were sensitive to evidence grade, taxonomic nulls and reference construction; H2 tropical Direct-only support depended on the reproductive conditioning definition. Adverse, unsupported and insufficient-support results remain in the corresponding supplementary tables. Joint-profile prediction uses known target genera, and external datasets may share source descriptions. H3 and H4 use the same GloPL source, with mixed measurement-definition sensitivities and limited support for combination-specific functional tests. The results support comparative and functional interpretation rather than direct evidence of historical pollinator loss, causal buffering or adaptive evolution.

## Conclusion

Island isolation is associated with recurrent self-compatibility and regionally contingent floral assembly. Joint trait profiles add information about functional composition beyond individual frequencies, while contemporary pollen limitation and trait–limitation associations provide a reproductive context. These results motivate a multidimensional view of the island syndrome that considers reproductive strategies and floral combinations together.

## References

1. Baker HG 1955 Self-compatibility and establishment after ‘long-distance’ dispersal. *Evolution*, 9, 347–349. (doi:10.1111/j.1558-5646.1955.tb01544.x).

2. Cheptou PO 2012 Clarifying Baker's Law. *Ann. Bot.*, 109, 633–641. (doi:10.1093/aob/mcr127).

3. Pannell JR, Auld JR, Brandvain Y, Burd M, Busch JW, Cheptou PO, Conner JK, Goldberg EE, Grant AG, Grossenbacher DL et al. 2015 The scope of Baker's law. *New Phytol.*, 208, 656–667. (doi:10.1111/nph.13539).

4. Grossenbacher DL, Brandvain Y, Auld JR, Burd M, Cheptou PO, Conner JK, Grant AG, Hovick SM, Pannell JR, Pauw A et al. 2017 Self-compatibility is over-represented on islands. *New Phytol.*, 215, 469–478. (doi:10.1111/nph.14534).

5. Razanajatovo M, van Kleunen M, Kreft H, Dawson W, Essl F, Pergl J, Pyšek P, Winter M, Weigelt P 2019 Autofertility and self-compatibility moderately benefit island colonization of plants. *Glob. Ecol. Biogeogr.*, 28, 341–352. (doi:10.1111/geb.12854).

6. Zell AN, Miranda CH, Grady EL, Grossenbacher DL, Igić B 2025 Island colonization in flowering plants is determined by the interplay of breeding system, lifespan, floral symmetry, and arrival opportunity. *New Phytol.*, 245, 420–432. (doi:10.1111/nph.20234).

7. Delavaux CS, Crowther TW, Bever JD, Weigelt P, Gora EM 2024 Mutualisms weaken the latitudinal diversity gradient among oceanic islands. *Nature*, 627, 335–339. (doi:10.1038/s41586-024-07110-y).

8. Hetherington-Rauth MC, Johnson MTJ 2020 Floral trait evolution of angiosperms on Pacific islands. *Am. Nat.*, 196, 87–100. (doi:10.1086/709018).

9. Sicard A, Lenhard M 2011 The selfing syndrome: a model for studying the genetic and evolutionary basis of morphological adaptation in plants. *Ann. Bot.*, 107, 1433–1443. (doi:10.1093/aob/mcr023).

10. Fenster CB, Armbruster WS, Wilson P, Dudash MR, Thomson JD 2004 Pollination syndromes and floral specialization. *Annu. Rev. Ecol. Evol. Syst.*, 35, 375–403. (doi:10.1146/annurev.ecolsys.34.011802.132347).

11. Rosas-Guerrero V, Aguilar R, Martén-Rodríguez S, Ashworth L, Lopezaraiza-Mikel M, Bastida JM, Quesada M 2014 A quantitative review of pollination syndromes: do floral traits predict effective pollinators? *Ecol. Lett.*, 17, 388–400. (doi:10.1111/ele.12224).

12. Knight TM, Steets JA, Vamosi JC, Mazer SJ, Burd M, Campbell DR, Dudash MR, Johnston MO, Mitchell RJ, Ashman TL 2005 Pollen limitation of plant reproduction: pattern and process. *Annu. Rev. Ecol. Evol. Syst.*, 36, 467–497. (doi:10.1146/annurev.ecolsys.36.102403.115320).

13. Harder LD, Aizen MA 2010 Floral adaptation and diversification under pollen limitation. *Philos. Trans. R. Soc. B*, 365, 529–543. (doi:10.1098/rstb.2009.0226).

14. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 Data from: GloPL, a global data base on pollen limitation of plant reproduction. Dryad Digital Repository. (doi:10.5061/dryad.dt437).

15. Bennett JM, Steets JA, Burns JH, Durka W, Vamosi JC, Arceo-Gómez G, Burd M, Burkle LA, Ellis AG, Freitas L et al. 2018 GloPL, a global data base on pollen limitation of plant reproduction. *Sci. Data*, 5, 180249. (doi:10.1038/sdata.2018.249).

16. Burns JH, Bennett JM, Li J, Xia J, Arceo-Gómez G, Burd M, Burkle LA, Durka W, Ellis AG, Freitas L et al. 2019 Plant traits moderate pollen limitation of introduced and native plants: a phylogenetic meta-analysis of global scale. *New Phytol.*, 223, 2063–2075. (doi:10.1111/nph.15935).

17. Bennett JM, Steets JA, Burns JH, Burkle LA, Vamosi JC, Wolowski M, Arceo-Gómez G, Burd M, Durka W, Ellis AG et al. 2020 Land use and pollinator dependency drives global patterns of pollen limitation in the Anthropocene. *Nat. Commun.*, 11, 3999. (doi:10.1038/s41467-020-17751-y).

18. Dawson-Glass E, Hargreaves AL 2022 Does pollen limitation limit plant ranges? Evidence and implications. *Philos. Trans. R. Soc. B*, 377, 20210014. (doi:10.1098/rstb.2021.0014).

19. Wessel P, Smith WHF. 1996 A global, self-consistent, hierarchical, high-resolution shoreline database. *J. Geophys. Res. Solid Earth* 101, 8741–8743. (doi:10.1029/96JB00104).

20. Govaerts R, Nic Lughadha E, Black N, Turner R, Paton A 2021 The World Checklist of Vascular Plants, a continuously updated resource for exploring global plant diversity. *Sci. Data*, 8, 215. (doi:10.1038/s41597-021-00997-6).

21. Fick SE, Hijmans RJ. 2017 WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *Int. J. Climatol.* 37, 4302–4315. (doi:10.1002/joc.5086).

22. Weigelt P, König C, Kreft H 2020 GIFT – A Global Inventory of Floras and Traits for macroecology and biogeography. *J. Biogeogr.*, 47, 16–43. (doi:10.1111/jbi.13623).

23. Araujo AC, Hartley B, Brummit N. 2026 Angiosperm functional traits extracted from botanical descriptions [dataset]. Natural History Museum. (doi:10.5519/p3dm31kc).

24. Wang Y, Luo A, Lyu T, Dimitrov D, Liu Y, Li Y, Xu X, Freckleton RP, Hao Z, Wang Z. 2023 Global distribution and evolutionary transitions of floral symmetry in angiosperms. *Sci. Adv.* 9, eadg2555. (doi:10.1126/sciadv.adg2555).

25. Wang Y, Luo A, Lyv T, Dimitrov D, Liu Y, Li Y, Xu X, Freckleton R, Hao Z, Wang Z. 2023 Global distribution and evolutionary transitions of floral symmetry in angiosperms [dataset, 27 June 2023 version]. Dryad Digital Repository. (doi:10.5061/dryad.ghx3ffbrh).

26. Trethowan LA, Jennings L, Bramley G, Briggs M, Clark R, Dawson S, Fontaine M, Heatubun C, Lewis G, Lucas E et al. 2024 Island area, isolation and climate effects upon flower traits in a megadiverse archipelago. *J. Biogeogr.*, 51, 1659–1669. (doi:10.1111/jbi.14751).

27. Keasar T, Bodner L 2025 Do flowers with specialized morphologies produce more nectar and pollen? *Am. J. Bot.*, 112, e70125. (doi:10.1002/ajb2.70125).

28. Jirgal N, Ohashi K 2023 Effects of floral symmetry and orientation on the consistency of pollinator entry angle. *Sci. Nat.*, 110, 19. (doi:10.1007/s00114-023-01845-w).

29. Schrader J, Wright IJ, Kreft H, Westoby M 2021 A roadmap to plant functional island biogeography. *Biol. Rev.*, 96, 2851–2870. (doi:10.1111/brv.12782).

30. Traveset A, Tur C, Trøjelsgaard K, Heleno R, Castro-Urgal R, Olesen JM 2016 Global patterns of mainland and insular pollination networks. *Glob. Ecol. Biogeogr.*, 25, 880–890. (doi:10.1111/geb.12362).

31. Hiraiwa MK, Ushimaru A 2017 Low functional diversity promotes niche changes in natural island pollinator communities. *Proc. R. Soc. B*, 284, 20162218. (doi:10.1098/rspb.2016.2218).

32. Hiraiwa MK, Ushimaru A 2024 Loss of functional diversity rather than species diversity of pollinators decreases community-wide trait matching and pollination function. *Funct. Ecol.*, 38, 1296–1308. (doi:10.1111/1365-2435.14527).

33. Meyer C, Weigelt P, Kreft H 2016 Multidimensional biases, gaps and uncertainties in global plant occurrence information. *Ecol. Lett.*, 19, 992–1006. (doi:10.1111/ele.12624).

34. Daru BH, Park DS, Primack RB, Willis CG, Barrington DS, Whitfeld TJS, Seidler TG, Sweeney PW, Foster DR, Ellison AM et al. 2018 Widespread sampling biases in herbaria revealed from large-scale digitization. *New Phytol.*, 217, 939–955. (doi:10.1111/nph.14855).

## Data and Code Availability Statement — double-anonymous review draft

The references and provenance records identify the occurrence, geographical and pollen-addition datasets. Of the 222,688 resolved species-by-trait-axis cells used in the analysis, 46,274 are authorized for redistribution in a deposited derivative. Of the remaining 176,414 cells, 176,413 await source-specific rights review and one awaits semantic review. The public derivative contains 1,382 of the 48,497 resolved reproductive-assurance cells. The 22 aggregate CSVs and accompanying checks allow readers to verify reported results and their provenance. Refitting the models requires the underlying observations. Some original inputs for replaying the WCVP regional-native sensitivity are currently unavailable. The anonymous reviewer-access route and permanent software and results DOI are PENDING. We are seeking editorial guidance on access to source-specific records.
