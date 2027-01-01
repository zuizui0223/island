# Supplementary information

## Reproductive assurance increases with island isolation while floral architecture diverges across regions

Sections S1–S2 document the geographic sampling frame, target species and resolved trait-axis evidence. S3 evaluates recurrent reproductive assurance and individual floral responses; S4 develops the regional architecture and tropical reassembly findings. S5 and S6 link the measured trait dimensions to pollen limitation and the pollinator-community context. S7 provides data access and the figure gallery. Tables S1–S17 and figures S1–S13 follow SI order; data tables D1–D9 are electronic. The crosswalk in REVIEWER_DATA.zip links current IDs to frozen files. Citations follow the manuscript. Section S4.6 and figure S13 provide the expanded-database North–South contrasts.

# S1. Geographic data and study scope

## S1.1 Island sampling and coastline distances

### Island units

The geographic sampling frame comprises 8,264 island units, after excluding a GSHHG split component of continental Eurasia. Across the seven trait-prevalence outcomes, 4,379 islands entered at least one model.

Using continental coastlines reconstructed from the same GSHHG 2.3.7 high-resolution archive as the island polygons eliminated spurious zero distances for 1,113 islands originally assigned zero by a coarser coastline comparison.

For GloPL, exposure is calculated from study-site coordinates. Of 1,248 unique GloPL sites, 996 lie on seeded continental land and legitimately retain zero distance.

#### Table S1. Data and geography summary

| Quantity | Corrected value |
| --- | --- |
| Global island units | 8,264 |
| Broad trait-prevalence union | 4,379 |
| Accepted angiosperm species | 106,295 |
| Possible species × axis cells | 318,885 |
| Resolved species × axis cells | 222,688 |
| GloPL experimental rows | 2,969 |
| GloPL measurement cells | 1,408 |
| GloPL unique sites | 1,248 |
| GloPL publications | 919 |
| True continental GloPL zero-distance sites | 996 |

## S1.2 Distance algorithm and validation

Isolation is the minimum coastline-to-coastline separation between minor great-circle arcs on a mean-radius sphere (R = 6371.0088 km). Continental siblings are reconstructed before distance calculation and artificial dateline split edges are omitted. Segment indexing uses triangle-inequality pruning followed by exact arc minima.

The numerical validation checks the implementation, not metre-scale accuracy of the coastline source.

## S1.3 Data sources and acquisition

### S1.3.1 GBIF occurrence acquisition

The 103 GBIF spatial-block downloads are documented in the GBIF provenance ledger in the author-side archive (distinct DOIs, keys, submission dates, checksums and counts). Three blocks yielded no retained occurrence rows. The anonymous companion package includes block counts without author-identifying download identifiers. The DOI roster covers the acquisition campaign rather than identifying the contribution of each download to each model row. The species and island counts at successive processing stages are given in S2; original record-level rights and exact row-level reconstruction still require confirmation.

### S1.3.2 Geographic and climatic sources

Island geography uses the GSHHG 2.3.7 high-resolution shapefile archive [25]. The source URL and archive checksum are retained in the complete supplementary record.

Climate and elevation come from the archived acquisition configuration for WorldClim 2.1, 10 arc-minute resolution (1970–2000) [27]. Island summaries use deterministic interior sampling on a 12 × 12 grid (maximum 64 points, representative-point fallback), with medians and 10th/90th percentiles. The configured variables are BIO1, BIO4, BIO5, BIO6, BIO12, BIO15, BIO18, BIO19 and elevation. PCA uses centred and scaled complete-island data, with signs oriented by the largest absolute loading; the four PCs in the archived covariate table are used for the island trait analyses. The original raster bytes and exact PCA reconstruction have not been reverified.

### S1.3.3 External datasets

GloPL [20,21], WCVP [26] and GIFT [28] provide external experimental, floristic-origin and mainland comparison data, respectively. Source-specific access conditions are described in S7.

# S2. Trait database construction and validation

## S2.1 Island floras and evidence interpretation

The island-derived plant species list defines the target universe for trait acquisition (Figure 1c; figure S2).

### Occurrence-based floras

GBIF records establish reported presences, not plant abundance or absence. Recorded assemblages are not complete, equal-effort island inventories; islands without usable records are not treated as trait zeros.

Collection effort, taxonomic interest and identification or coordinate uncertainty can affect observed composition [42,43]. Area, climate and spatial-block uncertainty do not correct unequal detection; the direction and size of residual sampling bias are unknown without independent inventories or repeat surveys.

Among the 1,039,757 island–species records, 150,531 were source-backed native, 19,442 introduced and 869,784 (83.65%) unresolved. The primary analysis retains all recorded origin states. The WCVP sensitivity is described in S3.1.

## S2.2 Species lists, evidence extraction and linkage

We acquired Tracheophyta occurrences in 103 SIMPLE_CSV blocks using island polygons buffered by 2 km and simplified at 500 m for queries. Records were assigned using the exact original polygons, including boundary intersections; duplicate GBIF identifiers were removed globally. The collection manifest reports 4,549 islands with records; the frozen roster has 4,505 unique island IDs, 115,328 accepted vascular-plant names and 1,039,757 unique island–species pairs. These are counts at different processing stages, not a quantified exclusion category.

The island-derived unique species list was then restricted to 106,295 angiosperm targets in 128 shards. The island–species roster was retained for subsequent linkage by accepted species name.

The database records three raw evidence axes: flower colour, floral structural complexity and reproductive assurance.

Trait acquisition used three quality-ordered passes: High (direct species or synonym evidence from literature, floras and structured databases), Medium (direct web descriptions) and Low (genus-by-trait inference for unresolved states). Targeted reacquisition and bulk source integration supplemented these passes. For evidence-locked LLM extraction, versioned prompts and a fixed ontology were applied to archived species-direct text. Each JSONL claim recorded the species, trait, value, source chunk, verbatim supporting quotation and confidence. Validation checked species identity, trait, allowed state, source scope, quotation and hashes. Source-lineage deduplication and conflict resolution preceded evidence-tier selection; model-only claims were distinct from source-backed claims. Earlier species-batch ChatGPT contexts were not retained, so an exact LLM-specific share of the final database cannot be calculated.

The final ledger includes 134,268 Direct species–trait records and 102,932 selected Direct species–axis cells: 55,887 High and 47,045 Medium. The 119,756 Low cells comprise 65,015 validated-rule lineage, 37,409 probabilistic genus and 17,332 trait-specific genus-inferred cells. The validated-rule route used trait-specific support and consensus with species and source-lineage holdouts; the two historical genus layers were not uniformly revalidated. Family and global fallback were excluded.

Of 318,885 possible species × axis cells, 222,688 (69.83%) are resolved and 96,197 remain missing. Direct includes High and Medium evidence; All includes Direct and the selected Low cells. For the trait-prevalence analysis, classifiable states were joined to the island roster by accepted_species with many-to-one validation, deduplicated by island and species, and aggregated to focal-state and classifiable-species counts. Geographic covariates were joined by island_id. For example, 18 self-compatible, four self-incompatible and 20 unclassifiable species give a self-compatible prevalence of 18/22 (81.8%), not 18/42.

The redistribution-authorized derivative contains 46,274 cells. Of the 176,414 remaining cells used in the scientific ledger, 176,413 await source-specific rights review and one awaits semantic review. See S7 for data access and the complete supplementary record for the ledger checksum and source provenance.

# S3. Recurrent reproductive assurance across isolation gradients

## S3.1 Trait-specific responses to isolation

### Seven separate trait responses

The primary analysis uses All evidence in recorded island floras. Seven traits are scored as binary counts: SC versus SI; predominantly_selfing/obligate_selfing versus predominantly_outcrossing; autonomous/delayed versus absent; white/green_brown_inconspicuous versus yellow_orange/red_pink/blue_purple; open_radial/brush_puff/composite_head versus tubular/bell_campanulate/funnel_trumpet/urn_urceolate/bilabiate/salverform/papilionaceous/spurred; actinomorphic versus zygomorphic; and absent_or_open/shallow versus deep. The seven outcomes are modelled separately by region using beta-binomial logit regressions with focal-state counts and classifiable-species denominators, standardised corrected log isolation, log area and climate PC1–4, requiring at least 50 islands per outcome. Spatial-block sandwich standard errors use a finite-cluster t reference (G−1) and pointwise 95% intervals. Tests are two-sided and nominal, with retrospective inference specification. Individual significance does not establish family-wise significance or formal differences between regional slopes.

Two sensitivities use the same model and inference: Direct-only evidence and WCVP regional-native-compatible flora. WCVP compatibility retains source-native records and upgrades unresolved records only when accepted TDWG-L3 native ranges match; introduced records are not overwritten. Regional compatibility does not establish nativity to the focal island.

#### Data table D2. Trait-prevalence model results

Data table D2 in the companion package reports all 112 fits (All/Direct × broad/WCVP × four regions × seven traits), including estimates, finite-cluster intervals and nominal two-sided P values.

### Recurrent reproductive responses and geographically variable floral traits

Seventeen of 28 primary All-evidence associations meet nominal P < 0.05. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123, respectively). Selfing mating system increases in northern mid and high latitudes and the tropics; autonomous selfing increases in northern high latitudes and the tropics. Floral associations vary: generalized form increases in northern midlatitudes, the tropics and southern extratropics; radial symmetry increases in northern high latitudes and the tropics; shallow/open tubes increase in northern high latitudes but decrease in southern extratropics; plain colour increases in southern extratropics.

WCVP-compatible All evidence supports 10/28 associations, including all four self-compatibility slopes, northern-high autonomous selfing, radial symmetry and shallow/open tubes, tropical radial symmetry, and plain colour in the tropics and southern extratropics. Direct evidence supports 15/28 broad and 11/28 WCVP-compatible associations. The southern shallow/open-tube decrease loses nominal support under WCVP restriction. Changes in support can reflect composition and precision as well as origin.

## S3.2 Numerical stability of trait-prevalence estimates

The numerical checks assess recovery of the original model estimates and nominal test decisions, rather than independent biological replication.

Refitting the recovered inputs reproduced all 112 model identities and counts. Strict numerical agreement was obtained for 93 fits; all 111 converged fits retained their original slope signs and nominal decisions. A conditional concentration-boundary sensitivity retained all 112 signs and decisions, with maximum absolute coefficient difference 5.21 × 10⁻⁶. The one initially nonconvergent WCVP All fit for northern-high generalized form remained non-significant (p = 0.05678 versus 0.05731). Full numerical diagnostics are in data table D3 and numerical replay diagnostics of the complete record; strict replay was not achieved for all fits.

## S3.3 Matched-carrier inference

### Regional reproductive and floral recurrence

These post-result analyses complement the main trait and pollen-limitation analyses. For each of twelve fixed reproductive–floral binary trait pairs, use the same documented species per island, equal island weights, identical covariates and the intersection of four regional 5th–95th log-isolation percentile ranges. Require a positive reproductive slope in every region and a negative floral slope with positive paired reproductive-minus-floral slope in at least one region. Apply one-sided intersection–union tests with spatial clustering, Bonferroni over the four candidate opposing regions and Holm across all twelve slots per scope, retaining unestimable slots. Among 60 planned panels, only three exact atomic Direct and three axis-level Direct pairs were estimable in all four regions; all six Holm-adjusted P values equal 1. Self-compatibility slopes were positive in every region in the three complete exact atomic Direct pairs. High-only, literal-native and ≥30-carrier scopes yielded no complete regional pair. Shared genus/geography reweighting was not consistently favorable. This does not demonstrate equivalence or reject the separate trait-prevalence associations.

## S3.4 Tube-depth denominator sensitivity

Tube-depth categories were also analysed on a common denominator (one-vs-rest beta-binomial slopes per regional SD log isolation; Holm adjustment across six tests per evidence scope).

#### Table S2. Tube-depth sensitivity using a common denominator

| Evidence | Region | Islands | Shallow/open beta / Holm p | Intermediate | Deep |
| --- | --- | --- | --- | --- | --- |
| All | north-high | 240 | -.068509 / .301464 | +.124112 / .290139 | -.385370 / .197124 |
| All | southern extra | 213 | -.145058 / .007160 | +.069400 / .065223 | +.163814 / .014159 |
| Direct | north-high | 233 | -.037201 / .643523 | +.098136 / .643523 | -.374801 / .305723 |
| Direct | southern extra | 203 | -.098199 / .162521 | +.026941 / .643523 | +.145557 / .205645 |

The northern-high positive binary response does not recur on the common denominator. Southern Direct slopes retain their directions but lose adjusted support; taxonomy components also lack adjusted support. There was insufficient common latitude and literal-native support, and WCVP-compatible inputs were not available for this sensitivity. See the complete record for all model rows.

## S3.5 Reproductive strategies relative to mainland pools

The mainland comparison uses the candidate GIFT pools described in S4.3. Each island is compared with the five nearest mainland regions; these are potential comparison pools rather than demonstrated ancestral sources.

Use high/medium species-Direct unambiguous compatibility, mating system and autonomous/delayed selfing states. For the common-carrier SC versus mating-system test, retain the same species with both known reproductive states and colour, form and symmetry recorded. Each island and its nearest-five potential mainland pool is sampled at 20 species, without replacement, in 20 replicates. Each draw supplies both reproductive fractions; subtract source from island and then compare the two differences. Geographic blocks and first-rank source signatures are alternative equal-weight sensitivity groupings.

#### Table S3. Northern-midlatitude same-carrier reproductive contrasts

| Origin scope | Islands | SC | Mating-system selfing | Selfing minus SC |
| --- | --- | --- | --- | --- |
| All recorded | 606 | −0.05023 | +0.01958 | +0.06981 |
| Literal native | 45 | +0.04821 | +0.10879 | +0.06057 |

The geographic-block intervals for the differences of contrasts are [0.04827, 0.09228] (all recorded) and [0.01080, 0.10930] (literal native); the first-source-equal estimates remain positive. SC contrasts depend on origin scope, while mating-system selfing shows positive point estimates in both. Other regions lack adequate common-carrier support. These source-relative contrasts address a different quantity from the trait-prevalence isolation slopes.

# S4. Regional floral accessibility and trait reassembly

## S4.1 Reproductive assurance and accessibility scores

The species-level selfing_core score uses compatibility (SC versus SI), mating system (predominantly or obligately selfing versus predominantly outcrossing), and autonomous-selfing capacity (autonomous or delayed versus absent), each with weight 1. The generalized_accessible score uses floral form (open_radial, brush_puff, composite_head versus salverform, tubular, spurred, papilionaceous, bilabiate, urn_urceolate; weight 1), symmetry (actinomorphic versus zygomorphic; 0.75) and tube depth (absent_or_open, shallow versus deep; 1). These preferred and opposed sets are defined in config/chapter1_pr138_pollination_syndromes.yml. Other states, mixed signatures crossing sets and missing states are uninformative. Binary trait counts have their own classification sets.

For each axis, Sᵢ = Σⱼ wⱼxᵢⱼ / Σⱼ wⱼ, with xᵢⱼ = +1 for a preferred and −1 for an opposed state. Both sums are restricted to informative components, and at least two components must be informative. Island scores are arithmetic means across unique scored species; the trait–pollen-limitation analysis uses Direct species soft membership (Sᵢ + 1)/2. Continuous models use equal island weights, require at least 50 islands per fit and use spatial-block robust standard errors with finite-cluster t inference. Eight accessibility and plain-colour regional tests per evidence scope are BH-adjusted.

The fitted model family includes:

selfing_core ~ isolation + area + climate

generalized_accessible ~ isolation + selfing_core + area + climate

plain_colour ~ isolation + selfing_core + area + climate

Persistence of an isolation coefficient after adjustment for selfing_core is conditional decomposition, not mediation.

#### Table S4. Selfing-adjusted floral accessibility

Selfing-adjusted accessibility slopes use t(G−1) inference and BH-adjusted q values. The complete All and Direct trait-score model tables are in the companion package.

| Region | All-analysis β | SE | P | q | Direct-only β | SE | P | q |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Northern mid-latitude | 0.02068 | 0.01281 | 0.1103 | 0.1764 | 0.01715 | 0.01144 | 0.1378 | 0.2205 |
| Northern high latitude | 0.12557 | 0.03390 | 0.000474 | 0.00243 | 0.11657 | 0.03716 | 0.002744 | 0.01097 |
| Tropical | 0.06846 | 0.02494 | 0.007174 | 0.01913 | 0.05249 | 0.02616 | 0.04751 | 0.1267 |
| Southern extratropical | 0.04929 | 0.03979 | 0.2232 | 0.2977 | 0.05779 | 0.03473 | 0.1046 | 0.2091 |

All eight estimates are positive; adjusted support is strongest in northern high latitudes and the tropics. Tropical Direct-only is nominally positive but not FDR-supported. See S7 for synthesis.

### S4.1.1 Complete-three-component sensitivity

To assess incomplete measurement of reproductive assurance, we restricted the Direct reproductive score to species with all three components informative. This yielded 564 species and scores for 2,610 islands before covariate filtering.

#### Table S5. Complete-three-component reproductive-score sensitivity

| Region | Complete-score islands | β isolation | SE | P | q |
| --- | --- | --- | --- | --- | --- |
| Northern mid-latitude | 1,725 | 0.02296 | 0.01107 | 0.03812 | 0.05082 |
| Northern high latitude | 221 | 0.08508 | 0.03433 | 0.01321 | 0.03759 |
| Tropical | 438 | 0.05058 | 0.02153 | 0.01880 | 0.03759 |
| Southern extratropical | 157 | 0.03487 | 0.03165 | 0.27060 | 0.27060 |

All four coefficients remain positive. FDR support persists in northern high latitudes and the tropics, and northern mid-latitudes lie immediately above the 0.05 FDR threshold. This weakens a missing-component explanation for the accessibility association but is not a formal errors-in-variables correction.

Reproductive-assurance scores increased with isolation in all four regions, with nominal support in the tropical and southern strata. Selfing-adjusted plain colour increased in southern extratropical floras (figure S6).

### S4.1.2 Colour and floral architecture

Raw colour, joint colour–architecture and architecture-within-colour models are documented in the complete record (All and Direct; figures S5 and S7). These are descriptive floral states, not measured pollinator identities.

## S4.2 Depth-dependent symmetry and tropical floral reassembly

This exploratory analysis uses the GBIF-derived island flora and species-Direct trait evidence. The GIFT mainland comparison is a separate analysis (Section S4.3).

### S4.2.1 Estimand and support

Among species with both unambiguous recorded radial/bilateral symmetry and shallow/open or deep tube states, define for island i:

D_i = p(radial | deep, i) − p(radial | shallow/open, i).

Exclude intermediate depth, asymmetric, unresolved and multistate records; require at least five species in each depth group and at least ten paired carriers. A companion marginal contrast is p(radial) − p(shallow/open) on a common carrier set. Regress these proportions against the raw log-distance transform with area, four climate PCs, log carrier count and documented coverage, using equal island weights and finite spatial-cluster t inference. Require at least 50 islands, 10 blocks and full rank. The eight regional contrast slots include failures in Holm adjustment. The separate tropical-minus-northern-midlatitude contrast family uses matched 5–95% exposure support; it is not a robust demonstrated region interaction. The primary traitwise beta-binomial results are unchanged. High-only, literal-native and n≥30 variants are nested sensitivities.

#### Table S6. All regional and cross-region pair contrasts

The table shows the broad Direct subset with at least ten paired carriers; the complete record indexes all 60 regional and cross-region slots.

| Region | Islands | Blocks | Slope | 95% spatial interval | Holm p | Joint sensitivity |
| --- | --- | --- | --- | --- | --- | --- |
| northern_midlatitude | 604 | 53 | 0.00198 | [-0.01007, 0.01404] | 1.000 | [-0.01772, 0.02087] |
| northern_high_latitude | 6 | 2 | — | — | not fitted | — |
| tropical | 257 | 66 | 0.02762 | [0.01539, 0.03985] | 0.0002206 | [0.00510, 0.04943] |
| southern_extratropical | 42 | 17 | — | — | not fitted | — |
| tropical_minus_north_mid | 570 | 79 | 0.03603 | [0.00926, 0.06281] | 0.01798 | [-0.00846, 0.08188] |

Unestimable slots enter the planned multiplicity adjustment as p = 1 but are not biological null results. Dashed joint sensitivity ranges use 499 coherent positive genus weights and geographic-block resampling rather than calibrated confidence intervals.

The tropical matched symmetry contrast uses 257 islands and 718 species. Unadjusted and adjusted component slopes and their paired differences are reported below; the High-only cohort did not reproduce the contrast.

### S4.2.2 Evidence-grade and matched-island sensitivity

The tropical slope is 0.02762 on 257 islands but 0.00970 on the 62 High-only eligible islands using broad data. Substituting High-only evidence on those same islands gives 0.00147 (paired change −0.00822, 95% interval [−0.02564, 0.00920], p = 0.3423); High-only covariates give −0.00072. Different evidence rosters change both composition and coverage. Literal-native support (44 islands) is insufficient; this sensitivity was not repeated with WCVP-compatible inputs.

### S4.2.3 Measured reproductive assurance

Use the original species-Direct trait-score state audit and equal-weight selfing_core definition (at least two informative components); complete-three-component and separate SC and autonomous/delayed capacity sensitivities. The reproductive mean uses either all scored flora or the reproductive-known subset of the morphology carriers. Require at least ten scored reproductive species and the original fit support. Baseline and adjusted slopes use identical islands within each row; the rows are not mutually independent. Figure 4c shows the two carrier comparisons, with original pointwise 95% spatial-cluster intervals for both fits (Table_S8c_matched_before_after.csv); baseline fits retain all non-reproductive covariates. Joint sensitivity reweights both response and reproductive mean with the same genus multipliers; nuisance covariates and cohort remain fixed. Holm over eight score × roster slots per scope.

#### Table S7. Reproductive conditioning

| Roster / score | Islands | Matched baseline | Adjusted slope | Holm p | Joint sensitivity (adjusted) |
| --- | --- | --- | --- | --- | --- |
| whole_flora / min2 | 244 | 0.02796 | 0.01967 | 0.003613 | [-0.00123, 0.04565] |
| whole_flora / complete3 | 72 | 0.01193 | 0.01213 | 0.1220 | [-0.01357, 0.03883] |
| whole_flora / SC | 257 | 0.02762 | 0.02356 | 0.001115 | [0.00192, 0.04727] |
| whole_flora / autonomy | 257 | 0.02762 | 0.02043 | 0.003613 | [0.00019, 0.04545] |
| pair_carriers / min2 | 62 | 0.00689 | 0.00561 | 0.1979 | [-0.01725, 0.02453] |
| pair_carriers / complete3 | 2 | — | — | not fitted | — |
| pair_carriers / SC | 188 | 0.02889 | 0.02463 | 0.00004177 | [0.00273, 0.04588] |
| pair_carriers / autonomy | 106 | 0.02226 | 0.02089 | 0.00005184 | [0.00087, 0.04294] |

All 24 slots, including High-only and native sensitivities, are indexed in the complete record. All four atomic-adjustment joint ranges remain positive, whereas the whole-flora minimum-two score range crosses zero.

### S4.2.4 Depth-specific decomposition

With the same island cohort and covariates, the difference between the two depth-specific slopes equals the slope of Dᵢ. The unconditioned component tests form a Holm2 family; adjusted components are descriptive. Figure 4 overlays equal-island means within distance bins and fitted predictions at mean nuisance covariates within central 90% exposure support. Displayed slopes and spatial-cluster standard errors reproduce the recovered fits.

#### Table S8. Depth-specific slopes

| Roster / score | Islands | Radial among deep | Radial among shallow/open | Difference |
| --- | --- | --- | --- | --- |
| none / none | 257 | 0.01988 | -0.00774 | 0.02762 |
| whole_flora / min2 | 244 | 0.01516 | -0.00451 | 0.01967 |
| pair_carriers / SC | 188 | 0.01837 | -0.00626 | 0.02463 |
| pair_carriers / autonomy | 106 | 0.01382 | -0.00707 | 0.02089 |

All 12 component/contrast rows with intervals: Table_S8c_depth_specific_components.csv. The deep component is the better-supported contributor. The shallow/open negative unconditioned slope is nominally and Holm2 supported in the spatial model but its joint-weight range crosses zero. The whole-flora min2 and pair-carrier SC deep component remain positive in the joint sensitivity; autonomy-adjusted deep component does not, although the contrast stays positive.

See figure S8 for the depth-dependent symmetry response and its sensitivity ranges.

### S4.2.5 Taxonomic composition and geographic transfer

The paired tropical contrast describes present-day floral composition. A fixed-margin decomposition within island and genus reproduced the observed slopes because no eligible genus–evidence stratum had variation in both symmetry and depth; the planned permutation was therefore not estimable. This does not distinguish within-genus change from taxonomic sorting. On the original broad cohort (257 islands, 718 species), geographically held-out genus mixtures improved composition prediction relative to a donor-only prior (Brier gain 0.05087 with non-tropical donors), but reproduced only a small part of the observed isolation slope (0.00397 predicted versus 0.02762 observed). Both donor-supported and unsupported genera contributed to the remaining slope; their relative contributions depended on carrier threshold. High-only and literal-native sensitivities were incomplete or did not reproduce the primary result. Full methods, all slots and data tables D4–D6 are provided in the accompanying complete supplementary record.

## S4.3 Floral composition relative to mainland pools

For exploratory island–mainland contrasts, we use the GBIF occurrence-derived target roster (4,505 islands) with Direct evidence and 748 GIFT native mainland comparison regions [28]. Candidate mainland pools were defined by the five nearest geographic regions or ten climate-nearest among geographically filtered regions, with pooled/first-ranked and inclusive/focal-name-disjoint variants. These are potential comparison pools, not established ancestral sources.

### S4.3.1 Joint architecture and covariance

With truly paired, single-state symmetry and depth, define the joint frequency J = p(symmetry) p(depth) + covariance, computing the product and covariance within each roster. Island-minus-source covariance is decomposed into between- and within-genus components. The between term depends on genus weights and genus-level marginals; it is not a causal turnover estimate.

#### Table S9. Joint morphology contrasts (percentage points)

| Scope / pair | Islands | Joint difference | Covariance difference | Between genera | Within genera |
| --- | --- | --- | --- | --- | --- |
| Tropical radial × deep | 666 | +10.989 | +4.018 | +4.057 | −0.039 |
| Tropical bilateral × deep | 666 | −1.368 | −3.425 | −3.639 | +0.214 |
| Tropical tubular/bell × deep | 598 | +5.172 | −1.097 | −1.634 | +0.537 |
| Native tropical radial × deep | 96 | +12.63 | +7.08 | — | — |
| Native tropical bilateral × deep | 96 | −6.58 | −6.60 | — | — |

Broad joint frequency differences have block intervals [8.958, 13.313] pp (radial–deep), [−2.68, −0.05] (bilateral–deep) and [3.82, 6.61] (tubular/bell–deep). Form and symmetry overlap and cannot be summed. The native-scope radial–deep and bilateral–deep contrasts retain their directions. The four candidate-donor variants show a positive tropical-minus-northern contrast, but none of 96 supported residual tests survives Holm correction (minimum 0.384). High-only and native residual analyses lack robust support; requiring all four floral axes reverses the broad tropical radial-minus-bilateral deep source contrast. Thus the contrasts depend on species eligibility. Full covariance intervals, donor variants and geology/source-history comparisons are in the complete record.

### S4.3.2 Depth-conditional composition

For deep and nondeep categories require at least ten carriers in both groups on target and donor sides. Full 3 × 4 categorical tables retain asymmetric symmetry and intermediate depth where recorded; do not equate these cohorts to S8's two-depth restriction. Source comparisons use disjoint and inclusive pools, geographic and climate filtering and common eligible islands. Block and source group bootstraps and shared genus weights assess sensitivity. For J = d q, with d = P(deep) and q = P(radial | deep), the exact per-island difference is ΔJ = Δd(q_target+q_source)/2 + Δq(d_target+d_source)/2.

#### Table S10. Climate-disjoint radial-deep factorization

| Region | Common islands | Joint difference | Depth prevalence term | Conditional symmetry term |
| --- | --- | --- | --- | --- |
| Northern midlatitude | 264 | +0.0580128 | +0.0263188 | +0.0316940 |
| Tropical | 201 | +0.1087307 | +0.0730687 | +0.0356620 |
| Tropical minus northern | — | +0.0507179 | +0.0467499 | +0.0039681 |

Conditional radial prevalence among deep carriers exceeds the candidate-source value in both northern (+0.17033 [0.14152, 0.19788]) and tropical (+0.11656 [0.08502, 0.14858]) mode-specific cohorts. Joint genus/group weighting retains the northern direction across all four variants, but the tropical direction only for the geographically nearest-five disjoint pool. Neither a robust regional difference nor within-lineage change is established; High-only and native regional samples are insufficient.

## S4.4 Dispersal and life form

We matched published dispersal [35] and life-form [36,37] classifications by normalised binomial name to 270 and 551 of the 718 paired tropical floral carriers, respectively. Models compared the paired symmetry–depth isolation coefficient before and after adjustment on identical island cohorts and covariates. Separate contextual models used nonpaired taxa from candidate geographic or climatic mainland sources. Spatial-block CR1 inference and the original correction families were retained. These follow-up comparisons were specified after observing the S8 result.

#### Table S11. Matched changes in the tropical floral isolation coefficient

| Adjustment and original family | Islands / blocks | Matched baseline | Adjusted slope | Change P (as reported) |
| --- | --- | --- | --- | --- |
| Dispersal: depth-specific carrier shares | 176 / 62 | .034222 | .025457 | .07846 (nominal) |
| Life history: joint annual herb / perennial herb / woody perennial | 192 / 59 | .02619743 | .01855821 | .125012 (Holm5) |
| Life history: woodiness-only carrier shares | 226 / 63 | .02927499 | .02326991 | .058311 (Holm family) |
| Life history: life-cycle-only carrier shares | 205 / 61 | .02420835 | .02261154 | .542101 (Holm family) |
| Dispersal: nonpaired all-recorded, geographic source | 256 / 66 | .029628 | .027042 | .61027 (Holm4) |
| Dispersal: nonpaired all-recorded, climate source | 256 / 66 | .031440 | .029680 | 1 (Holm4) |
| Life history: nonpaired all-recorded, geographic source | 256 / 66 | .03114309 | .02990420 | 1 (Holm3) |
| Life history: nonpaired all-recorded, climate source | 256 / 66 | .03214033 | .03100407 | 1 (Holm3) |
| Dispersal: nonpaired native-context, geographic source | 78 / 33 | .006244 | .002098 | 1 (Holm4) |
| Dispersal: nonpaired native-context, climate source | 78 / 33 | .003067 | .001941 | 1 (Holm4) |
| Life history: nonpaired native-context, geographic source | 77 / 32 | .00433689 | -.00137950 | .445417 (Holm3) |
| Life history: nonpaired native-context, climate source | 77 / 32 | .00612560 | .00160003 | .268738 (Holm3) |

The paired dispersal and life-form adjustments retain positive slopes; neither coefficient change is supported. Nonpaired contextual models likewise show no Holm-supported explanation of the floral contrast. Selected native/nonendemic comparisons show enrichment of water-dispersed species, depletion of wind-dispersed species, and lower perennial-herb prevalence, but do not establish an isolation-associated change explaining the floral contrast. No joint dispersal-plus-life-form fit was performed; all additional models are in the complete record.

## S4.5 Extended floral sensitivity analyses

The complete record preserves the extended paired-trait, evidence-grade and candidate-mainland analyses in S4.2–S4.4, with the original output identifiers. High-only and literal-native support remains limited.

## S4.6 Exploratory North–South contrasts in floral architecture

We retained the frozen 4,379-island roster and each endpoint-specific classifiable or score-eligible island cohort for DB2.0 v9, v11 and v12. The v9 checkpoint resolves 231,879/318,885 species-axis cells (72.72%); v11 and v12 resolve 231,889 and 231,893 cells, respectively. The supplementary comparison does not replace the reference database or the original main fits. All includes retained inference; Direct + source includes the additional species-specific source observations. Shallow/open-tube prevalence uses the original beta-binomial contrast of shallow/open versus deep, excluding intermediate/unclassified tubes (see S3.4 for the separate common-denominator analysis); adjusted accessibility uses the original equal-island score model with measured reproductive assurance, island area and four climate PCs.

Regional distance predictors were originally standardised within each endpoint-specific cohort. For raw-log-distance comparisons, regional estimates and standard errors were divided by the corresponding population standard deviation of the original log-distance predictor. We contrasted each northern stratum with southern extratropics, using the variance sum and a Welch–Satterthwaite finite-cluster t reference; observed spatial-block labels were disjoint between each northern and southern cohort. Positive differences mean a more positive slope in the northern stratum. Pointwise 95% intervals and nominal p values accompany Holm adjustment across the four comparisons (two regional contrasts × two endpoints) within each version and evidence scope. This is an exploratory regional comparison, not a prespecified hemispheric interaction.

In v9 and v11, the All-evidence North–South shallow/open-tube contrasts were 0.090 (95% CI 0.040–0.140) for northern midlatitudes and 0.229 (0.084–0.374) for northern high latitudes. Direct + source contrasts were 0.073 (0.014–0.133) and 0.207 (0.057–0.357), respectively (Holm p = 0.0512 and 0.0312). The v12 evidence expansion retained positive contrasts but widened uncertainty (All 0.066 and 0.177, Holm p = 0.074 and 0.057; Direct + source 0.053 and 0.159, Holm p = 0.351 and 0.121). Composite-accessibility contrasts did not establish a North–South difference. Figure S13 shows all comparisons and uncertainty; regional_contrasts.csv contains all unrounded estimates, cohort sizes and tests. The North–South tube-depth comparison therefore identifies a geographic component of floral variation rather than a universal hemispheric accessibility gradient.

# S5. Experimental pollen limitation

## S5.1 Pollen limitation along isolation gradients

GloPL pollen limitation is the log response ratio of reproduction after supplemental pollen addition versus natural pollen receipt. Positive values indicate increased reproduction after added pollen.

The corrected analysis contains 2,969 experimental rows, 1,408 publication × coordinate × measurement cells, 1,248 unique sites and 919 publications. Each publication contributes total analysis weight one. Uncertainty is publication-cluster robust.

#### Table S12. Isolation and pollen-limitation models

| Analysis | β distance | SE | Two-sided P | Cells | Publications | Sites |
| --- | --- | --- | --- | --- | --- | --- |
| Primary | 0.09191 | 0.03806 | 0.01594 | 1,408 | 919 | 1,248 |
| Supplemental-only | 0.04410 | 0.04351 | 0.31134 | 828 | 470 | 736 |
| No-zero-constant | 0.09089 | 0.03865 | 0.01891 | 1,375 | 912 | 1,238 |

The primary and no-zero-constant models support a positive isolation association. Supplemental-only remains positive but unsupported. The isolation analysis tests current pollen limitation, not a measured decline in pollinator abundance or visitation.

#### Table S13. Offshore-gradient robustness

Because 996 of 1,248 GloPL sites are continental zero-distance sites, we compared the continuous gradient within positive-distance (offshore) sites against a binary mainland/offshore contrast. Offshore denotes positive corrected coastline distance rather than verified island membership. Distance is restandardized within the restricted cohort; coefficients are not directly comparable in magnitude with the full-sample slope. Tests use finite-publication t inference.

| Analysis | β | SE | Two-sided P | Cells | Publications | Sites |
| --- | --- | --- | --- | --- | --- | --- |
| Offshore continuous gradient | 0.22031 | 0.09704 | 0.02459 | 276 | 153 | 252 |
| Mainland vs offshore indicator | 0.12743 | 0.08714 | 0.14398 | 1,408 | 919 | 1,248 |

A leave-one-publication-out jackknife of the offshore gradient retained positive estimates in all 153 deletions. The minimum coefficient was 0.17850, the maximum was 0.26930 and the weakest asymptotic two-sided P value was 0.04892.

This exploratory sensitivity supports the continuous offshore gradient; the binary contrast is not significant.

## S5.2 Trait scores and pollen limitation

We exact-match the species trait scores to GloPL. Matching uses only case normalization and underscore/space normalization; synonym rescue and genus fallback are not used.

The model is:

pollen limitation ~ trait score + corrected isolation + geographic context + measurement conditions

Each publication contributes total weight one; uncertainty is publication-cluster robust, with two-sided t P values using publication count minus one degrees of freedom. Refitting the recovered inputs reproduced the six score estimates, standard errors and counts in table S14.

#### Table S14. Trait scores and pollen limitation

| Trait family / score | Analysis | β trait score | SE | Two-sided P | Species | Publications |
| --- | --- | --- | --- | --- | --- | --- |
| Reproductive assurance / selfing_core | Primary | -0.29830 | 0.10352 | 0.00417 | 455 | 409 |
| Reproductive assurance / selfing_core | No-zero-constant | -0.30078 | 0.10419 | 0.00410 | 453 | 408 |
| Reproductive assurance / selfing_core | Supplemental-only | -0.09953 | 0.09398 | 0.29068 | 283 | 241 |
| Accessibility / generalized_accessible | Primary | -0.29566 | 0.12896 | 0.02334 | 143 | 143 |
| Accessibility / generalized_accessible | No-zero-constant | -0.30366 | 0.12991 | 0.02082 | 142 | 142 |
| Accessibility / generalized_accessible | Supplemental-only | -0.29950 | 0.14562 | 0.04239 | 101 | 98 |

Negative coefficients indicate that stronger expression of the island-associated trait score is associated with lower current experimental pollen limitation.

#### Table S15. Individual-trait sensitivities

Primary atomic estimates are reported with finite-publication t inference:

| Trait | β trait state | SE | Two-sided P | Species | Publications |
| --- | --- | --- | --- | --- | --- |
| Self-compatibility | -0.11885 | 0.08246 | 0.1502 | 499 | 429 |
| Autonomous selfing | -0.44492 | 0.08020 | 4.85 × 10^-8 | 558 | 469 |
| Generalized form | -0.18448 | 0.09174 | 0.04543 | 246 | 246 |
| Actinomorphic symmetry | -0.38076 | 0.08697 | 1.47 × 10^-5 | 582 | 479 |

Mating system and tube depth had insufficient support for the corresponding atomic tests under the original support criteria.

This is a post-hoc comparison of contemporary pollen limitation among species with different trait states.

## S5.3 Joint architecture and pollen limitation

The exact-species GloPL morphology bridge was assessed before outcome fitting. Require 50 total species, 30 publications, and at least ten distinct species and five publications per each of the four morphology cells. All four planned panels fail, with 32 global and eight tropical matched species before selfing adjustment. No effect estimated.

All 16 cell-support counts are in the complete record. The trait–pollen-limitation analysis therefore evaluates the composite scores, not the depth-specific symmetry contrast.

## S5.4 Prospective support and distance-by-trait moderation

A separate prospective trait–pollen-limitation validation effort stopped at the support gate before outcome unblinding because the prespecified minimum sample/publication requirements were not met. It is a design/support result, not a biological null.

Two predeclared distance-by-trait moderation families were replayed after correcting site-to-coast distance. None of the estimable interactions met the frozen buffering criterion:

#### Table S16. Distance-by-trait moderation tests

| Frozen family / trait | Corrected distance × trait interaction | SE | Two-sided P | One-sided buffering P | Frozen-rule support |
| --- | --- | --- | --- | --- | --- |
| Reproductive assurance: self-compatibility | +0.04444 | 0.07414 | 0.5489 | 0.7256 | No |
| Reproductive assurance: autonomous selfing | -0.08329 | 0.07237 | 0.2498 | 0.1249 | No |
| Floral architecture: generalized form | -0.05204 | 0.09589 | 0.5873 | 0.2937 | No |
| Floral architecture: actinomorphy | +0.03413 | 0.07961 | 0.6682 | 0.6659 | No |

Selfing mating system and shallow/open tube remain support-limited under their frozen preflight gates. Autonomous selfing retains the predicted negative interaction in both frozen measurement sensitivities, but it remains statistically unsupported. Generalized form is negative in the primary and no-zero-constant fits but reverses sign in the supplemental-only sensitivity. Therefore the trait–pollen-limitation association should be interpreted as an association between island-enriched states and lower average current pollen limitation, not evidence that those states flatten the isolation-associated pollen-limitation gradient.

# S6. Native bee richness and floral architecture

## S6.1 Native bee richness and floral composition

We compared native bee richness [29,30] and floral prevalence at comparable geographic isolation in an exploratory analysis. Source bibliographic metadata and rights remain subject to author verification.

On the matched depth cohorts the original two-test isolation–richness family had Holm p = 0.024012 (northern midlatitudes) and 0.010558 (tropics). Shallow/open tube prevalence was the only endpoint supported in both the 14-test endpoint and eight-test SC-conditioned families.

### S6.1.1 Island matching and models

Of 242 planned richness panels, 225 were fitted and 17 lacked sufficient support. The matched-link analysis includes 28 panels and six source-only geographic comparisons (data tables D7–D8 and table S17).

Islands were matched by mutual polygon overlap ≥0.90 (225 matched units). Floral outcomes use single-state High/Medium species-direct evidence. Equal-island linear regressions include log₁₀(native bee richness + 1), corrected log isolation, log area, four climate PCs and published effort, log₁₀(coverage_adj + 0.01), with spatial-block CR1 standard errors and finite-cluster t inference. The same depth cohorts contain 88 islands in 25 blocks (northern midlatitudes) and 115 islands in 45 blocks (tropics). The isolation–richness tests form a two-test Holm family; 14 floral/reproductive endpoints and eight separate SC-adjusted floral endpoints form their own Holm families. Northern shallow/open-tube prevalence declines with increasing bee richness before (β = −0.04782, Holm p = 0.041489) and after SC adjustment (β = −0.04463, Holm p = 0.048682); tropical tests and direct regional contrasts have Holm p = 1. Other endpoints lack adjusted support. Figure 6 shows equal-island binned observations and predictions at mean nuisance covariates within central 90% exposure support, with pointwise 95% intervals for SC-adjusted models. The four displayed fits reproduce the recovered estimates.

### S6.1.2 Matched-link sensitivity panels

Data tables D7 and D8 and H4_MATCHED_LINK_PANELS.json report the 28 sensitivity slots, including two unestimable native tropical comparisons. Panel P values are nominal; the primary multiplicity families are given above.

### S6.1.3 Source-only geographic checks

#### Table S17. Source-only isolation–bee richness models

| Region | Effort | Islands / blocks | Status | Isolation–richness beta | Nominal p |
| --- | --- | --- | --- | --- | --- |
| northern_midlatitude | published | 91 / 27 | fit | -0.236333 | 0.013576 |
| northern_midlatitude | raw | 91 / 27 | fit | -0.119796 | 0.096356 |
| northern_midlatitude | none | 91 / 27 | fit | -0.246594 | 0.010276 |
| tropical | published | 127 / 47 | fit | -0.093697 | 0.006471 |
| tropical | raw | 127 / 47 | fit | -0.077528 | 0.001493 |
| tropical | none | 127 / 47 | fit | -0.104006 | 0.017375 |

All 26 estimable isolation–richness slopes are negative, but northern raw-effort and plant-richness adjustments lose nominal significance. The high-effort floral subset is too small to fit (47 islands); the High-only SC-adjusted test narrowly exceeds Holm p = 0.05 (0.05076). Genus-equal and strict-geometry sensitivities weaken support. The literal-native northern slope is negative (58 islands), with no estimable native tropical comparison.

### S6.1.4 Taxonomic composition and alternative explanations

In northern floras the bee–depth slope (−0.04782) decomposes into genus-reference composition (−0.04198), species loading (+0.00367) and a residual (−0.00951). The literal-native slope (−0.06347) likewise mainly reflects genus-reference composition (−0.06605). Residual tests are unsupported (Holm p = 0.155913 and 0.332107); genus labels are not a phylogeny or evidence of historical colonisation.

The northern isolation–depth slope is near zero before (β = 0.00138, p = 0.91061) and after (β = −0.00818, p = 0.56836) bee-richness adjustment. Their difference (+0.00955) is an omitted-variable identity, not an estimated mediated effect.

- SC is only one reproductive component; no reproductive endpoint shows robust association with bee richness.

- Bumblebee occurrence and composition measures do not add robust explanatory or blocked cross-validation value. Strict source-supported samples are small; non-detection cannot establish absence.

- EuPollTrait body-size and derived-tongue measures lack robust associations after family-composition and coverage adjustment; derived tongue length is not an independent mouthpart measurement.

- Measured mouthpart data support no island with at least five matched taxa and 50% richness coverage; all 384 planned panels were unestimable.

- Other visitor-channel and network tests are summarised in S6.2 and S6.3.

## S6.2 Alternative pollinator measures

Alternative visitor-channel and network comparisons lack robust support. None of 20 local guild panels met detection support criteria. The 30-island pollen-limitation and floral bridge had no same-island, same-species matches and intervals crossed zero. Bird, bumblebee, bat, network and origin-uncertainty results remain in the complete record.

## S6.3 Functional-substitution tests

Neither three- nor six-guild functional-substitution measures add explanatory support (21 fits, minimum nominal p = 0.445). Weighting by visitation and single-visit conspecific pollen deposition yields no supported rescue coefficient (18 panels) or blocked cross-validation improvement over geography. Morphological compatibility coverage is sparse (median 1.41–2.39% of exposure-weighted pairs; one island passes the 50% screen). Eleven of 18 morphology panels improve on unrestricted flow, but none improves on geography plus coverage. These analyses do not establish functional substitution; full methods and results are retained in data table D9 and the extended archive.

## S6.4 Expanded trait database checkpoint comparison

Using the fixed original flora roster, the DB2.0 v9 and v11 Direct + source northern-midlatitude SC-adjusted bee-richness slopes were −0.04548 (nominal p = 0.00496) and −0.04550 (p = 0.00485), respectively (89 islands). The v12 expansion included 90 source-backed structural-absence classifications plus other trait additions; the corresponding slope weakened to −0.01615 (p = 0.175). On the identical 89-island cohort the v12 slope was −0.01577 (p = 0.186), and excluding only the new structural-absence records in a diagnostic recovered −0.04527 (p = 0.00492). This identifies sensitivity to the expanded morphology definition, not grounds to discard that evidence. Across v9, v11 and v12, all four All-evidence self-compatibility slopes remained positive (nominal p < 0.016); adjusted accessibility slopes were positive in all four strata, with northern midlatitude slopes 0.02164, 0.02147 and 0.01980 (nominal p = 0.0493, 0.0500 and 0.0671). Separate expanded GloPL models use all eligible experimental records rather than the original parent-restricted cohort; both trait-score associations remained negative. These checkpoint analyses complement rather than replace the reference models.

# S7. Interpretation, data access and figures

## S7.1 Interpretation and data access

Across four strata, self-compatibility increases; accessibility support is strongest in northern high latitudes and the tropics (S3, tables S4–S5). Southern extratropical assemblages show a positive composite slope, negative primary shallow/open-tube slope and increased adjusted plain colour; WCVP weakens the depth result. The tropical paired contrast is fitted on 257 islands; northern high-latitude and southern cohorts lack paired-carrier support. The tropical-minus-northern-midlatitude spatial interval excludes zero, but its joint sensitivity range includes zero (table S6). Candidate-mainland contrasts and genus decomposition address assembly (table S9); GloPL associations pool species across regions and bee-richness regional contrasts are unsupported (S5–S6). This links mutualist filtering [11], disharmony [4] and geographic specialisation [41] without identifying causal visitor or demographic processes.

### Reproducibility and access

REVIEWER_DATA.zip provides frozen model tables, 28 bee-richness panels, figure inputs, rendering code and the full supplementary text. The 46,274-cell redistribution-authorized derivative is distinct from the full 222,688-cell analysis ledger. Aggregate replay does not provide exact raw-data refitting; lawful anonymous access to restricted sources remains unresolved. Source provenance and file locators are preserved in the complete supplementary record.

## S7.2 Supplementary figures by topic

The gallery follows the study sequence: geography (figure S1), trait construction (figure S2), reproductive assurance (figures S3–S4), floral accessibility and architecture (figures S5–S9), pollen limitation (figures S10–S11) and native bee richness (figure S12). Two additional historical figures and their captions are retained in REVIEWER_DATA.zip as archived exhibits A1 and A2 (legacy filenames). Figure S4 includes the Direct-only contrasts shown in archived exhibit A1.

## Figure S1. Repaired coastline distances

Distribution of corrected coastline distances (log scale) for the 1,113 islands previously assigned zero distance. The median corrected distance is 0.927 km. See Section S1.

## Figure S2. Trait database construction and analytical workflow

(a) The island-derived GBIF species roster defines the fixed angiosperm target list before quality-ordered source acquisition, evidence extraction and historical genus inference. The evidence-locked LLM route is one of several extraction routes, and model-only candidates are not Direct without source evidence. (b) Actual composition of the hash-verified Database 1.0 by axis and evidence tier; each bar has a denominator of 106,295 species, and numbers at right denote resolved cells. Low includes historical layers that were not uniformly revalidated in the final integration. (c) Weighted species-score components, minimum-information rule and analysis-specific evidence inputs.

## Figure S3. Relative evidence coverage

Ratio of Direct-only to All-evidence island support for each binary trait and region; percentages describe coverage rather than effect size or agreement of the fitted coefficients.

## Figure S4. Recurrent self-compatibility and geographically variable floral associations

Individual isolation slopes with pointwise 95% t(G−1) intervals for broad and WCVP-compatible flora, in All and Direct-only evidence. Filled symbols indicate nominal two-sided unadjusted P < 0.05; no Holm correction or pooled score is used. Coefficients are standardized within trait, region and scope. Full estimates are in data table D2.

## Figure S5. Selfing-adjusted flower colour

Cells show the isolation coefficient for each reported colour state in the All-evidence analysis, conditional on the reproductive-assurance score. Positive coefficients indicate increasing prevalence with isolation. One, two and three asterisks denote Benjamini–Hochberg q < 0.05, q < 0.01 and q < 0.001, respectively. Adjustment is within each regional model.

## Figure S6. Recurrence and geographic variation across reproductive and floral scores

Regional isolation coefficients for reproductive assurance (selfing_core), generalized accessibility after conditioning on reproductive assurance, and plain colour after the same adjustment. Error bars use finite-cluster t critical values. Panel titles report the finite-cluster BH-adjusted q value for generalized accessibility in the primary all-analysis scope: support is concentrated in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913), not uniformly across regions. The accessibility analysis is conditional decomposition, not causal mediation or proof of a named pollinator pathway.

## Figure S7. Floral architecture within colour classes

Cells show selfing-adjusted isolation coefficients for each architecture state within a colour class in the All-evidence analysis. The 14 eligible combinations are ordered by the smallest regional q, then by the largest absolute coefficient in a tie. The plot allows up to 24 combinations. One, two and three asterisks denote Benjamini–Hochberg q < 0.05, q < 0.01 and q < 0.001, respectively. Adjustment is within each regional model. Guild names are predefined floral trait-pattern labels; they do not identify observed pollinators.

## Figure S8. Tropical floral reassembly: symmetry-by-depth sensitivity

(a) Isolation slopes for radial prevalence within deep and shallow/open flowers. (b) Paired difference between the two slopes. All points and solid intervals are the observed model estimates and 95% spatial-cluster intervals; dashed bars are joint genus/geography sensitivity ranges, not confidence intervals. Each row uses a fixed nested cohort; depth-specific component slopes are descriptive. Absolute proportion per unit raw log isolation. High-only and native coverage limitations remain.

## Figure S9. Floral reassembly and taxonomic composition

(a) All eight broad Direct reproductive-conditioning slots (table S7); open diamonds denote matched unadjusted slopes, filled circles adjusted slopes, solid lines pointwise 95% spatial-cluster intervals and dashed lines joint genus/geography sensitivity ranges (not confidence intervals). Each row uses its own matched island cohort; n is the island count. SC, self-compatibility; autonomy, autonomous/delayed selfing. (b) Between- and within-genus components of the tropical island–candidate-mainland covariance difference (table S9); diamonds show their sum, not the total joint-prevalence difference. (c) Climate-disjoint radial–deep joint-prevalence contrasts decomposed into depth and conditional symmetry terms (table S10; different cohorts from b). These post-hoc comparisons describe composition, not causal turnover or evolutionary change.

## Figure S10. Pollen-limitation sensitivity

Isolation coefficients for the primary GloPL model, the no-zero-constant sensitivity and the supplemental-only sensitivity (table S12).

## Figure S11. Atomic-trait associations with pollen limitation

Trait-state coefficients for the four estimable primary individual-trait comparisons: self-compatibility, autonomous selfing, generalised form and radial symmetry. See table S15. These are contemporary associations, not a historical mediation test.

## Figure S12. Native bee richness and northern shallow/open-tube prevalence

(A) Native bee richness and isolation on identical depth cohorts; distance is standardised within cohort. (B) Shallow/open-tube prevalence against log10(native bee richness + 1), conditional on distance, area, climate and effort, before and after assemblage self-compatibility adjustment (SC). (C) Marginal and bee-adjusted distance–depth slopes; nominal P values. (D) Descriptive northern genus-reference composition, species loading and residual. Intervals are pointwise spatial-cluster 95% intervals; no inferential intervals on the additive components. Holm families are the original two-test upstream, 14-test endpoint and eight-test SC-conditioned families. Direct regional contrasts unsupported; no mediated effect or measured service. Retrospective comparison.



## Figure S13. North–South contrasts across expanded trait checkpoints

Figure S13. North–South contrasts in floral architecture across expanded trait checkpoints. Points are northern minus southern extratropical slopes on the original log-isolation scale for (a) shallow/open-tube prevalence and (b) reproductive-adjusted accessibility. Bars are pointwise 95% intervals; blue circles represent All evidence, orange squares Direct + source. Positive values indicate a more positive isolation association in the northern stratum. See section S4.6 for multiplicity-adjusted tests and version definitions.
