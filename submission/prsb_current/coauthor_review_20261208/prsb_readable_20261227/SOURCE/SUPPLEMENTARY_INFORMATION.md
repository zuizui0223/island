# Supplementary information

## Reproductive assurance and floral accessibility as distinct responses to island isolation

The seven sections follow the shared data construction and the four biological hypotheses. Original appendix and table identifiers are retained for cross-reference with the manuscript and frozen results. Detailed numerical diagnostics and exploratory comparisons are available in the accompanying complete supplementary record; this record preserves the previous SI in full. Literature citations refer to the main manuscript. Some archival filenames retain earlier hypothesis labels (former H3 = H3a; former H4 = H3b). The complete prior supplementary text and archived Figures S2 and S10 are in REVIEWER_DATA.zip; original figure identifiers are retained.

# 1. Study system and geographic data

## Appendix S1. Corrected geography and analysis scope

### S1.1 Corrected island universe

The plant analysis contains 8,264 island units. One GSHHG split component corresponding to continental Eurasia was excluded after the geography audit. The broad H1 analytic union contains 4,379 islands.

The original exposure calculation compared GSHHG island geometry with coarser Natural Earth continental polygons. Within the broad H1 union, 1,113 islands therefore received spurious zero distance. Recalculation against continental coastlines reconstructed from the same GSHHG 2.3.7 high-resolution archive assigned positive distance to all 1,113.

For GloPL, exposure is calculated from study-site coordinates. Of 1,248 unique GloPL sites, 996 lie on seeded continental land and legitimately retain zero distance.

#### Table S1. Data and geography summary

The deterministic machine-readable version is:

- submission/chapter1_current/supplement/Table_S1_data_summary.csv

Key values are:

| Quantity | Corrected value |
| --- | ---: |
| Global island units | 8,264 |
| Broad H1 union | 4,379 |
| Accepted angiosperm species | 106,295 |
| Possible species × axis cells | 318,885 |
| Resolved species × axis cells | 222,688 |
| GloPL experimental rows | 2,969 |
| GloPL measurement cells | 1,408 |
| GloPL unique sites | 1,248 |
| GloPL publications | 919 |
| True continental GloPL zero-distance sites | 996 |

### S1.2 Distance algorithm and validation

Isolation is the minimum coastline-to-coastline separation between minor great-circle arcs on a mean-radius sphere (R = 6371.0088 km). Continental siblings are reconstructed before distance calculation and artificial dateline split edges are omitted. Segment indexing uses triangle-inequality pruning followed by exact arc minima.

Machine-readable receipts:

- results/geography_20260924/spherical_geometry_validation.json
- results/geography_20260924/distance_same_coastline_audit.json
- results/geography_20260924/corrected_universe_exclusion.csv
- results/geography_20260924/formerly_zero_islands_recalculated.csv
- results/geography_20260924/glopl_corrected_site_distances.csv

The numerical validation checks the implementation, not metre-scale accuracy of the coastline source.


## Appendix S12. Data-source citations and acquisition provenance

### S12.1 GBIF occurrence acquisition

The plant occurrence campaign comprises 103 spatial-block occurrence downloads. Table S12 (Table_GBIF_download_citations.csv) records all 103 distinct GBIF download DOIs, keys, submission timestamps, checksums and counts in the author-side archive. The anonymous package provides the 103 block counts without author-identifying download identifiers. All 103 DOI/key/block combinations agree between the frozen acquisition ledger and collection manifest. Three collected blocks have zero retained occurrence rows and are kept for transparency. The collection status reports 1,039,757 island–species pairs, 4,549 islands with records and 115,328 accepted species before subsequent analysis eligibility/taxonomic and geographic filtering. The final H1 union is 4,379 islands and the trait denominator is 106,295 species, as described in S1–S2. The DOI roster describes the complete input acquisition campaign rather than attribution of each final model row to an individual download. The recorded timestamps are submission dates, not invented download/access dates. The original record-level licences and exact row-level reconstruction still require confirmation; no new occurrence download or derived dataset DOI has been created.

### S12.2 Geographic and climatic sources

Geography uses the GSHHG 2.3.7 high-resolution shapefile archive [25] (https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip; recorded SHA-256 8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41). The correction and exact coastline separation are documented in S1.

The archived environmental acquisition code requested WorldClim version 2.1 10 arc-minute bioclimatic (1970–2000) and elevation layers [27], at https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip and https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_elev.zip. Island summaries use deterministic interior sampling from a 12 by 12 grid, with a maximum of 64 points and representative-point fallback, retaining medians and 10th/90th percentiles. The archived full-analysis configuration uses BIO1, BIO4, BIO5, BIO6, BIO12, BIO15, BIO18, BIO19 and elevation. The PCA is fitted on complete islands after centring and scaling; its four component signs are oriented by the largest absolute loading. The corrected covariate table remains the locked input for H1–H2; original raster archive bytes and exact PCA reconstruction were not reverified in this citation audit. The climate acquisition originated in an auxiliary environmental workflow; this does not make Bombus a predictor in the current H1–H3b analyses.

### S12.3 External datasets

GloPL [20,21], WCVP [26] and GIFT [28] are identified separately from the exact input files. Original source permissions, the recovered, hash-verified WCVP replay inputs and their access conditions, source-specific trait rights and final software/results deposit remain subject to the author and editorial access review.


# 2. Trait database construction and validation

## Appendix S2. Island floras, trait evidence and redistribution boundary

Observed island floras were assembled from GBIF occurrence records assigned to island units. Trait evidence was normalized to a fixed accepted-species axis and retained source provenance.

#### S2.1 Interpretation of GBIF-observed island floras

GBIF occurrence records document reported presences and are not standardized equal-effort species inventories, measures of plant abundance or reliable evidence that an unreported species is absent. The island-by-species layer therefore describes **recorded assemblages**, not complete island-wide species lists. Islands with no usable records were not converted to trait zeros.

Coverage can vary with access to islands and collecting institutions, research history, digitization, survey season and taxonomic interest. Non-random collecting practices can also be related to the traits of plants that observers collect or identify [41,42]. Thus the probability that a species enters the observed flora may depend on island isolation and the traits being analysed. On small islands, species-identification or coordinate uncertainty may affect assignment to a particular island polygon; this is a distinct problem from the GSHHG coastline-distance repair.

The present H1 regressions include island area, climate and spatial-block robust uncertainty, but **do not estimate occurrence-detection probabilities, equalize survey effort or establish comparable sampling completeness**. These controls do not remove effort-related observation bias. Neither the size nor sign of residual bias is estimable from the occurrence compilation alone. Independent floristic checklists or standardized repeat surveys would be required to assess coverage and detection directly.

#### S2.2 Trait evidence, missingness and floristic origin


The acquisition campaign used 103 Tracheophyta SIMPLE_CSV download blocks, with 2-km buffered query geometry simplified at 500 m. Exact original polygons were then used for point assignment (including boundary intersections), not the buffered catchments, and duplicate GBIF identifiers were removed globally. The collection manifest reports 4,549 islands with records; the frozen status roster has 4,505 unique island IDs, 115,328 accepted vascular-plant names and 1,039,757 unique island-by-species pairs. These counts describe different pipeline stages; the difference is not treated as a specific exclusion category. For H1, each classifiable state was joined to the roster on accepted_species with many-to-one validation, then deduplicated per island/species and aggregated to successes and trials; island-level geographical covariates were joined on island_id. For example, one island had 18 self-compatible, four self-incompatible and 20 unclassifiable species; self-compatible prevalence was 18/22 (81.8%) before covariate filtering.

The acquisition plan starts with the island-derived unique species file (island_taxa.csv), not a separate global trait reference list. The recorded pass-one plan filters the 115,328 vascular-plant names using the angiosperm scope to target 106,295 names in 128 shards. The original island-by-species roster is retained independently for the later species-key join (Figure 1c).

The scientific trait database contains 106,295 accepted angiosperm species and three raw evidence axes:

1. flower colour;
2. floral structural complexity;
3. reproductive assurance.

The initial acquisition was organised as three quality-ordered passes over the fixed 106,295-species angiosperm universe: High species/synonym-direct literature, flora and structured database evidence; Medium direct web descriptions for unresolved tasks; and genus-by-individual-trait inference for remaining gaps. Expanded waves, targeted reacquisition and bulk source integrations augmented these passes. Source-backed and model-only records were kept distinct; evidence-locked LLM extraction used frozen species-direct text, versioned prompts, ontology values, and JSONL claims containing species, trait, value, chunk identifier, quotation and confidence. Validation checked the species, requested trait, allowed value, source scope, verbatim quotation and hashes. Source-lineage deduplication and conflict resolution preceded analysis-tier selection. The historical species-batch ChatGPT context was not frozen; the LLM-specific share of final cells is not identifiable from source groups.

The hash-verified final ledger contains 134,268 species-trait Direct rows, corresponding to 102,932 selected Direct species-axis cells (55,887 High; 47,045 Medium). The 119,756 selected Low cells comprise 65,015 validated-rule lineage cells, 37,409 historical Wave33 probabilistic genus cells and 17,332 historical Wave34 trait-specific genus cells. Rule evaluation used trait-specific support and consensus with species and source-lineage holdouts in the validated-rule route; the historical layers are not equivalent to one uniformly revalidated rule set. The final source-batch integration advanced the recovered 222,375-cell Wave53 baseline by 313 Direct cells, with two corrections and no Low additions or invalidations; complete revalidation of the historical Low layer was deferred. Family and global fallback were excluded. The 96,197 unresolved cells were retained as missing.

Of 318,885 possible species × axis cells, 222,688 are resolved (69.83%). Species-direct High/Medium evidence forms the Direct scope. All evidence also includes the selected Low genus-inferred cells, including validated-rule and historical layers described above. Missing information remains missing.

The full scientific ledger is identified by SHA-256:

a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a

The rights-filtered public derivative contains 46,274 redistribution-authorized cells and is archived separately. See the archived derivative (identifier withheld for anonymous review) for the authorized derivative (not the full input database).

This public derivative is not the complete scientific analysis ledger. All 176,414 cells omitted from the public derivative contributed to the scientific ledger. Of these, 176,413 await source-specific rights review and one awaits semantic review.

Supporting documentation:

- docs/CHAPTER1_DATABASE_RIGHTS_AUDIT.md
- docs/CHAPTER1_DATABASE_PUBLIC_SUBSET.md
- config/chapter1_database_versions/v1.0.0.yml
- Data-rights plan (author-only; not supplied with blinded materials)


# 3. H1 — Reproductive assurance

## Appendix S3. Final traitwise t inference without multiplicity correction

#### H1: seven separate trait responses

The primary analysis uses All evidence in recorded island floras. Seven traits are scored as binary counts: SC versus SI; predominantly_selfing/obligate_selfing versus predominantly_outcrossing; autonomous/delayed versus absent; white/green_brown_inconspicuous versus yellow_orange/red_pink/blue_purple; open_radial/brush_puff/composite_head versus tubular/bell_campanulate/funnel_trumpet/urn_urceolate/bilabiate/salverform/papilionaceous/spurred; actinomorphic versus zygomorphic; and absent_or_open/shallow versus deep. The seven outcomes are modelled separately by region using beta-binomial logit regressions with focal-state counts and classifiable-species denominators, standardised corrected log isolation, log area and climate PC1–4, requiring at least 50 islands per outcome. Spatial-block sandwich standard errors use a finite-cluster t reference (G−1) and pointwise 95% intervals. Tests are two-sided and nominal, with retrospective inference specification. Individual significance does not establish family-wise significance or formal differences between regional slopes.

WCVP regional-native-compatible flora is the sole active origin sensitivity; Direct-only is a separate evidence-quality sensitivity. Both use the identical model and inference rule. WCVP compatibility retains existing source-native records and upgrades unresolved records only under accepted TDWG-L3 native-range compatibility; introduced records are not overwritten. This establishes regional compatibility rather than exact focal-island nativity. H2–H3b and their previously defined functional covariates are unchanged.

#### Table S2. Final traitwise H1 results

The active machine-readable H1 table is:

- submission/chapter1_current/supplement/Table_S2_H1_traitwise.csv

It contains all 112 final fits (All/Direct-only × broad/WCVP × four regions × seven traits), their finite-cluster t intervals and pointwise two-sided P values. All 112 fits were reported as converged in the original analysis. Earlier joint/vector H1 tables are retained only as historical provenance and are not active submission inference.

#### H1: recurrent reproductive responses with regional floral differences

In the original analysis all 112 fits were reported as converged. Primary All evidence supports 17 of 28 individual associations at nominal two-sided P < 0.05, the same set of significant traits as the original poster's normal approximation. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted p values are reported in results/h1_final_traitwise_t_20261004/traitwise_results.csv.

### S3.1 Numerical stability of H1 estimates

The recovered inputs reproduced all 112 model identities and sample counts; 93 fits met the strict numerical agreement criteria. Of 111 converged fits, all retained the original slope sign and nominal decision; all 16 self-compatibility slopes met tolerance. One northern-high WCVP All generalised-form fit did not converge. Most discrepancies occurred at the upper concentration bound. A conditional active-boundary sensitivity accepted all 112 fits, retaining every coefficient sign and nominal decision, including the previously nonconvergent slot (p = 0.05678; original p = 0.05731). The maximum absolute coefficient difference was 5.21 × 10⁻⁶. Full fit criteria, numerical results and Tables S2b–c are provided in the accompanying complete supplementary record. These same-data numerical checks do not establish strict replay of every original fit.


## Appendix S11. Matched-carrier inference

### S11.1 Regional reproductive and floral recurrence

These post-result analyses do not replace H1–H3b. For each of twelve fixed reproductive–floral binary trait pairs, use the same documented species per island, equal island weights, identical covariates and the intersection of four regional 5th–95th log-isolation percentile ranges. Require a positive reproductive slope in every region and a negative floral slope with positive paired reproductive-minus-floral slope in at least one region. Apply one-sided intersection–union tests with spatial clustering, Bonferroni over the four candidate opposing regions and Holm across all twelve slots per scope, retaining unestimable slots. Among 60 planned panels, only three exact atomic Direct and three axis-level Direct pairs were estimable in all four regions; all six Holm-adjusted P values equal 1. Self-compatibility slopes were positive in every region in the three complete exact atomic Direct pairs. High-only, literal-native and ≥30-carrier scopes yielded no complete regional pair. Shared genus/geography reweighting was not consistently favorable. This does not demonstrate equivalence or reject the separate H1 associations.

## Appendix S15. Post-hoc tube-depth denominator audit

H1 original binary endpoints are unchanged. The source runner verified the original broad-input geography and retained all support and adverse outcomes; exact source hashes are in the author provenance ledger. The following is the recorded three-category common-denominator audit: one-vs-rest beta-binomial slopes per local SD log isolation, Holm6 per evidence scope.

| Evidence | Region | Islands | Shallow/open beta / Holm p | Intermediate | Deep |
|---|---|---:|---|---|---|
| All | north-high | 240 | -.068509 / .301464 | +.124112 / .290139 | -.385370 / .197124 |
| All | southern extra | 213 | -.145058 / .007160 | +.069400 / .065223 | +.163814 / .014159 |
| Direct | north-high | 233 | -.037201 / .643523 | +.098136 / .643523 | -.374801 / .305723 |
| Direct | southern extra | 203 | -.098199 / .162521 | +.026941 / .643523 | +.145557 / .205645 |

The northern-high binary positive sign does not reproduce under the common denominator; Direct southern directions recur but lose adjusted support. No central latitude overlap or adequate literal-native support; exact historical WCVP source inputs were unavailable during this audit. The later H1 input recovery did not rerun this audit. All taxonomy components fail the recorded Holm family. Full 24 composition, 171 delete-block, 32 taxonomy and other source rows are retained in the original artifact, not replaced by this selected summary. No hemisphere interaction or causal mechanism.

# 4. H2 — Floral accessibility and trait combinations

## Appendix S4. H2 conditional decomposition and raw floral patterns

H2 separates measured reproductive assurance from additional floral response.

The species-level selfing_core score uses compatibility (SC versus SI), mating system (predominantly or obligately selfing versus predominantly outcrossing), and autonomous-selfing capacity (autonomous or delayed versus absent), each with weight 1. The generalized_accessible score uses floral form (open_radial, brush_puff, composite_head versus salverform, tubular, spurred, papilionaceous, bilabiate, urn_urceolate; weight 1), symmetry (actinomorphic versus zygomorphic; 0.75) and tube depth (absent_or_open, shallow versus deep; 1). These preferred and opposed sets are defined in config/chapter1_pr138_pollination_syndromes.yml. Other states, mixed signatures crossing sets and missing states are uninformative. H1 binary counts have their own classification sets.

For each axis, Sᵢ = Σⱼ wⱼxᵢⱼ / Σⱼ wⱼ, with xᵢⱼ = +1 for a preferred and −1 for an opposed state. Both sums are restricted to informative components, and at least two components must be informative. Island scores are arithmetic means across unique scored species; the H3b analysis uses Direct species soft membership (Sᵢ + 1)/2. Continuous models use equal island weights, require at least 50 islands per fit and use spatial-block robust standard errors with finite-cluster t inference. Eight accessibility and plain-colour regional tests per evidence scope are BH-adjusted.

The fitted model family includes:

selfing_core ~ isolation + area + climate

generalized_accessible ~ isolation + selfing_core + area + climate

plain_colour ~ isolation + selfing_core + area + climate

Persistence of an isolation coefficient after adjustment for selfing_core is conditional decomposition, not mediation.

#### Table S3. Complete H2 conditional decomposition

Active machine-readable finite-cluster tables:

- submission/chapter1_current/supplement/Table_S3a_H2_all_finite_cluster.csv
- submission/chapter1_current/supplement/Table_S3b_H2_direct_finite_cluster.csv

Selfing-adjusted accessibility estimates use t(G−1) P values and BH q values from the final finite-cluster audit:

| Region | All-analysis β | SE | P | q | Direct-only β | SE | P | q |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Northern mid-latitude | 0.02068 | 0.01281 | 0.1103 | 0.1764 | 0.01715 | 0.01144 | 0.1378 | 0.2205 |
| Northern high latitude | 0.12557 | 0.03390 | 0.000474 | 0.00243 | 0.11657 | 0.03716 | 0.002744 | 0.01097 |
| Tropical | 0.06846 | 0.02494 | 0.007174 | 0.01913 | 0.05249 | 0.02616 | 0.04751 | 0.1267 |
| Southern extratropical | 0.04929 | 0.03979 | 0.2232 | 0.2977 | 0.05779 | 0.03473 | 0.1046 | 0.2091 |

All eight estimates are positive. FDR support is region dependent. In the primary scope it is strongest in northern high latitudes and the tropics. Tropical Direct-only remains nominally positive but is not FDR-supported.

### S4.1 Complete-three-component selfing sensitivity

To test whether incomplete measurement of `selfing_core` creates the residual accessibility association, a stricter Direct-only mediator was rebuilt using only species with all three reproductive components observed and informative: self-incompatibility/compatibility, mating system and autonomous-selfing capacity. The complete score was available for 564 species and yielded island-level scores on 2,610 islands before covariate filtering.

Machine-readable results:

- results/h2_complete_selfing_corrected_20261003/h2_complete_selfing_sensitivity.csv
- results/h2_complete_selfing_corrected_20261003/h2_complete_selfing_sensitivity_summary.json
- results/h2_complete_selfing_corrected_20261003/baseline_reconstruction_gate.json

The baseline Direct-only score was independently reconstructed to machine precision before applying the complete-three-component restriction.

| Region | Complete-score islands | β isolation | SE | P | q |
| --- | ---: | ---: | ---: | ---: | ---: |
| Northern mid-latitude | 1,725 | 0.02296 | 0.01107 | 0.03812 | 0.05082 |
| Northern high latitude | 221 | 0.08508 | 0.03433 | 0.01321 | 0.03759 |
| Tropical | 438 | 0.05058 | 0.02153 | 0.01880 | 0.03759 |
| Southern extratropical | 157 | 0.03487 | 0.03165 | 0.27060 | 0.27060 |

All four coefficients remain positive. FDR support persists in northern high latitudes and the tropics, and northern mid-latitudes lie immediately above the 0.05 FDR threshold. This weakens a missing-component explanation for H2 but is not a formal errors-in-variables correction.

### S4.2 Raw colour and colour × architecture results

Raw colour, joint colour × architecture and architecture conditional on colour are retained in full rather than compressed into a very large static table.

All-analysis files:

- results/geography_20260924/all/raw_patterns/raw_colour_model_results.csv
- results/geography_20260924/all/raw_patterns/raw_colour_joint_omnibus.csv
- results/geography_20260924/all/raw_patterns/raw_colour_architecture_model_results.csv
- results/geography_20260924/all/raw_patterns/raw_colour_conditioned_architecture_model_results.csv

Direct-only files:

- results/geography_20260924/direct/raw_patterns/raw_colour_model_results.csv
- results/geography_20260924/direct/raw_patterns/raw_colour_joint_omnibus.csv
- results/geography_20260924/direct/raw_patterns/raw_colour_architecture_model_results.csv
- results/geography_20260924/direct/raw_patterns/raw_colour_conditioned_architecture_model_results.csv

These descriptive trait combinations do not identify realized pollinator identity.


## Appendix S8. Post-hoc depth-dependent floral symmetry response

This appendix accompanies the post-hoc H1–H2 extension; the original analyses in Appendices S1–S7 are unchanged. All outputs below derive from the own GBIF occurrence-based island flora and own species-Direct trait evidence, with the pinned corrected geography. No official GIFT island checklist is used. The separate island–candidate-mainland descriptive comparison uses official GIFT mainland donor lists only. Original data rights restrictions remain in force.

### S8.1 Estimand and support

Among species with both unambiguous recorded radial/bilateral symmetry and shallow/open or deep tube states, define for island i:

D_i = p(radial | deep, i) − p(radial | shallow/open, i).

Exclude intermediate depth, asymmetric, unresolved and multistate records; require at least five species in each depth group and at least ten paired carriers. A companion marginal contrast is p(radial) − p(shallow/open) on a common carrier set. Regress these proportions against the raw H1 log-distance transform with area, four climate PCs, log carrier count and documented coverage, using equal island weights and finite spatial-cluster t inference. Require at least 50 islands, 10 blocks and full rank. The eight regional contrast slots include failures in Holm adjustment. The separate tropical-minus-northern-midlatitude contrast family uses matched 5–95% exposure support; it is not a robust demonstrated region interaction. The H1 primary traitwise beta-binomial results are unchanged. High-only, literal-native and n≥30 variants are nested sensitivities.

#### Table S8a. All regional and cross-region pair contrasts

Machine-readable full 60 slots: `Table_S8a_flower_pair_isolation.csv`; detailed individual cell slopes in original anonymous receipt [anonymous reviewer access pending editorial approval]. The following is the broad Direct conditional n≥10 subset, not all fit slots.

| Region | Islands | Blocks | Slope | 95% spatial interval | Holm p | Joint sensitivity |
|---|---:|---:|---:|---|---:|---|
| northern_midlatitude | 604 | 53 | 0.00198 | [-0.01007, 0.01404] | 1.000 | [-0.01772, 0.02087] |
| northern_high_latitude | 6 | 2 | — | — | not fitted | — |
| tropical | 257 | 66 | 0.02762 | [0.01539, 0.03985] | 0.0002206 | [0.00510, 0.04943] |
| southern_extratropical | 42 | 17 | — | — | not fitted | — |
| tropical_minus_north_mid | 570 | 79 | 0.03603 | [0.00926, 0.06281] | 0.01798 | [-0.00846, 0.08188] |

Unsupported slots retain p=1 for the planned adjustment but are not reported as tested null effects. Joint ranges use 499 coherent positive genus weights and geographical block resampling, not calibrated confidence intervals. Results are outcome-motivated, not independent confirmations. The original source artifact is SHA-pinned, not newly redistributed.

### S8.2 Evidence-grade and matched-island diagnosis

The broad tropical conditional slope was 0.02762 (257 islands); on the 62 High-only eligible islands the broad estimate was 0.00970. Changing to High-only on the same islands and broad covariates gave 0.00147. The paired High-minus-broad slope difference was -0.00822, interval [-0.02564, 0.00920], P=0.3423. Original High-only covariates give -0.00072. These are distinct species rosters, not repeat measurements or evidence of grade equivalence. The tropical literal-native conditional n=44 fails support. Original WCVP-compatible replay artifacts were unavailable during the extension, so no substitute or claim of native validation is made. Their subsequent recovery for H1 did not rerun this extension.

Table S8d, all grade diagnostic estimates: `Table_S8d_grade_matched_diagnostic.csv`. Signed change identity and source receipt: grade result [anonymous reviewer access pending editorial approval].

### S8.3 Measured reproductive assurance

Use the original species-Direct H2 state audit and equal-weight selfing_core definition (at least two informative components); complete-three-component and separate SC and autonomous/delayed capacity sensitivities. The reproductive mean uses either all scored flora or the reproductive-known subset of the morphology carriers. Require at least ten scored reproductive species and the original fit support. Baseline and adjusted slopes use identical islands within each row; the rows are not mutually independent. Figure 4c shows the two carrier comparisons, with original pointwise 95% spatial-cluster intervals for both fits (Table_S8c_matched_before_after.csv); baseline fits retain all non-reproductive covariates. Joint sensitivity reweights both response and reproductive mean with the same genus multipliers; nuisance covariates and cohort remain fixed. Holm over eight score × roster slots per scope.

#### Table S8b. Reproductive conditioning

| Roster / score | Islands | Matched baseline | Adjusted slope | Holm p | Joint sensitivity (adjusted) |
|---|---:|---:|---:|---:|---|
| whole_flora / min2 | 244 | 0.02796 | 0.01967 | 0.003613 | [-0.00123, 0.04565] |
| whole_flora / complete3 | 72 | 0.01193 | 0.01213 | 0.1220 | [-0.01357, 0.03883] |
| whole_flora / SC | 257 | 0.02762 | 0.02356 | 0.001115 | [0.00192, 0.04727] |
| whole_flora / autonomy | 257 | 0.02762 | 0.02043 | 0.003613 | [0.00019, 0.04545] |
| pair_carriers / min2 | 62 | 0.00689 | 0.00561 | 0.1979 | [-0.01725, 0.02453] |
| pair_carriers / complete3 | 2 | — | — | not fitted | — |
| pair_carriers / SC | 188 | 0.02889 | 0.02463 | 0.00004177 | [0.00273, 0.04588] |
| pair_carriers / autonomy | 106 | 0.02226 | 0.02089 | 0.00005184 | [0.00087, 0.04294] |

Full 24 slots including unsupported and High-only/native sensitivities: `Table_S8b_reproductive_conditioning.csv`; original H2 [anonymous reviewer access pending editorial approval] and joint weights [anonymous reviewer access pending editorial approval]. The four atomic adjustment ranges stay positive; the whole-flora min2 joint range crosses zero. No equivalence, causal independence, mediation fraction or independent replication inferred.

### S8.4 Depth-specific decomposition

On the exact same mask and covariates, the difference of the two component slopes equals the slope of D_i to numerical precision. The two additional unconditioned H1 component tests form a Holm2 family. H2 component estimates are descriptive. All four fitted difference slopes reproduce their parent outputs. For the updated Figure 4, the original Direct ledger and geographic inputs were restored and hash-verified. All displayed component and conditioned paired slopes and spatial-cluster standard errors matched the frozen estimates. Equal-island means within distance bins show observations; fitted prevalence and paired differences use the original models at mean nuisance covariates within central 90% predictor support.

#### Table S8c. Depth-specific slopes

| Roster / score | Islands | Radial among deep | Radial among shallow/open | Difference |
|---|---:|---:|---:|---:|
| none / none | 257 | 0.01988 | -0.00774 | 0.02762 |
| whole_flora / min2 | 244 | 0.01516 | -0.00451 | 0.01967 |
| pair_carriers / SC | 188 | 0.01837 | -0.00626 | 0.02463 |
| pair_carriers / autonomy | 106 | 0.01382 | -0.00707 | 0.02089 |

All 12 component/contrast rows with intervals: `Table_S8c_depth_specific_components.csv`. The deep component is the better-supported contributor. The shallow/open negative unconditioned slope is nominally and Holm2 supported in the spatial model but its joint-weight range crosses zero. The whole-flora min2 and pair-carrier SC deep component remain positive in the joint sensitivity; autonomy-adjusted deep component does not, although the contrast stays positive.

**Figure S8. Depth-dependent symmetry response.** (a) radial prevalence slopes in the two tube-depth groups. (b) Paired difference. Solid intervals denote 95% spatial-cluster intervals; dashed ranges denote 2.5–97.5% joint genus/geography sensitivity, not confidence intervals. Each row has its own fixed cohort, shared by both components. Slopes are absolute proportions per unit raw H1 log-isolation transform, not the standardized original H1 beta-binomial slopes.

### S8.5 H3b joint architecture support

The exact-species GloPL morphology bridge was assessed before outcome fitting. Require 50 total species, 30 publications, and at least ten distinct species and five publications per each of the four morphology cells. All four planned panels fail, with 32 global and eight tropical matched species before selfing adjustment. No effect estimated.

Table S8e: all 16 cell-support rows: `Table_S8e_GloPL_joint_support.csv`; verified support receipt [anonymous reviewer access pending editorial approval]. Original H3b remains the exact-score functional bridge, not evidence of a depth-dependent pollen-limitation mechanism. H3a/H3b share GloPL experiments.

### S8.6–S8.9 Taxonomic composition and geographic transfer

The paired tropical contrast describes present-day floral composition. A fixed-margin decomposition within island and genus reproduced the observed slopes because no eligible genus–evidence stratum had variation in both symmetry and depth; the planned permutation was therefore not estimable. This does not distinguish within-genus change from taxonomic sorting. On the original broad cohort (257 islands, 718 species), geographically held-out genus mixtures improved composition prediction relative to a donor-only prior (Brier gain 0.05087 with non-tropical donors), but reproduced only a small part of the observed isolation slope (0.00397 predicted versus 0.02762 observed). Both donor-supported and unsupported genera contributed to the remaining slope; their relative contributions depended on carrier threshold. High-only and literal-native sensitivities were incomplete or did not reproduce the primary result. Full methods, all slots and Tables S8f–h are provided in the accompanying complete supplementary record.


## Appendix S9. Reproductive strategies and source-relative floral composition

The following archived analyses use the project-assembled GBIF occurrence-derived target flora (4,505 parent islands) and integrated species-level Direct evidence. The historical identifier GIFT4505 refers to this target roster, not official GIFT island checklists. Official GIFT native mainland floras (748 candidate regions in the pinned donor input) serve as comparison pools [28]. They are not demonstrated ancestral sources. Geographic nearest-five (k5) and geography-filtered climate-nearest-ten definitions, pooled versus first-ranked pools, inclusive versus focal-name-disjoint rosters and origin/grade sensitivities are retained only where present in the original design. Different cohorts and weights do not constitute independent replications. All comparisons are exploratory unless already designated part of the frozen H1–H3b. The exact source and software provenance inventory is maintained in the author-only audit; a lawful anonymous access route is pending.

### S9.1 Reproductive strategies on common carriers

Use high/medium species-Direct unambiguous compatibility, mating system and autonomous/delayed selfing states. For the common-carrier SC versus mating-system test, retain the same species with both known reproductive states and colour, form and symmetry recorded. Each island and its nearest-five potential mainland pool is sampled at 20 species, without replacement, in 20 replicates. Each draw supplies both reproductive fractions; subtract source from island and then compare the two differences. Geographic blocks and first-rank source signatures are alternative equal-weight sensitivity groupings.

#### Table S9a. Northern-midlatitude same-carrier reproductive contrasts

| Origin scope | Islands | SC | Mating-system selfing | Selfing minus SC |
| --- | ---: | ---: | ---: | ---: |
| All recorded | 606 | −0.05023 | +0.01958 | +0.06981 |
| Literal native | 45 | +0.04821 | +0.10879 | +0.06057 |

The corresponding block intervals for the differences of contrasts are [0.04827, 0.09228] and [0.01080, 0.10930]; first-source-equal values are +0.07268 [0.05527, 0.09003] and +0.06617 [0.02350, 0.10596]. Broad SC interval [−0.07488, −0.02838]; broad selfing [−0.01065, 0.05061]. Native SC [0.01592, 0.07516] and selfing [0.05830, 0.15193]. Northern-high same-carrier n=31, five blocks and three sources, does not support a further regional inference; tropical and southern intersections fail the original report threshold. Trait-specific (not common-carrier) broad northern-midlatitude contrasts are SC −0.03926 (721 islands), mating-system +0.03577 (638) and autonomy +0.03051 (57; interval crosses zero). On the same 67 native-SC eligible islands, native-minus-all SC share +0.06213 [0.03719, 0.09331]; for 49 mating-system islands +0.08499 [0.05790, 0.11391]. Absolute source contrast and roster selection must not be confused with the recurrent H1 isolation slope. A positive difference does not imply self-incompatible plants self or that one reproductive state causes the other.

### S9.2 Joint architecture relative to candidate sources

With truly paired, single-state symmetry and depth, define the joint frequency J = p(symmetry) p(depth) + covariance, computing the product and covariance within each roster. Island-minus-source covariance is decomposed into between- and within-genus components. The between term depends on genus weights and genus-level marginals; it is not a causal turnover estimate.

#### Table S9b. Joint morphology contrasts (percentage points)

| Scope / pair | Islands | Joint difference | Covariance difference | Between genera | Within genera |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tropical radial × deep | 666 | +10.989 | +4.018 | +4.057 | −0.039 |
| Tropical bilateral × deep | 666 | −1.368 | −3.425 | −3.639 | +0.214 |
| Tropical tubular/bell × deep | 598 | +5.172 | −1.097 | −1.634 | +0.537 |
| Native tropical radial × deep | 96 | +12.63 | +7.08 | — | — |
| Native tropical bilateral × deep | 96 | −6.58 | −6.60 | — | — |

Broad radial-deep block interval [8.958,13.313] pp; bilateral-deep [−2.68,−0.05]; tubular/bell-deep [3.82,6.61]. Native joint intervals [8.64,17.11] and [−8.82,−4.17]. Covariance intervals for broad radial, bilateral and tubular/bell pairs are [3.1737,4.9234], [−4.3149,−2.5685], [−1.9404,−0.2753] pp. The form category overlaps symmetry categories; do not sum all three joint frequencies or infer a conditional radial proportion. A later k5-disjoint cohort (1,579 northern, 670 tropical islands) gave raw tropical-minus-northern radial-deep minus bilateral-deep difference +0.108934 [0.077743,0.141316]. The four donor variants gave +0.100653 to +0.124492; all 96 support-qualified residual tests failed Holm correction (minimum 0.384). For High-only tropical, residual +0.046200, raw permutation p=0.004, Holm p=0.384; five genera account for 74.97% of absolute contributions, and subtracting their fixed-design contributions leaves +0.003122. Matched-grade results did not survive correction. Native regional gates failed. Historical oceanic–continental and LGM-unconnected–connected raw radial/deep contrasts (+6.69/+6.90 pp) are retained as exploratory source-history sensitivity; overlapping geological histories and incomplete ancestry audit preclude independent geological inference. A separate documented carrier-completeness sensitivity reversed the broad tropical radial-minus-bilateral deep source contrast when all four floral axes were required. This is a change of documented carrier eligibility, not a correction for missing data; the broad contrast cannot be generalized to complete-case cohorts. Detailed quantitative analysis of repertoire and carrier selection is archived separately, with reviewer access subject to the same source-rights and editorial access review.

### S9.3 Depth conditional composition and regional factorization

For deep and nondeep categories require at least ten carriers in both groups on target and donor sides. Full 3 × 4 categorical tables retain asymmetric symmetry and intermediate depth where recorded; do not equate these cohorts to S8's two-depth restriction. Source comparisons use disjoint and inclusive pools, geographic and climate filtering and common eligible islands. Block and source group bootstraps and shared genus weights assess sensitivity. For J = d q, with d = P(deep) and q = P(radial | deep), the exact per-island difference is ΔJ = Δd(q_target+q_source)/2 + Δq(d_target+d_source)/2.

#### Table S9c. Climate-disjoint radial-deep factorization

| Region | Common islands | Joint difference | Depth prevalence term | Conditional symmetry term |
| --- | ---: | ---: | ---: | ---: |
| Northern midlatitude | 264 | +0.0580128 | +0.0263188 | +0.0316940 |
| Tropical | 201 | +0.1087307 | +0.0730687 | +0.0356620 |
| Tropical minus northern | — | +0.0507179 | +0.0467499 | +0.0039681 |

In the original mode-specific conditional cohort, conditional radial proportion was higher than the source among deep carriers in northern (+0.1703343 [0.1415206,0.1978840]) and tropical (+0.1165609 [0.0850246,0.1485838]) floras. The northern direction survives joint genus/group weighting for all four nested variants, tropical only for k5-disjoint. The common-cohort regional differences in depth prevalence (+0.0783053) and conditional radial proportion (−0.0472502) do not both survive joint genus/group sensitivity across both groupings. Among conditional-eligible tropical k5-disjoint islands, bilateral-deep joint difference is +0.0126495 (interval crosses zero), unlike the broader cohort's negative joint difference, despite falling conditional bilateral prevalence (−0.0951204). No robust between-region conditional difference or within-lineage change is established. Native and High-only conditional cohorts fail the original regional gate.


## Appendix S16. Dispersal and life form as alternative assembly explanations

We matched published dispersal [35] and life-form [36,37] classifications by normalised binomial name to 270 and 551 of the 718 paired tropical floral carriers, respectively. Models compared the paired symmetry–depth isolation coefficient before and after adjustment on identical island cohorts and covariates. Separate contextual models used nonpaired taxa from candidate geographic or climatic mainland sources. Spatial-block CR1 inference and the original correction families were retained. These follow-up comparisons were specified after observing the S8 result.

#### Table S16a. Matched changes in the tropical floral isolation coefficient

| Adjustment and original family | Islands / blocks | Matched baseline | Adjusted slope | Change P (as reported) |
|---|---:|---:|---:|---:|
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


The adjusted coefficient remained positive in the main dispersal and life-form carrier comparisons; neither matched change was supported. Nonpaired contextual models also yielded no Holm-supported floral bridge. Strict recorded-native/nonendemic source-relative comparisons found water-coded enrichment and wind-coded depletion (91 islands), and perennial-herb depletion in listing-breadth-matched comparisons (96 islands); these selected cohorts did not demonstrate an isolation-associated change explaining the floral contrast. Native-context models had weak baseline support and did not estimate a native-only floral outcome. No joint dispersal-plus-life-form fit was performed. Full results, source identifiers, unequal documentation coverage and alternative models are provided in the accompanying complete supplementary record.


## Appendix S13. Further paired-trait and functional sensitivities

Appendices S8–S9 and Tables S8–S9 present the retained paired-trait and candidate-mainland analyses. High-only and literal-native robustness remain unresolved, and the joint depth–symmetry H3b comparison did not meet its support requirements. The full additional methods are retained in the accompanying complete supplementary record and the existing extended sensitivity archive. These files are part of the author-side working package; anonymous reviewer distribution must be verified before submission.


# 5. H3 — Experimental pollen limitation

## Appendix S5. H3a experimental pollen limitation

GloPL pollen limitation is the log response ratio of reproduction after supplemental pollen addition versus natural pollen receipt. Positive values indicate increased reproduction after added pollen.

The corrected analysis contains 2,969 experimental rows, 1,408 publication × coordinate × measurement cells, 1,248 unique sites and 919 publications. Each publication contributes total analysis weight one. Uncertainty is publication-cluster robust.

#### Table S5. H3a pollen-limitation models

Machine-readable table:

- submission/chapter1_current/supplement/Table_S5_H3_pollen_limitation.csv

| Analysis | β distance | SE | Two-sided P | Cells | Publications | Sites |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Primary | 0.09191 | 0.03806 | 0.01594 | 1,408 | 919 | 1,248 |
| Supplemental-only | 0.04410 | 0.04351 | 0.31134 | 828 | 470 | 736 |
| No-zero-constant | 0.09089 | 0.03865 | 0.01891 | 1,375 | 912 | 1,238 |

The primary and no-zero-constant models support a positive isolation association. Supplemental-only remains positive but unsupported. H3a tests current pollen limitation, not a measured decline in pollinator abundance or visitation.

#### Table S5b. Offshore-gradient robustness

Because 996 of 1,248 GloPL sites are true continental zero-distance sites, we tested whether H3a reduces to a mainland/offshore step. The P values below use finite-publication t inference; older asymptotic P values (0.02319 and 0.14364) are retained in the machine-readable audit. Offshore means positive corrected coast distance, not independently confirmed membership in an island polygon. Offshore distance was re-standardized within the restricted sample; its β magnitude is not directly comparable with the full-sample β.

| Analysis | β | SE | Two-sided P | Cells | Publications | Sites |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Offshore continuous gradient | 0.22031 | 0.09704 | 0.02459 | 276 | 153 | 252 |
| Mainland vs offshore indicator | 0.12743 | 0.08714 | 0.14398 | 1,408 | 919 | 1,248 |

A leave-one-publication-out jackknife of the offshore gradient retained positive estimates in all 153 deletions. The minimum coefficient was 0.17850, the maximum was 0.26930 and the weakest asymptotic two-sided P value was 0.04892.

Machine-readable results:

- results/h3_offshore_gradient_20261003/h3_offshore_gradient_summary.json
- results/h3_offshore_gradient_20261003/h3_offshore_leave_one_publication.csv

These are post-hoc robustness analyses. They show that the positive H3a association persists within offshore sites and is not captured by a binary mainland/offshore contrast, but they do not establish causation.

Primary source files:

- results/geography_20260924/h3_original_corrected_comparison.json
- results/geography_20260924/h3_corrected_measurement_cells.csv.gz
- results/geography_20260924/h3_corrected_effect_rows.csv.gz


## Appendix S6. H3b exact-species functional triangulation

H3b exact-matches the literal H2 species scores to GloPL. Matching uses only case normalization and underscore/space normalization; synonym rescue and genus fallback are not used.

The model is:

pollen limitation ~ H2 score + corrected isolation + geographic context + measurement conditions

Each publication again contributes total weight one and uncertainty is publication-cluster robust. Table S6a reports two-sided t P values with df equal to the number of publications minus one. The 24 December hash-verified original-input replay reproduced all six estimates, standard errors and counts; recomputing these finite-publication P values reproduced every displayed value. Asymptotic normal-reference P values are retained only in the machine-readable replay receipt and are not the manuscript's inferential reference.

#### Table S6a. Exact H2-score bridge

Machine-readable table:

- submission/chapter1_current/supplement/Table_S6a_H4_scores.csv

| Trait family / score | Analysis | β trait score | SE | Two-sided P | Species | Publications |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Reproductive assurance / selfing_core | Primary | -0.29830 | 0.10352 | 0.00417 | 455 | 409 |
| Reproductive assurance / selfing_core | No-zero-constant | -0.30078 | 0.10419 | 0.00410 | 453 | 408 |
| Reproductive assurance / selfing_core | Supplemental-only | -0.09953 | 0.09398 | 0.29068 | 283 | 241 |
| Accessibility / generalized_accessible | Primary | -0.29566 | 0.12896 | 0.02334 | 143 | 143 |
| Accessibility / generalized_accessible | No-zero-constant | -0.30366 | 0.12991 | 0.02082 | 142 | 142 |
| Accessibility / generalized_accessible | Supplemental-only | -0.29950 | 0.14562 | 0.04239 | 101 | 98 |

Negative coefficients indicate that stronger expression of the island-associated H2 score is associated with lower current experimental pollen limitation.

#### Table S6b. Atomic-trait H3b sensitivities

Primary atomic estimates are reported with finite-publication t inference:

| Trait | β trait state | SE | Two-sided P | Species | Publications |
| --- | ---: | ---: | ---: | ---: | ---: |
| Self-compatibility | -0.11885 | 0.08246 | 0.1502 | 499 | 429 |
| Autonomous selfing | -0.44492 | 0.08020 | 4.85 × 10^-8 | 558 | 469 |
| Generalized form | -0.18448 | 0.09174 | 0.04543 | 246 | 246 |
| Actinomorphic symmetry | -0.38076 | 0.08697 | 1.47 × 10^-5 | 582 | 479 |

Selfing mating system and shallow/open tube did not pass their parent support gates for atomic H3b promotion.

H3b is explicitly post-hoc functional triangulation. It does not identify historical mediation.


# 6. H4 — Native bee richness and floral architecture

## Appendix S14. Retrospective H4: matched bee richness and floral composition

This extension changes the editorial allocation, not the original model families or support rules. It is post-hoc relative to Article A. The new H4 must not be confused with the former H4, now H3b. Source article and dataset: [29,30]; exact bibliographic metadata and access rights still require author verification.

### S14.1 Source, matching and original tests

The archived primary richness analysis contains 242 planned panels (225 fitted, 17 insufficient); the final matched-link analysis contains 28 slots and six pre-filter source panels. Anonymous aggregate objects are provided in `H4_MATCHED_LINK_PANELS.json`, derived from the completed run's structured logs rather than represented as original receipt bytes. The original 22 primary fits and four matched-depth pairs were replayed in the source runner. Full original families, code, artifact checksums and exact source references are retained in the author provenance ledger; lawful anonymous reviewer access remains pending. No biological refit was performed here.

Mutual polygon overlap >=0.90, 225 matched units; single-state species-direct H/M endpoints. Primary 14 endpoint tests, separate eight SC-conditioned floral tests, both Holm-adjusted within original families. Equal-island linear models, log10(FinalRichNat+1), corrected log distance, log area, four climate PCs, published effort log10(coverage_adj+0.01), spatial-block CR1 finite-cluster t. Same depth rosters: north-mid 88/25, tropics 115/45. Original unconditioned upstream Holm2 .024012/.010558. North-mid bee–depth Holm14 .041489 and SC-conditioned Holm8 .048682; tropical both 1. All other endpoint tests in those families unsupported. Common-support regional contrasts both Holm=1. Figure 6 shows pointwise 95% intervals for the SC-adjusted curves and dashed predictions from models without SC; both sets of uncertainty estimates are retained in the archived results. The original display recovery refitted the four displayed matched-depth models on the restored original Direct ledger, geography and archived bee match. Both regional rosters, bee and distance slopes, and clustered standard errors matched the frozen results. Observed bins use equal-island means; model curves use mean nuisance covariates within central 90% predictor support.

### S14.2 Complete matched-link panel index

All 28 original sensitivity slots, including two unsupported native tropical slots, are supplied as Tables S14a–b (machine-readable CSV) and the full unrounded H4_MATCHED_LINK_PANELS.json. The panel P values are nominal; the original Holm families are reported in S14.1. No unsupported slot was removed or treated as zero. See S14.3–S14.4 for the source and genus-accounting checks.

### S14.3 Pre-plant-filter geographic check (six source panels)

| Region | Effort | Islands / blocks | Status | Isolation–richness beta | Nominal p |
|---|---|---|---|---:|---:|
| northern_midlatitude | published | 91 / 27 | fit | -0.236333 | 0.013576 |
| northern_midlatitude | raw | 91 / 27 | fit | -0.119796 | 0.096356 |
| northern_midlatitude | none | 91 / 27 | fit | -0.246594 | 0.010276 |
| tropical | published | 127 / 47 | fit | -0.093697 | 0.006471 |
| tropical | raw | 127 / 47 | fit | -0.077528 | 0.001493 |
| tropical | none | 127 / 47 | fit | -0.104006 | 0.017375 |


These overlapping analyses are sensitivities, not replication. All 26 estimable upstream directions are negative. Northern raw-effort and own-flora-richness upstream checks lose nominal significance; high-effort depth support n47 cannot be fitted. High-only SC-conditioned depth fails Holm (.05076); genus-equal and strict-geometry sensitivities weaken support. Literal-native north depth n58 is negative but does not resolve origin-dependent selection or provide a tropical native contrast.

### S14.4 Genus accounting and adverse functional results

Northern broad depth slope -0.04781855 = -0.04197571 genus-equal reference composition +0.00367097 species loading -0.00951382 residual. Literal-native n58: -0.06347345 = -0.06604587 +0.00387833 -0.00130591. Other-block species reference is not a phylogeny or historical mainland source. Same-roster residual contrast Holm .155913/.332107; six genus-label adjusted tests p=1; species-disjoint donor coverage gate failed. Do not treat the accounting as proof of colonization or evolution.

The northern marginal isolation–depth beta +.0013752 (p=.91061) and richness-adjusted -.0081757 (p=.56836) differ by +.00955087, an exact omitted-variable identity with no independently estimated confidence interval or mediation inference. All 25 block deletions retain positive accounting product. This is not evidence for historical channel loss.

- No robust reproductive trait–bee richness endpoint in either original family. SC conditioning is not adjustment for all selfing components.
- Bombus strict source flags n17, insufficient fit; inclusive n86, all 12 composition coefficients nominal p>.12 and all incremental blocked-CV gains negative; zeros are non-detections, not absence.
- EuPollTrait common female ITD/derived tongue n52/14 blocks inclusive; strict n9 and tropical n0. Scalar family-residual effects positive (opposite simple matching); full family shares fail Holm, coverage adjustment removes support and prediction gains. Derived tongue is not independent measured mouthpart length.
- Direct measured-mouthpart optimistic 189-name union (111 verified and 78 provisional names, unresolved publication/deposit discrepancy): no island with >=5 matched taxa and >=50% richness coverage; all 384 regional panels fail the predeclared gate. No biological estimate.
- Prior DoPI within-network/genus, bird genus-restricted and hawkmoth matched-island tests did not identify robust specific-channel mechanisms; retain original S10.1 results including simulated EuPPollNet removals (not actual decline).
- No additional same-source search. No within-species evolution, mediation, pollinator identity from flower traits, regional difference or functional matching established.

## Appendix S10. Alternative pollinator measures

Exploratory visitor-channel and network comparisons did not establish a mechanism for the H4 richness–flower association or support a direct joint-morphology GloPL bridge. Local guild comparisons lacked adequate detection support (0/20 qualified), and the 30-island GloPL–floral bridge lacked same-island same-species matches and yielded intervals crossing zero. Full favourable, adverse and nonestimable comparisons, including bird, bumblebee and bat panels and origin-uncertainty bounds, are provided in the accompanying complete supplementary record. Full archived data access remains subject to lawful anonymous reviewer access.


## Appendix S17. Exploratory tests of pollinator functional substitution

Matched three- and six-guild comparisons did not support incremental explanatory value (21 sensitivity fits, minimum nominal p = 0.445). Visit-rate × single-visit conspecific pollen deposition weighting yielded no nominally supported rescue coefficient across 18 panels and no improvement in geographic-block cross-validation over the geographic baseline. Morphological matching had median exposure-weighted complete-pair coverage of 1.41–2.39%; only one northern island passed the 50% screen. Eleven of 18 morphology panels improved on unrestricted flow, but none improved on the geographic-plus-coverage baseline. These results do not establish functional replacement or a mechanism for H4. The complete supplementary record retains Table S17a, source citations and all qualifications; detailed model records remain in the existing extended sensitivity archive.


# 7. Interpretation, data access and supplementary figure captions

## Appendix S7. Interpretation and data access

The analyses describe recorded assemblage composition (H1–H2), experimental pollen limitation (H3) and native bee richness (H4). They cannot distinguish colonisation, lineage sorting and in-situ evolution or establish causal direction.

A separate prospective H3b validation effort stopped at the support gate before outcome unblinding because the prespecified minimum sample/publication requirements were not met. It is a design/support result, not a biological null.

Two predeclared distance-by-trait moderation families were replayed after correcting site-to-coast distance. None of the estimable interactions met the frozen buffering criterion:

| Frozen family / trait | Corrected distance × trait interaction | SE | Two-sided P | One-sided buffering P | Frozen-rule support |
| --- | ---: | ---: | ---: | ---: | --- |
| Reproductive assurance: self-compatibility | +0.04444 | 0.07414 | 0.5489 | 0.7256 | No |
| Reproductive assurance: autonomous selfing | -0.08329 | 0.07237 | 0.2498 | 0.1249 | No |
| Floral architecture: generalized form | -0.05204 | 0.09589 | 0.5873 | 0.2937 | No |
| Floral architecture: actinomorphy | +0.03413 | 0.07961 | 0.6682 | 0.6659 | No |

Selfing mating system and shallow/open tube remain support-limited under their frozen preflight gates. Autonomous selfing retains the predicted negative interaction in both frozen measurement sensitivities, but it remains statistically unsupported. Generalized form is negative in the primary and no-zero-constant fits but reverses sign in the supplemental-only sensitivity. Therefore H3b should be interpreted as an association between island-enriched states and lower average current pollen limitation, not evidence that those states flatten the isolation-associated pollen-limitation gradient.

### S7.1 Reproducibility and data access

The accompanying anonymous aggregate package provides the frozen model tables, all 28 H4 matched-link panels, the figure-display inputs and executable rendering code. The rights-filtered derivative comprises 46,274 cells; the 222,688-cell analysis ledger is not wholly redistributable. Exact raw-data refitting and lawful anonymous reviewer access are not established by aggregate replay. See the data-access statement and extended sensitivity archive for provenance and constraints.


## Appendix S18. Supplementary figure captions

Figures S2 and S10 are retained in REVIEWER_DATA.zip with their captions; Figure S11 includes the Direct-only contrasts shown in S2. Other supplementary figures retain their original identifiers.



**Figure S11. Recurrent self-compatibility and variable floral associations.** Individual isolation slopes with pointwise 95% t(G−1) intervals for broad and WCVP-compatible flora, in All and Direct-only evidence. Filled symbols indicate nominal two-sided unadjusted P < 0.05; no Holm correction or pooled score is used. Coefficients are standardized within trait, region and scope. Full estimates are in Supplementary Table S2.

**Figure S12. Floral accessibility beyond measured reproductive traits.** Regional isolation coefficients for reproductive assurance (selfing_core), generalized accessibility after conditioning on reproductive assurance, and plain colour after the same adjustment. Error bars use finite-cluster t critical values. Panel titles report the finite-cluster BH-adjusted q value for generalized accessibility in the primary all-analysis scope: support is concentrated in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913), not uniformly across regions. H2 is conditional decomposition, not causal mediation or proof of a named pollinator pathway.

**Figure S13. Floral reassembly and taxonomic composition.** (a) All eight broad Direct reproductive-conditioning slots (Table S8b); open diamonds denote matched unadjusted slopes, filled circles adjusted slopes, solid lines pointwise 95% spatial-cluster intervals and dashed lines joint genus/geography sensitivity ranges (not confidence intervals). Each row uses its own matched island cohort; n is the island count. SC, self-compatibility; autonomy, autonomous/delayed selfing. (b) Between- and within-genus components of the tropical island–candidate-mainland covariance difference (Table S9b); diamonds show their sum, not the total joint-prevalence difference. (c) Climate-disjoint radial–deep joint-prevalence contrasts decomposed into depth and conditional symmetry terms (Table S9c; different cohorts from b). These post-hoc comparisons describe composition, not causal turnover or evolutionary change.

**Figure S14. Native bee richness and northern shallow/open-tube prevalence.** (A) Native bee richness and isolation on identical depth cohorts; distance is standardised within cohort. (B) Shallow/open-tube prevalence against log10(native bee richness + 1), conditional on distance, area, climate and effort, before and after assemblage self-compatibility adjustment (SC). (C) Marginal and bee-adjusted distance–depth slopes; nominal P values. (D) Descriptive northern genus-reference composition, species loading and residual. Intervals are pointwise spatial-cluster 95% intervals; no inferential intervals on the additive components. Holm families are the original two-test upstream, 14-test endpoint and eight-test SC-conditioned families. Direct regional contrasts unsupported; no mediated effect or measured service. Retrospective comparison.



**Figure S9. Trait database construction and analytical workflow.** (a) The island-derived GBIF species roster defines the fixed angiosperm target list before quality-ordered source acquisition, evidence extraction and historical genus inference. The evidence-locked LLM route is one of several extraction routes, and model-only candidates are not Direct without source evidence. (b) Actual composition of the hash-verified Database 1.0 by axis and evidence tier; each bar has a denominator of 106,295 species, and numbers at right denote resolved cells. Low includes historical layers that were not uniformly revalidated in the final integration. (c) Weighted species-score components, minimum-information rule and analysis-specific evidence inputs.
