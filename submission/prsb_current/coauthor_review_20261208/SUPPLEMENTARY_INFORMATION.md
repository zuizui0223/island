# Supplementary information

## Reproductive assurance, floral reassembly and pollination constraints across the world's islands

Appendices S1–S7 describe the data, core analyses and limitations. S8–S9 examine paired floral architecture and candidate mainland reference composition; S10–S11 present animal-channel limitations and matched-carrier comparisons; S12 documents source citations; S13 provides additional methods and sensitivities; S14 describes the matched bee richness analysis; S15 evaluates tube-depth denominators; S16 evaluates retrospective plant-assembly alternatives to the tropical symmetry–depth response; S17 integrates the 19–21 December retrospective extensions by H1–H4. Table S2b reports the separate numerical sensitivity. Literature citations refer to the main manuscript reference list. Some table filenames retain earlier hypothesis labels (former H3 = H3a; former H4 = H3b).

The geography correction is a post-hoc repair of a known exposure mismatch. H3b is post-hoc functional triangulation. Neither is reclassified here as prospective confirmation.

---

# Appendix S1. Corrected geography and analysis scope

## S1.1 Corrected island universe

The plant analysis contains 8,264 island units. One GSHHG split component corresponding to continental Eurasia was excluded after the geography audit. The broad H1 analytic union contains 4,379 islands.

The original exposure calculation compared GSHHG island geometry with coarser Natural Earth continental polygons. Within the broad H1 union, 1,113 islands therefore received spurious zero distance. Recalculation against continental coastlines reconstructed from the same GSHHG 2.3.7 high-resolution archive assigned positive distance to all 1,113.

For GloPL, exposure is calculated from study-site coordinates. Of 1,248 unique GloPL sites, 996 lie on seeded continental land and legitimately retain zero distance.

### Table S1. Data and geography summary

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

## S1.2 Distance algorithm and validation

Isolation is the minimum coastline-to-coastline separation between minor great-circle arcs on a mean-radius sphere (R = 6371.0088 km). Continental siblings are reconstructed before distance calculation and artificial dateline split edges are omitted. Segment indexing uses triangle-inequality pruning followed by exact arc minima.

Machine-readable receipts:

- results/geography_20260924/spherical_geometry_validation.json
- results/geography_20260924/distance_same_coastline_audit.json
- results/geography_20260924/corrected_universe_exclusion.csv
- results/geography_20260924/formerly_zero_islands_recalculated.csv
- results/geography_20260924/glopl_corrected_site_distances.csv

The numerical validation checks the implementation, not metre-scale accuracy of the coastline source.

---

# Appendix S2. Island floras, trait evidence and redistribution boundary

Observed island floras were assembled from GBIF occurrence records assigned to island units. Trait evidence was normalized to a fixed accepted-species axis and retained source provenance.

### S2.1 Interpretation of GBIF-observed island floras

GBIF occurrence records document reported presences and are not standardized equal-effort species inventories, measures of plant abundance or reliable evidence that an unreported species is absent. The island-by-species layer therefore describes **recorded assemblages**, not complete island-wide species lists. Islands with no usable records were not converted to trait zeros.

Coverage can vary with access to islands and collecting institutions, research history, digitization, survey season and taxonomic interest. Non-random collecting practices can also be related to the traits of plants that observers collect or identify [37,38]. Thus the probability that a species enters the observed flora may depend on island isolation and the traits being analysed. On small islands, species-identification or coordinate uncertainty may affect assignment to a particular island polygon; this is a distinct problem from the GSHHG coastline-distance repair.

The present H1 regressions include island area, climate and spatial-block robust uncertainty, but **do not estimate occurrence-detection probabilities, equalize survey effort or establish comparable sampling completeness**. These controls do not remove effort-related observation bias. Neither the size nor sign of residual bias is estimable from the occurrence compilation alone. Independent floristic checklists or standardized repeat surveys would be required to assess coverage and detection directly.

### S2.2 Trait evidence, missingness and floristic origin


The scientific trait database contains 106,295 accepted angiosperm species and three raw evidence axes:

1. flower colour;
2. floral structural complexity;
3. reproductive assurance.

Of 318,885 possible species × axis cells, 222,688 are resolved (69.83%). Species-direct High/Medium evidence forms the Direct-only sensitivity. The primary all-analysis scope additionally admits validated lower-confidence evidence where direct evidence is unavailable. Missing trait information remains missing rather than becoming trait absence.

The full scientific ledger is identified by SHA-256:

a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a

The rights-filtered public derivative contains 46,274 redistribution-authorized cells and is archived separately. See DOI 10.5281/zenodo.22704973 for the authorized derivative (not the full input database).

This public derivative is not the complete scientific analysis ledger. All 176,414 cells omitted from the public derivative contributed to the scientific ledger. Of these, 176,413 await source-specific rights review and one awaits semantic review.

Supporting documentation:

- docs/CHAPTER1_DATABASE_RIGHTS_AUDIT.md
- docs/CHAPTER1_DATABASE_PUBLIC_SUBSET.md
- config/chapter1_database_versions/v1.0.0.yml
- Data-rights plan (author-only; not supplied with blinded materials)

---

# Appendix S3. Final traitwise t inference without multiplicity correction

### H1: seven separate trait responses

The primary analysis is broad contemporary island flora with All evidence. Each of seven binary traits is fitted separately in each of four regions by beta-binomial logit regression, adjusting for standardized corrected log isolation, log island area and climate PC1–4. Reproduction, colour and structure are labels, not aggregate scores. Spatial-block sandwich standard errors use a finite-cluster t reference with G−1 degrees of freedom and pointwise 95% intervals. All individual p values are two-sided and unadjusted; no Holm correction is applied. The final rule was user-approved after comparison of alternatives on 4 October 2026 and is retrospective, not preregistered. Individual significance does not establish family-wise significance or formal differences between regional slopes.

WCVP regional-native-compatible flora is the sole active origin sensitivity; Direct-only is a separate evidence-quality sensitivity. Both use the identical model and inference rule. WCVP compatibility retains existing source-native records and upgrades unresolved records only under accepted TDWG-L3 native-range compatibility; introduced records are not overwritten. This establishes regional compatibility rather than exact focal-island nativity. H2–H3b and their previously defined functional covariates are unchanged.

### Table S2. Final traitwise H1 results

The active machine-readable H1 table is:

- submission/chapter1_current/supplement/Table_S2_H1_traitwise.csv

It contains all 112 final fits (All/Direct-only × broad/WCVP × four regions × seven traits), their finite-cluster t intervals and pointwise two-sided P values. All 112 fits were reported as converged in the original analysis. Earlier joint/vector H1 tables are retained only as historical provenance and are not active submission inference.

### H1: recurrent reproductive responses with regional floral differences

In the original analysis all 112 fits were reported as converged. Primary All evidence supports 17 of 28 individual associations at nominal two-sided P < 0.05, the same set of significant traits as the original poster's normal approximation. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted p values are reported in results/h1_final_traitwise_t_20261004/traitwise_results.csv.

## S3.1 H1 input recovery and conditional concentration-boundary sensitivity

All seven original H1 input hashes, five frozen result CSV hashes and the three original model modules were verified. The WCVP-compatible roster reproduced the original counts (513,320 island-by-species records on 2,372 islands before trait/covariate filtering). We reran the original analysis on 18 December 2026 using the recorded Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1 versions, with pandas 2.2.3 and single-threaded BLAS on Linux. The original operating system, BLAS build and pandas version remain unverified. All 112 model identities and sample counts matched. We required convergence, agreement on eight discrete fields and an absolute difference no greater than 10⁻⁷ + 10⁻⁵ × |original value| for each of seven quantities (slope, standard error, both confidence limits, two-sided P value, effective cluster count and maximum cluster variance share).

Strict agreement held for 93 of 112 models (26/28 Broad All, 24/28 Broad Direct, 22/28 WCVP All and 21/28 WCVP Direct). Of 111 converged fits, 110 met the slope tolerance and all retained the original slope sign and nominal decision. The northern high-latitude WCVP All model for generalised form (234 islands) failed to converge even after retry. We excluded this fit from comparisons of signs and decisions. All 16 self-compatibility slopes met tolerance. Two northern high-latitude fits differed in P alone (WCVP All) or in P, the lower confidence limit and effective cluster count (Broad Direct).

Table S2c (Table_S2c_H1_replay.csv) links each refit to the concentration classification in Table S2b. All 86 interior fits met the strict criteria, compared with seven of 26 at the upper bound (log concentration = 12). At this bound the original central difference crosses a clipping threshold when estimating curvature. This could affect numerical precision, although the comparison cannot isolate the cause of the discrepancies.

A separate retrospective sensitivity retained all 112 slots, the original beta-binomial likelihood, covariates, island counts, spatial blocks and log-concentration bounds (−6, 12). Before executing this sensitivity, we fixed the following rule: initialise with the original bounded optimiser, designate a bound if the initial concentration is within 10^-7 of it, and solve the smooth score equations with analytic curvature on the designated free coordinates. Use one hybrid root solve per slot (xtol = 10^-10, maxfev = 200), require a positive-definite active negative Hessian, finite and unclipped values, and a projected-score infinity norm per island no greater than 10^-8, including the appropriate bound-gradient sign. At an active bound, concentration is fixed and only the coefficient block is used for the cluster sandwich; in the interior, concentration remains a free nuisance parameter. Finite-cluster t inference uses the number of free coordinates in the correction. Analytic derivatives and the conditional sandwich were checked on synthetic data before the empirical run.

### Table S2b. Conditional boundary-sensitivity results

| Evidence/flora | Accepted slots | Upper bound | Interior | Original nominal support | Sensitivity nominal support |
|---|---:|---:|---:|---:|---:|
| Broad All | 28 | 5 | 23 | 17 | 17 |
| WCVP All | 28 | 7 | 21 | 10 | 10 |
| Broad Direct | 28 | 6 | 22 | 15 | 15 |
| WCVP Direct | 28 | 8 | 20 | 11 | 11 |
| Total | 112 | 26 | 86 | 53 | 53 |

All slots passed the fixed numerical criteria, including 11 upper-bound slots with non-progress solver flags (101 normal success flags). The maximum projected-score norm per island was 5.421 × 10^-12. Upper-bound slots numbered 21 in northern high latitudes and five in southern extratropical floras. No coefficient sign or nominal decision changed relative to Table S2. The maximum absolute coefficient difference was 5.21 × 10^-6, the maximum absolute P-value difference 0.00182 and the maximum relative standard-error difference 0.533%. The previously nonconvergent original-replay slot met the conditional criteria (beta = 0.06276, P = 0.05678; original P = 0.05731). Neither P value fell below 0.05. The conditional result does not resolve the original convergence failure. Table_S2b_H1_boundary_sensitivity.csv records the rounded 112-slot readback (keys, numerical status, face, root status, estimate, standard error, two-sided P, residual and active Hessian condition number). Root status 5 indicates lack of progress; acceptance here is based on the fixed score, boundary and curvature criteria, not the flag alone.

This sensitivity evaluates conditional local stationary solutions, not a unique global maximum or unconditional inference after selecting a boundary. It is a same-data numerical robustness analysis, not independent ecological confirmation. It neither replaces Table S2 nor certifies strict reproduction of the original fit; all H1 nominal tests remain pointwise and unadjusted. No source redistribution or reviewer-access permission follows from recovering the inputs.

# Appendix S4. H2 conditional decomposition and raw floral patterns

H2 separates measured reproductive assurance from additional floral response.

The species-level selfing_core score uses compatibility, mating system and autonomous-selfing capacity only. The generalized_accessible score summarizes generalized floral form, actinomorphy and shallow/open tube.

The fitted model family includes:

selfing_core ~ isolation + area + climate

generalized_accessible ~ isolation + selfing_core + area + climate

plain_colour ~ isolation + selfing_core + area + climate

Persistence of an isolation coefficient after adjustment for selfing_core is conditional decomposition, not mediation.

### Table S3. Complete H2 conditional decomposition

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

## S4.1 Complete-three-component selfing sensitivity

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

## S4.2 Raw colour and colour × architecture results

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

---

# Appendix S5. H3a experimental pollen limitation

GloPL pollen limitation is the log response ratio of reproduction after supplemental pollen addition versus natural pollen receipt. Positive values indicate increased reproduction after added pollen.

The corrected analysis contains 2,969 experimental rows, 1,408 publication × coordinate × measurement cells, 1,248 unique sites and 919 publications. Each publication contributes total analysis weight one. Uncertainty is publication-cluster robust.

### Table S5. H3a pollen-limitation models

Machine-readable table:

- submission/chapter1_current/supplement/Table_S5_H3_pollen_limitation.csv

| Analysis | β distance | SE | Two-sided P | Cells | Publications | Sites |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Primary | 0.09191 | 0.03806 | 0.01594 | 1,408 | 919 | 1,248 |
| Supplemental-only | 0.04410 | 0.04351 | 0.31134 | 828 | 470 | 736 |
| No-zero-constant | 0.09089 | 0.03865 | 0.01891 | 1,375 | 912 | 1,238 |

The primary and no-zero-constant models support a positive isolation association. Supplemental-only remains positive but unsupported. H3a tests current pollen limitation, not a measured decline in pollinator abundance or visitation.

### Table S5b. Offshore-gradient robustness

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

---

# Appendix S6. H3b exact-species functional triangulation

H3b exact-matches the literal H2 species scores to GloPL. Matching uses only case normalization and underscore/space normalization; synonym rescue and genus fallback are not used.

The model is:

pollen limitation ~ H2 score + corrected isolation + geographic context + measurement conditions

Each publication again contributes total weight one and uncertainty is publication-cluster robust.

### Table S6a. Exact H2-score bridge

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

### Table S6b. Atomic-trait H3b sensitivities

Primary atomic estimates are reported with finite-publication t inference:

| Trait | β trait state | SE | Two-sided P | Species | Publications |
| --- | ---: | ---: | ---: | ---: | ---: |
| Self-compatibility | -0.11885 | 0.08246 | 0.1502 | 499 | 429 |
| Autonomous selfing | -0.44492 | 0.08020 | 4.85 × 10^-8 | 558 | 469 |
| Generalized form | -0.18448 | 0.09174 | 0.04543 | 246 | 246 |
| Actinomorphic symmetry | -0.38076 | 0.08697 | 1.47 × 10^-5 | 582 | 479 |

Selfing mating system and shallow/open tube did not pass their parent support gates for atomic H3b promotion.

H3b is explicitly post-hoc functional triangulation. It does not identify historical mediation.

---

# Appendix S7. Inferential boundaries, reproducibility and data availability

The four hypotheses contain five evidentiary comparisons with distinct observational units.

1. Assemblage pattern (H1): seven trait-specific associations between current recorded island-flora composition and isolation. The matched-carrier test does not establish differential recurrence of reproductive versus floral families (S11.1).
2. Conditional and joint composition (H2): in supported scopes, measured reproductive assurance does not statistically absorb all floral-accessibility association. Taxonomic accounting and conditional comparisons are not causal mediation.
3. Contemporary reproductive constraint (H3a): pollen-addition responses are associated with site-to-coast distance. This is not a measure of pollinator abundance, visitation or historical pressure.
4. Functional correspondence (H3b): exact-species trait scores are associated with lower average current pollen limitation. This is post-hoc triangulation using the same GloPL source as H3a, not independent confirmation or demonstrated attenuation of the isolation gradient.
5. Animal-side correspondence (H4): published native bee richness is negatively associated with isolation on two matched cohorts, and with shallow/open-tube prevalence in the northern-midlatitude cohort. The tropical and direct regional contrasts are unsupported; marginal isolation–depth slopes and specific pollinator mechanisms remain unresolved (S14). This is not evidence that bee richness mediates an isolation effect or accounts for the H2 tropical response.

The unobserved historical edges are:

past isolation-associated pollination environment and mate availability → selection / sorting / persistence → present trait composition

Current trait composition may also influence observed pollen limitation and pollinator richness. The current analysis does not distinguish species sorting, differential colonization/persistence and within-lineage evolutionary change, or establish direction of causation between plant and animal assemblages.

A separate prospective H3b validation effort stopped at the support gate before outcome unblinding because the prespecified minimum sample/publication requirements were not met. It is a design/support result, not a biological null.

The two earlier predeclared GloPL distance-by-trait moderation families were also replayed after the 24 September geography correction, using the exact archived matched effect rows, trait states, support decisions, models and sensitivities. Before distance replacement, the replay reproduced the frozen estimates to a maximum absolute difference of 3.93 × 10^-14. Correcting the exposure did not rescue either buffering family.

| Frozen family / trait | Corrected distance × trait interaction | SE | Two-sided P | One-sided buffering P | Frozen-rule support |
| --- | ---: | ---: | ---: | ---: | --- |
| Reproductive assurance: self-compatibility | +0.04444 | 0.07414 | 0.5489 | 0.7256 | No |
| Reproductive assurance: autonomous selfing | -0.08329 | 0.07237 | 0.2498 | 0.1249 | No |
| Floral architecture: generalized form | -0.05204 | 0.09589 | 0.5873 | 0.2937 | No |
| Floral architecture: actinomorphy | +0.03413 | 0.07961 | 0.6682 | 0.6659 | No |

Selfing mating system and shallow/open tube remain support-limited under their frozen preflight gates. Autonomous selfing retains the predicted negative interaction in both frozen measurement sensitivities, but it remains statistically unsupported. Generalized form is negative in the primary and no-zero-constant fits but reverses sign in the supplemental-only sensitivity. Therefore H3b should be interpreted as an association between island-enriched states and lower average current pollen limitation, not evidence that those states flatten the isolation-associated pollen-limitation gradient.

Reproducibility surface:

- results/geography_20260924/corrected_trait_moderation_replay_20261003/
- validation workflow run 37094533233; artifact 11263028661

## S7.1 Deterministic supplementary tables

The generated table manifest is:

- submission/chapter1_current/supplement/SUPPLEMENT_TABLES_MANIFEST.json

It records source and output SHA-256 hashes and supports byte-for-byte table rebuilds through:

- scripts/submission/build_chapter1_supplement_tables.py

Generated active tables:

- Table_S1_data_summary.csv
- Table_S2_H1_traitwise.csv
- Table_S3a_H2_all_finite_cluster.csv
- Table_S3b_H2_direct_finite_cluster.csv
- Table_S5_H3_pollen_limitation.csv
- Table_S6a_H4_scores.csv

Atomic H3b sensitivities are reported in the SI text from the corrected atomic source table; earlier H1 joint/vector and domain tables remain historical provenance only.

Table S4 is intentionally represented by the complete corrected raw-pattern file family rather than by one oversized duplicated table.

## S7.2 Submission data-policy boundary

The rights-filtered trait derivative is publicly archived; the authorized subset is available at DOI 10.5281/zenodo.22704973. The complete 222,688-cell scientific analysis ledger is not yet wholly redistributable.

Data and code access must be reviewed with the Proceedings B editorial office before submission. Third-party legal/reuse permissions are not automatically waived; permissible paths require either:

1. redistribution rights for the analysis-used trait cells are closed; or
2. the editors explicitly approve a legal/licensing exception and reviewer-access/reconstruction plan that is lawful for the affected source records.

See:

- submission/prsb_current/DATA_ACCESS_GATE.md
- config/chapter1_editorial_target.json

## S7.3 Reproducibility receipts

- results/geography_20260924/repository_replay_verification.json
- results/geography_20260924/refit_completion.json
- results/geography_20260924/raw_pattern_refit_completion.json
- results/geography_20260924/h1_direct_northern_high_convergence_audit.json

This Supplementary Information is descriptive of the current corrected scientific surface; it does not replace permanent data/code archiving.


---

# Appendix S8. Post-hoc depth-dependent floral symmetry response

This appendix accompanies the post-hoc H1–H2 extension; the original analyses in Appendices S1–S7 are unchanged. All outputs below derive from the own GBIF occurrence-based island flora and own species-Direct trait evidence, with the pinned corrected geography. No official GIFT island checklist is used. The separate island–candidate-mainland descriptive comparison uses official GIFT mainland donor lists only. Original data rights restrictions remain in force.

## S8.1 Estimand and support

Among species with both unambiguous recorded radial/bilateral symmetry and shallow/open or deep tube states, define for island i:

D_i = p(radial | deep, i) − p(radial | shallow/open, i).

Exclude intermediate depth, asymmetric, unresolved and multistate records; require at least five species in each depth group and at least ten paired carriers. A companion marginal contrast is p(radial) − p(shallow/open) on a common carrier set. Regress these proportions against the raw H1 log-distance transform with area, four climate PCs, log carrier count and documented coverage, using equal island weights and finite spatial-cluster t inference. Require at least 50 islands, 10 blocks and full rank. The eight regional contrast slots include failures in Holm adjustment. The separate tropical-minus-northern-midlatitude contrast family uses matched 5–95% exposure support; it is not a robust demonstrated region interaction. The H1 primary traitwise beta-binomial results are unchanged. High-only, literal-native and n≥30 variants are nested sensitivities.

### Table S8a. All regional and cross-region pair contrasts

Machine-readable full 60 slots: `Table_S8a_flower_pair_isolation.csv`; detailed individual cell slopes in original anonymous receipt [anonymous reviewer access pending editorial approval]. The following is the broad Direct conditional n≥10 subset, not all fit slots.

| Region | Islands | Blocks | Slope | 95% spatial interval | Holm p | Joint sensitivity |
|---|---:|---:|---:|---|---:|---|
| northern_midlatitude | 604 | 53 | 0.00198 | [-0.01007, 0.01404] | 1.000 | [-0.01772, 0.02087] |
| northern_high_latitude | 6 | 2 | — | — | not fitted | — |
| tropical | 257 | 66 | 0.02762 | [0.01539, 0.03985] | 0.0002206 | [0.00510, 0.04943] |
| southern_extratropical | 42 | 17 | — | — | not fitted | — |
| tropical_minus_north_mid | 570 | 79 | 0.03603 | [0.00926, 0.06281] | 0.01798 | [-0.00846, 0.08188] |

Unsupported slots retain p=1 for the planned adjustment but are not reported as tested null effects. Joint ranges use 499 coherent positive genus weights and geographical block resampling, not calibrated confidence intervals. Results are outcome-motivated, not independent confirmations. The original source artifact is SHA-pinned, not newly redistributed.

## S8.2 Evidence-grade and matched-island diagnosis

The broad tropical conditional slope was 0.02762 (257 islands); on the 62 High-only eligible islands the broad estimate was 0.00970. Changing to High-only on the same islands and broad covariates gave 0.00147. The paired High-minus-broad slope difference was -0.00822, interval [-0.02564, 0.00920], P=0.3423. Original High-only covariates give -0.00072. These are distinct species rosters, not repeat measurements or evidence of grade equivalence. The tropical literal-native conditional n=44 fails support. Original WCVP-compatible replay artifacts were unavailable during the extension, so no substitute or claim of native validation is made. Their subsequent recovery for H1 did not rerun this extension.

Table S8d, all grade diagnostic estimates: `Table_S8d_grade_matched_diagnostic.csv`. Signed change identity and source receipt: grade result [anonymous reviewer access pending editorial approval].

## S8.3 Measured reproductive assurance

Use the original species-Direct H2 state audit and equal-weight selfing_core definition (at least two informative components); complete-three-component and separate SC and autonomous/delayed capacity sensitivities. The reproductive mean uses either all scored flora or the reproductive-known subset of the morphology carriers. Require at least ten scored reproductive species and the original fit support. Baseline and adjusted slopes use identical islands within each row; the rows are not mutually independent. Joint sensitivity reweights both response and reproductive mean with the same genus multipliers; nuisance covariates and cohort remain fixed. Holm over eight score × roster slots per scope.

### Table S8b. Reproductive conditioning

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

## S8.4 Depth-specific decomposition

On the exact same mask and covariates, the difference of the two component slopes equals the slope of D_i to numerical precision. The two additional unconditioned H1 component tests form a Holm2 family. H2 component estimates are descriptive. All four fitted difference slopes reproduce their parent outputs.

### Table S8c. Depth-specific slopes

| Roster / score | Islands | Radial among deep | Radial among shallow/open | Difference |
|---|---:|---:|---:|---:|
| none / none | 257 | 0.01988 | -0.00774 | 0.02762 |
| whole_flora / min2 | 244 | 0.01516 | -0.00451 | 0.01967 |
| pair_carriers / SC | 188 | 0.01837 | -0.00626 | 0.02463 |
| pair_carriers / autonomy | 106 | 0.01382 | -0.00707 | 0.02089 |

All 12 component/contrast rows with intervals: `Table_S8c_depth_specific_components.csv`. The deep component is the better-supported contributor. The shallow/open negative unconditioned slope is nominally and Holm2 supported in the spatial model but its joint-weight range crosses zero. The whole-flora min2 and pair-carrier SC deep component remain positive in the joint sensitivity; autonomy-adjusted deep component does not, although the contrast stays positive.

**Figure S8. Depth-dependent symmetry response.** (a) radial prevalence slopes in the two tube-depth groups. (b) Paired difference. Solid intervals denote 95% spatial-cluster intervals; dashed ranges denote 2.5–97.5% joint genus/geography sensitivity, not confidence intervals. Each row has its own fixed cohort, shared by both components. Slopes are absolute proportions per unit raw H1 log-isolation transform, not the standardized original H1 beta-binomial slopes.

## S8.5 H3b joint architecture support

The exact-species GloPL morphology bridge was assessed before outcome fitting. Require 50 total species, 30 publications, and at least ten distinct species and five publications per each of the four morphology cells. All four planned panels fail, with 32 global and eight tropical matched species before selfing adjustment. No effect estimated.

Table S8e: all 16 cell-support rows: `Table_S8e_GloPL_joint_support.csv`; verified support receipt [anonymous reviewer access pending editorial approval]. Original H3b remains the exact-score functional bridge, not evidence of a depth-dependent pollen-limitation mechanism. H3a/H3b share GloPL experiments.

## S8.6 Reproducibility and claim ceiling

Each receipt records the original successful run/head, artifact ID, reported ZIP SHA256 and anonymous stdout results. Aggregate table assembly checks original receipt identity and numerical schema; no new biological model is fitted. The supplemental results are exploratory, scope-dependent and do not identify evolutionary change, a particular pollinator, approach mechanics, nectar accessibility or historical mediation. All H1–H3b original submission files and selectors are unchanged.

## S8.7 Local genus-margin diagnostic

On the original tropical paired-carrier masks, write R for the number of radial species, D and S for the numbers of deep and shallow/open species, and X for the radial-deep count. The observed response is X/D − (R−X)/S. Within each island and genus, the fixed-margin expectation of X is the product of the radial and deep counts divided by the number of paired carriers in that genus. Sum over genera and substitute this expectation into the conditional contrast. Repeating within genus and joint evidence grades provides a second expectation. The observed slope on the original covariate design is the exact sum of the genus expectation, incremental grade term and remaining association. These expectations use observed local trait margins and therefore are not held-out predictions.

A planned species-coherent null would permute symmetry once per species within genus and joint grades, with depth and the island occurrence matrix fixed, recomputing the local expectation for each of 1,999 draws. No stratum in the primary cohort contained variation in both symmetry and depth, so the test was not estimable. The local expected slopes equalled the observed slopes in every fitted cohort. This is an identifiability limitation, not evidence of absence of a within-lineage effect or proof that genus turnover caused the observed pattern. Zero incremental grade component does not exclude documentation bias.

### Table S8f. Local genus-margin accounting

| Cohort | Islands | Blocks | Observed slope | Genus expectation | Within-stratum residual | Exchangeable strata |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Broad n≥10 | 257 | 66 | 0.02762 | 0.02762 | 0 | 0 |
| Broad n≥30 | 122 | 49 | 0.02345 | 0.02345 | 0 | 0 |
| High-only | 62 | 30 | -0.00072 | -0.00072 | 0 | 0 |
| Literal native | 44 | 17 | — | — | — | — |

All four slots, including grade increment and null support, are retained in Table_S8f_local_genus_margins.csv. There is no permutation P value for any fitted slot. The primary broad cohort contains 718 species in 371 genera; 14 islands contain a genus–grade stratum with both depth classes, but there is no joint-variable exchangeable stratum. The literal-native cohort fails the original island-count threshold.

## S8.8 Geographic transport of paired floral composition

In each held-out spatial block, exclude all accepted paired-trait species recorded anywhere in that block from training, even if the same species occurs in other blocks. Primary donors are documented non-tropical floras; other tropical blocks form a nested sensitivity. Use unique donor species, rather than occurrence counts. Require at least 100 donor species, ten donor blocks and both depth categories. For each genus, estimate four joint category frequencies with smoothing of five pseudo-observations toward the donor-only Jeffreys-smoothed prior (0.5 per cell). Unseen genera use the donor prior. This analysis supplies observed paired-carrier genera at prediction time and uses the original trait-conditioned eligibility mask. It is not a geography-only forecast, a prediction of genus entry or establishment, or a new sample independent of the original database. No first-source-region embargo is available in this pinned geography.

Compare three mixtures: donor-only blind prior, equally weighted represented genera, and represented genera weighted by their observed paired species counts. The observed category vector q and predicted vector p give squared category error ||q−p||²; differences in this error equal differences in multiclass Brier loss on the same carriers. Also report log loss and squared error in the conditional contrast. Average paired gains within geographic blocks, then equally across blocks. The 499 fixed-fold resampling ranges describe sensitivity to block weighting, not calibrated confidence intervals, because folds and taxa overlap. Species- and genus-equal gains use per-species mean loss across held-out occurrences. Fit predicted conditional contrasts to the same H1 covariate design; the slope differences telescope exactly. No new significance family is assigned.

### Table S8g. Held-out composition and isolation response

| Cohort | Donors | Scored / planned islands | Brier gain weighted vs blind | Observed slope | Weighted prediction slope |
| --- | --- | ---: | ---: | ---: | ---: |
| Broad n≥10 | Non-tropical | 257 / 257 | 0.05087 | 0.02762 | 0.00397 |
| Broad n≥10 | Other tropical | 257 / 257 | 0.04232 | 0.02762 | 0.00371 |
| Broad n≥30 | Non-tropical | 122 / 122 | 0.04696 | 0.02345 | 0.00262 |
| Broad n≥30 | Other tropical | 122 / 122 | 0.03875 | 0.02345 | 0.00105 |
| High-only | Non-tropical | 62 / 62 | 0.01828 | -0.00072 | -0.00234 |
| High-only | Other tropical | 31 / 62 | — | — | — |
| Literal native | Non-tropical | — / 44 | — | — | — |
| Literal native | Other tropical | — / 44 | — | — | — |

The primary non-tropical donor panel yields conditional-contrast RMSE of 0.25145, 0.21317 and 0.15992 for the blind, equal-genus and species-count-weighted mixtures respectively. Block-equal Brier gains are 0.01905 for equal-genus versus blind and 0.03182 for weighted versus equal-genus; corresponding fixed-fold sensitivity ranges are [0.01587, 0.02256] and [0.02675, 0.03752]. Both increments are positive under species- and genus-equal weighting for non-tropical donors. Under other tropical donors, genus-equal weighted-versus-equal increments are negative in both broad cohorts. The High-only other-tropical comparison is not completed because six folds fail donor support; no reduced-support result is substituted. Both native slots fail the original parent gate. Table_S8g_genus_transport.csv retains all eight panels, score comparisons, resampling ranges, taxon-equal sensitivities and donor support. Composition skill is not successful transfer of the isolation gradient.

## S8.9 Evaluation-only donor support decomposition

Split each island's observed and predicted four-cell proportions into contributions from carriers with at least one eligible donor congener and those with none. Denote predicted contributions Pk and Pu, and observed contributions Qk and Qu. For the nonlinear conditional contrast f, the supported contribution to residual f(Qk+Qu)−f(Pk+Pu) is the average of f(Qk+Pu)−f(Pk+Pu) and f(Qk+Qu)−f(Pk+Qu). The unsupported contribution is the analogous average over the two orders. These two contributions sum exactly to the residual; the same identity holds for their regression slopes on the fixed design. Observed target categories are used solely after prediction in this two-factor Shapley accounting. For the category error, project each signed vector difference onto their sum; the two signed projections sum to squared error, but are not independent or causal fractions. All archived original forecast fields were reproduced within absolute tolerance 10^−10 before the decomposition.

### Table S8h. Donor support and residual isolation slope

| Cohort | Donors | Residual slope | Supported genera | Unsupported genera | Unsupported carrier mass |
| --- | --- | ---: | ---: | ---: | ---: |
| Broad n≥10 | Non-tropical | 0.02365 | 0.01298 | 0.01066 | 0.53476 |
| Broad n≥10 | Other tropical | 0.02391 | 0.01383 | 0.01008 | 0.47052 |
| Broad n≥30 | Non-tropical | 0.02083 | 0.00874 | 0.01209 | 0.54862 |
| Broad n≥30 | Other tropical | 0.02241 | 0.00858 | 0.01383 | 0.47821 |
| High-only | Non-tropical | 0.00162 | 0.00187 | -0.00025 | 0.70116 |

Full eight-slot accounting, including unsupported panels, is in Table_S8h_genus_transport_coverage.csv. In the primary non-tropical panel, mean carrier proportions with zero, one, two to four, or at least five donor species are 53.48%, 14.55%, 13.26% and 18.71%. Both residual components are positive in the broad cohorts, but their relative sizes depend on carrier threshold. The unsupported component is larger at n≥30; no universally dominant source of slope error is established. Supported genera can be sparsely sampled; shrinkage and documentation remain explanations of prediction error. Neither component measures evolutionary change or the effect of collecting new data. No new statistical test is assigned to the decomposition. All results remain exploratory same-database diagnostics, and no revised H3b joint morphology model was fitted.

---

# Appendix S9. Reproductive strategies and source-relative floral composition

The following archived analyses use the project-assembled GBIF occurrence-derived target flora (4,505 parent islands) and integrated species-level Direct evidence. The historical identifier GIFT4505 refers to this target roster, not official GIFT island checklists. Official GIFT native mainland floras (748 candidate regions in the pinned donor input) serve as comparison pools [24]. They are not demonstrated ancestral sources. Geographic nearest-five (k5) and geography-filtered climate-nearest-ten definitions, pooled versus first-ranked pools, inclusive versus focal-name-disjoint rosters and origin/grade sensitivities are retained only where present in the original design. Different cohorts and weights do not constitute independent replications. All comparisons are exploratory unless already designated part of the frozen H1–H3b. The exact source and software provenance inventory is maintained in the author-only audit; a lawful anonymous access route is pending.

## S9.1 Reproductive strategies on common carriers

Use high/medium species-Direct unambiguous compatibility, mating system and autonomous/delayed selfing states. For the common-carrier SC versus mating-system test, retain the same species with both known reproductive states and colour, form and symmetry recorded. Each island and its nearest-five potential mainland pool is sampled at 20 species, without replacement, in 20 replicates. Each draw supplies both reproductive fractions; subtract source from island and then compare the two differences. Geographic blocks and first-rank source signatures are alternative equal-weight sensitivity groupings.

### Table S9a. Northern-midlatitude same-carrier reproductive contrasts

| Origin scope | Islands | SC | Mating-system selfing | Selfing minus SC |
| --- | ---: | ---: | ---: | ---: |
| All recorded | 606 | −0.05023 | +0.01958 | +0.06981 |
| Literal native | 45 | +0.04821 | +0.10879 | +0.06057 |

The corresponding block intervals for the differences of contrasts are [0.04827, 0.09228] and [0.01080, 0.10930]; first-source-equal values are +0.07268 [0.05527, 0.09003] and +0.06617 [0.02350, 0.10596]. Broad SC interval [−0.07488, −0.02838]; broad selfing [−0.01065, 0.05061]. Native SC [0.01592, 0.07516] and selfing [0.05830, 0.15193]. Northern-high same-carrier n=31, five blocks and three sources, does not support a further regional inference; tropical and southern intersections fail the original report threshold. Trait-specific (not common-carrier) broad northern-midlatitude contrasts are SC −0.03926 (721 islands), mating-system +0.03577 (638) and autonomy +0.03051 (57; interval crosses zero). On the same 67 native-SC eligible islands, native-minus-all SC share +0.06213 [0.03719, 0.09331]; for 49 mating-system islands +0.08499 [0.05790, 0.11391]. Absolute source contrast and roster selection must not be confused with the recurrent H1 isolation slope. A positive difference does not imply self-incompatible plants self or that one reproductive state causes the other.

## S9.2 Joint architecture relative to candidate sources

With truly paired, single-state symmetry and depth, define the joint frequency J = p(symmetry) p(depth) + covariance, computing the product and covariance within each roster. Island-minus-source covariance is decomposed into between- and within-genus components. The between term depends on genus weights and genus-level marginals; it is not a causal turnover estimate.

### Table S9b. Joint morphology contrasts (percentage points)

| Scope / pair | Islands | Joint difference | Covariance difference | Between genera | Within genera |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tropical radial × deep | 666 | +10.989 | +4.018 | +4.057 | −0.039 |
| Tropical bilateral × deep | 666 | −1.368 | −3.425 | −3.639 | +0.214 |
| Tropical tubular/bell × deep | 598 | +5.172 | −1.097 | −1.634 | +0.537 |
| Native tropical radial × deep | 96 | +12.63 | +7.08 | — | — |
| Native tropical bilateral × deep | 96 | −6.58 | −6.60 | — | — |

Broad radial-deep block interval [8.958,13.313] pp; bilateral-deep [−2.68,−0.05]; tubular/bell-deep [3.82,6.61]. Native joint intervals [8.64,17.11] and [−8.82,−4.17]. Covariance intervals for broad radial, bilateral and tubular/bell pairs are [3.1737,4.9234], [−4.3149,−2.5685], [−1.9404,−0.2753] pp. The form category overlaps symmetry categories; do not sum all three joint frequencies or infer a conditional radial proportion. A later k5-disjoint cohort (1,579 northern, 670 tropical islands) gave raw tropical-minus-northern radial-deep minus bilateral-deep difference +0.108934 [0.077743,0.141316]. The four donor variants gave +0.100653 to +0.124492; all 96 support-qualified residual tests failed Holm correction (minimum 0.384). For High-only tropical, residual +0.046200, raw permutation p=0.004, Holm p=0.384; five genera account for 74.97% of absolute contributions, and subtracting their fixed-design contributions leaves +0.003122. Matched-grade results did not survive correction. Native regional gates failed. Historical oceanic–continental and LGM-unconnected–connected raw radial/deep contrasts (+6.69/+6.90 pp) are retained as exploratory source-history sensitivity; overlapping geological histories and incomplete ancestry audit preclude independent geological inference. A separate documented carrier-completeness sensitivity reversed the broad tropical radial-minus-bilateral deep source contrast when all four floral axes were required. This is a change of documented carrier eligibility, not a correction for missing data; the broad contrast cannot be generalized to complete-case cohorts. Detailed quantitative analysis of repertoire and carrier selection is archived separately, with reviewer access subject to the same source-rights and editorial access review.

## S9.3 Depth conditional composition and regional factorization

For deep and nondeep categories require at least ten carriers in both groups on target and donor sides. Full 3 × 4 categorical tables retain asymmetric symmetry and intermediate depth where recorded; do not equate these cohorts to S8's two-depth restriction. Source comparisons use disjoint and inclusive pools, geographic and climate filtering and common eligible islands. Block and source group bootstraps and shared genus weights assess sensitivity. For J = d q, with d = P(deep) and q = P(radial | deep), the exact per-island difference is ΔJ = Δd(q_target+q_source)/2 + Δq(d_target+d_source)/2.

### Table S9c. Climate-disjoint radial-deep factorization

| Region | Common islands | Joint difference | Depth prevalence term | Conditional symmetry term |
| --- | ---: | ---: | ---: | ---: |
| Northern midlatitude | 264 | +0.0580128 | +0.0263188 | +0.0316940 |
| Tropical | 201 | +0.1087307 | +0.0730687 | +0.0356620 |
| Tropical minus northern | — | +0.0507179 | +0.0467499 | +0.0039681 |

In the original mode-specific conditional cohort, conditional radial proportion was higher than the source among deep carriers in northern (+0.1703343 [0.1415206,0.1978840]) and tropical (+0.1165609 [0.0850246,0.1485838]) floras. The northern direction survives joint genus/group weighting for all four nested variants, tropical only for k5-disjoint. The common-cohort regional differences in depth prevalence (+0.0783053) and conditional radial proportion (−0.0472502) do not both survive joint genus/group sensitivity across both groupings. Among conditional-eligible tropical k5-disjoint islands, bilateral-deep joint difference is +0.0126495 (interval crosses zero), unlike the broader cohort's negative joint difference, despite falling conditional bilateral prevalence (−0.0951204). No robust between-region conditional difference or within-lineage change is established. Native and High-only conditional cohorts fail the original regional gate.

---

# Appendix S10. Animal-channel and functional-bridge limitations

## S10.1 Animal channel and functional bridge limitations

The local five-guild by four-region positivity audit qualified 0/20 comparisons; inadequate detection cannot be equated with absence. A hypothetical EuPPollNet all-bee removal comparison (76 networks, 11 islands, four blocks) shows +9.36 pp median excess disconnection relative to equal-species random removal; simulation, not observed decline or reproductive effect. The 21-island Bombus-nondetected/bird-detected candidate set yields no floral Q, joint-profile coordination or open-radial direction robust to block resampling. Birds tubular association is positive in 11/11 nested public comparisons; bird-family permutation supports 6/24 exploratory BH contrasts but none under genus restriction. In a 30-island common plant cohort, bird diet specialist-minus-partial source-relative deep residuals +0.195580/+0.187680, form −0.093692/−0.074534 and joint form/depth −0.035551/−0.030217 for geo/climate references; no 160-test Holm pass or native robustness. Original broader form/depth family had 0/500 corrected tests. Origin-uncertainty bounds: 460 feasible endpoints, zero sign-identified; no effect inferred. Bombus lip/papilionaceous +0.0148127 [−0.015426,0.037922]; bat tubular +0.06251 across 49 islands/four blocks Holm 0.273; original bat source interaction −0.0263522, p=0.205, Holm 1. Four-guild common support at most seven islands. These data cannot distinguish pollinator replacement or actual floral selection. The direct GloPL–FD island bridge (30 islands/26 blocks) had all three Q/open-form intervals crossing zero and no same-island same-species match. The original H3b component-score bridge and S8.5 insufficient joint-morphology fit are separate endpoints.

## S10.2 Evidence coverage and archive boundary

The retained analyses include adverse and nonestimable cases, with source scope and inferential limits described in the corresponding appendices. Full archived numerical panels, code and provenance require a lawful editor-approved reviewer-access mechanism. Other analyses of floral diversity, rare profiles and repertoire mismatch are not evaluated as results of this article. Archived input and model histories are preserved; no new models were fitted to compile this version. The corrected H1–H3b selector is unchanged.

Reference for the additional candidate floras: GIFT [24].

---

# Appendix S11. Matched-carrier inference

## S11.1 Regional reproductive and floral recurrence

These post-result analyses do not replace H1–H3b. For each of twelve fixed reproductive–floral binary trait pairs, use the same documented species per island, equal island weights, identical covariates and the intersection of four regional 5th–95th log-isolation percentile ranges. Require a positive reproductive slope in every region and a negative floral slope with positive paired reproductive-minus-floral slope in at least one region. Apply one-sided intersection–union tests with spatial clustering, Bonferroni over the four candidate opposing regions and Holm across all twelve slots per scope, retaining unestimable slots. Among 60 planned panels, only three exact atomic Direct and three axis-level Direct pairs were estimable in all four regions; all six Holm-adjusted P values equal 1. Self-compatibility slopes were positive in every region in the three complete exact atomic Direct pairs. High-only, literal-native and ≥30-carrier scopes yielded no complete regional pair. Shared genus/geography reweighting was not consistently favorable. This does not demonstrate equivalence or reject the separate H1 associations.

# Appendix S12. Data-source citations and acquisition provenance

## S12.1 GBIF occurrence acquisition

The plant occurrence campaign comprises 103 spatial-block occurrence downloads. Table S12 (Table_GBIF_download_citations.csv) records all 103 distinct GBIF download DOIs and download keys, the original submission timestamps, collected status, archive SHA-256 checksums recorded at collection, and counts at the source and retained-record stages. All 103 DOI/key/block combinations agree between the frozen acquisition ledger and collection manifest. Three collected blocks have zero retained occurrence rows and are kept for transparency. The collection status reports 1,039,757 island–species pairs, 4,549 islands with records and 115,328 accepted species before subsequent analysis eligibility/taxonomic and geographic filtering. The final H1 union is 4,379 islands and the trait denominator is 106,295 species, as described in S1–S2. The DOI roster describes the complete input acquisition campaign rather than attribution of each final model row to an individual download. The recorded timestamps are submission dates, not invented download/access dates. The original record-level licences and exact row-level reconstruction still require confirmation; no new occurrence download or derived dataset DOI has been created.

## S12.2 Geographic and climatic sources

Geography uses the GSHHG 2.3.7 high-resolution shapefile archive [21] (https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip; recorded SHA-256 8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41). The correction and exact coastline separation are documented in S1.

The archived environmental acquisition code requested WorldClim version 2.1 10 arc-minute bioclimatic (1970–2000) and elevation layers [23], at https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip and https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_elev.zip. Island summaries use deterministic interior sampling from a 12 by 12 grid, with a maximum of 64 points and representative-point fallback, retaining medians and 10th/90th percentiles. The archived full-analysis configuration uses BIO1, BIO4, BIO5, BIO6, BIO12, BIO15, BIO18, BIO19 and elevation. The PCA is fitted on complete islands after centring and scaling; its four component signs are oriented by the largest absolute loading. The corrected covariate table remains the locked input for H1–H2; original raster archive bytes and exact PCA reconstruction were not reverified in this citation audit. The climate acquisition originated in an auxiliary environmental workflow; this does not make Bombus a predictor in the current H1–H3b analyses.

## S12.3 External datasets

GloPL [16,17], WCVP [22] and GIFT [24] are identified separately from the exact input files. Original source permissions, the recovered, hash-verified WCVP replay inputs and their access conditions, source-specific trait rights and final software/results deposit remain subject to the author and editorial access review.

---

# Appendix S13. Additional methods and sensitivities for retained analyses

These passages supplement the retained H1–H3b and joint-trait comparisons. They describe previously executed analyses, not new fits or independent replications. Figures S9 and S10 retain the data-workflow and inferential-boundary diagrams.

## S13.1 Methods

A post-hoc extension tested paired, single-state species-Direct symmetry and depth records. Within each island, we contrasted radial prevalence among deep versus shallow/open flowers, requiring ≥5 species per depth group, and estimated the difference's slope against the same log-isolation exposure using equal-island regression with area, climate, carrier count and coverage. Eight regional contrast slots received Holm adjustment. We decomposed the difference into its two depth-specific slopes and assessed High-only, literal-native and joint genus/geography reweighting sensitivities (Appendix S8). Post-hoc diagnostics compared local genus-margin expectations with held-block, species-disjoint genus-profile predictions. Unique donor species provided smoothed four-cell trait probabilities; the observed target genus roster and its species counts supplied mixture weights. Donor-supported and unsupported residual components were assessed by evaluation-only replacement of predicted cell proportions (Appendix S8.7–S8.9).

We compared species-level Direct states in the project's observed island floras with candidate mainland native floras from GIFT ([24]; Appendix S9). These are geographic reference pools, not identified ancestors or GIFT island checklists. Geographic nearest-five and geographically filtered climate-nearest pools, inclusive and focal-name-excluded donors, and source and spatial-block weighting follow each archived exploratory design. For reproductive strategy, common carriers had both compatibility and mating-system states plus the required morphology; equal samples of 20 species per side yielded the difference between two island-minus-source contrasts. For paired morphology, we distinguished joint prevalence from symmetry conditional on depth and partitioned joint differences into marginal and covariance components. Eligibility and origin/grade sensitivities differ among comparisons.

For the tropical paired-trait response we compared identical island masks before and after adjusting for the original Direct selfing_core or separate reproductive traits, using whole-flora means or the reproductive-known subset of morphology carriers. Holm adjustment retained all eight planned score/roster slots per evidence scope. Repeated genus contributions to both trait aggregates were reweighted coherently with spatial blocks; these ranges are sensitivity distributions, not confidence intervals (Appendix S8).

## S13.2 Results

The exploratory tropical paired-trait contrast was positive (257 islands, 718 species; slope 0.02762, 95% spatial-cluster interval 0.01539–0.03985; Holm p = 0.000221). Radial prevalence increased among deep flowers (+0.01988) but decreased among shallow/open flowers (−0.00774). The deep component and paired difference retained positive joint genus/geography sensitivity ranges; the shallow component did not. High-only (62 islands) did not reproduce the contrast; literal-native support was insufficient (44 islands). Thus this is a documented tropical assemblage response, not a demonstrated cross-region difference (Figure S8; Tables S8a,c,d). Local genus margins reproduced the slope exactly, but no genus–grade stratum supported a coherent joint-variation test. Held-out non-tropical genus profiles improved conditional-contrast RMSE (0.251 to 0.160), yet predicted a slope of only 0.00397; other tropical donors gave 0.00371. Residual accounting assigned positive components to both donor-supported and unsupported genera (Appendix S8.7–S8.9).

Candidate-mainland comparisons add a distinct reproductive contrast. On identical trait-known carrier sets in 606 northern-midlatitude islands, the source-relative mating-system selfing contrast exceeded the compatibility contrast by 0.06981 (block interval 0.04827–0.09228); the difference was also positive for 45 strict recorded-native islands (0.06057, 0.01080–0.10930). Absolute compatibility contrasts reversed across origin scopes. In 666 tropical islands, radial–deep joint prevalence exceeded candidate mainland pools by 10.99 percentage points, whereas bilateral–deep prevalence was lower by 1.37 points; the 96-island literal-native subset had the same raw directions (+12.63, −6.58 points). A later regional genus-grade null family did not support residual effects after correction. Conditional prevalence and joint prevalence also depended on depth eligibility and donor definitions (Appendix S9). These are source comparisons, not further isolation slopes.

The corrected H2 results therefore support a partially separable floral response: accessibility estimates remained positive after reproductive-assurance adjustment in all four regions, but FDR support was concentrated in northern high latitudes and the tropics. The strength and detailed form of the additional floral response are geographically contingent (Figure 3).

On 244 matched tropical islands, adjustment for whole-flora selfing_core reduced the paired slope from 0.02796 to 0.01967 (Holm p = 0.00361); its joint genus/geography range crossed zero. Four separate SC/autonomy adjustments retained positive contrasts under joint reweighting, including reproductive-known morphology-carrier subsets (188 and 106 islands; adjusted slopes 0.02463 and 0.02089). The additional response is not absorbed by these measured atomic reproductive traits, although High-only and native robustness remain unresolved (Figure S8; Table S8b).

Direct animal-channel tests did not identify a mechanism (Appendix S10.1).

A further exact-species symmetry-by-depth H3b comparison failed all four support gates before model fitting (32 global, eight tropical matched species). The original H3b score bridge therefore does not test the new combination-specific response (Table S8e).

## S13.3 Discussion

Floral syndromes are best considered combinations of traits rather than a universal ordered scale from specialized to generalized flowers [12,13].

The H2-specific genus transport diagnostic in Appendix S8 evaluates the conditional symmetry–depth contrast and its isolation slope. Better composition skill did not recover the observed geographic slope. This remains distinct from general repertoire prediction.


# Appendix S14. Retrospective H4: matched bee richness and floral composition

This extension changes the editorial allocation, not the original model families or support rules. It is post-hoc relative to Article A. The new H4 must not be confused with the former H4, now H3b. Source article and dataset: [25,26]; exact bibliographic metadata and access rights still require author verification.

## S14.1 Source, matching and original tests

The archived primary richness analysis contains 242 planned panels (225 fitted, 17 insufficient); the final matched-link analysis contains 28 slots and six pre-filter source panels. Anonymous aggregate objects are provided in `H4_MATCHED_LINK_PANELS.json`, derived from the completed run's structured logs rather than represented as original receipt bytes. The original 22 primary fits and four matched-depth pairs were replayed in the source runner. Full original families, code, artifact checksums and exact source references are retained in the author provenance ledger; lawful anonymous reviewer access remains pending. No biological refit was performed here.

Mutual polygon overlap >=0.90, 225 matched units; single-state species-direct H/M endpoints. Primary 14 endpoint tests, separate eight SC-conditioned floral tests, both Holm-adjusted within original families. Equal-island linear models, log10(FinalRichNat+1), corrected log distance, log area, four climate PCs, published effort log10(coverage_adj+0.01), spatial-block CR1 finite-cluster t. Same depth rosters: north-mid 88/25, tropics 115/45. Original unconditioned upstream Holm2 .024012/.010558. North-mid bee–depth Holm14 .041489 and SC-conditioned Holm8 .048682; tropical both 1. All other endpoint tests in those families unsupported. Common-support regional contrasts both Holm=1. These families are not interchangeable.

## S14.2 Complete matched-link panel index (28 slots, including both unsupported native tropical slots)

Table S14a is a readable index of the exact JSON. Reported p columns are nominal, NOT the original multiplicity-adjusted families. Full unrounded pointwise intervals, support statuses, CV, delete-block and accounting values remain in the accompanying anonymous aggregate JSON. Failed slots are not zero effects.

| Slot | Specification | Scope | Region | SC | n / blocks | Status | Isolation–bee beta / nominal p |
|---|---|---|---|---|---|---|---|
| 1 | primary | all_recorded | North-mid | No | 88 / 25 | fit | -0.199732 / 0.0240121 |
| 2 | primary | all_recorded | North-mid | Yes | 88 / 25 | fit | -0.222020 / 0.0176882 |
| 3 | primary | all_recorded | tropical | No | 115 / 45 | fit | -0.106210 / 0.00527891 |
| 4 | primary | all_recorded | tropical | Yes | 115 / 45 | fit | -0.103410 / 0.00524949 |
| 5 | raw_effort | all_recorded | North-mid | No | 88 / 25 | fit | -0.108213 / 0.134681 |
| 6 | raw_effort | all_recorded | North-mid | Yes | 88 / 25 | fit | -0.109416 / 0.176329 |
| 7 | raw_effort | all_recorded | tropical | No | 115 / 45 | fit | -0.0875876 / 0.00180397 |
| 8 | raw_effort | all_recorded | tropical | Yes | 115 / 45 | fit | -0.0873710 / 0.00173344 |
| 9 | no_effort | all_recorded | North-mid | No | 88 / 25 | fit | -0.199461 / 0.0267471 |
| 10 | no_effort | all_recorded | North-mid | Yes | 88 / 25 | fit | -0.238029 / 0.0109189 |
| 11 | no_effort | all_recorded | tropical | No | 115 / 45 | fit | -0.113919 / 0.0116183 |
| 12 | no_effort | all_recorded | tropical | Yes | 115 / 45 | fit | -0.108436 / 0.00936455 |
| 13 | own_flora | all_recorded | North-mid | No | 88 / 25 | fit | -0.0926653 / 0.0963656 |
| 14 | own_flora | all_recorded | North-mid | Yes | 88 / 25 | fit | -0.126384 / 0.0196681 |
| 15 | own_flora | all_recorded | tropical | No | 115 / 45 | fit | -0.0794371 / 0.0596783 |
| 16 | own_flora | all_recorded | tropical | Yes | 115 / 45 | fit | -0.0798686 / 0.0500011 |
| 17 | n30 | all_recorded | North-mid | No | 79 / 23 | fit | -0.199305 / 0.0157558 |
| 18 | n30 | all_recorded | North-mid | Yes | 79 / 23 | fit | -0.234570 / 0.00497414 |
| 19 | n30 | all_recorded | tropical | No | 93 / 41 | fit | -0.110833 / 0.0129579 |
| 20 | n30 | all_recorded | tropical | Yes | 93 / 41 | fit | -0.106810 / 0.0152727 |
| 21 | high_only | high_only | North-mid | No | 88 / 25 | fit | -0.199732 / 0.0240121 |
| 22 | high_only | high_only | North-mid | Yes | 88 / 25 | fit | -0.230051 / 0.00644327 |
| 23 | high_only | high_only | tropical | No | 115 / 45 | fit | -0.106210 / 0.00527891 |
| 24 | high_only | high_only | tropical | Yes | 112 / 45 | fit | -0.108369 / 0.00337459 |
| 25 | literal_native | literal_native | North-mid | No | 58 / 17 | fit | -0.185562 / 0.0242125 |
| 26 | literal_native | literal_native | North-mid | Yes | 58 / 17 | fit | -0.188761 / 0.00758529 |
| 27 | literal_native | literal_native | tropical | No | 48 / 22 | insufficient_support | — / — |
| 28 | literal_native | literal_native | tropical | Yes | 48 / 22 | insufficient_support | — / — |

Table S14b. Same slots, floral association and distance slopes. All p values nominal.

| Slot | Bee–depth beta / nominal p | Marginal isolation–depth beta / nominal p | Adjusted isolation–depth beta / nominal p |
|---|---|---|---|
| 1 | -0.0478186 / 0.00296351 | 0.00137520 / 0.910610 | -0.00817568 / 0.568365 |
| 2 | -0.0446262 / 0.00608526 | 0.00654102 / 0.622724 | -0.00336686 / 0.835668 |
| 3 | -0.0160644 / 0.591765 | -0.00363331 / 0.785132 | -0.00533951 / 0.717305 |
| 4 | -0.000661761 / 0.981251 | -0.00461085 / 0.722297 | -0.00467929 / 0.744794 |
| 5 | -0.0656048 / 0.0159543 | -0.000464719 / 0.972696 | -0.00756403 / 0.604993 |
| 6 | -0.0653608 / 0.0203162 | 0.00536804 / 0.691590 | -0.00178349 / 0.912067 |
| 7 | 0.0591339 / 0.0897804 | -0.00637284 / 0.632297 | -0.00119345 / 0.929622 |
| 8 | 0.0632286 / 0.0638097 | -0.00660068 / 0.611362 | -0.00107634 / 0.934763 |
| 9 | -0.0456728 / 0.00692401 | 0.00136903 / 0.911262 | -0.00774091 / 0.590254 |
| 10 | -0.0410920 / 0.0175543 | 0.00604796 / 0.634990 | -0.00373313 / 0.811089 |
| 11 | -0.0559156 / 0.0569525 | 0.000886703 / 0.951175 | -0.00548312 / 0.717457 |
| 12 | -0.0294862 / 0.311788 | -0.00136080 / 0.919088 | -0.00455816 / 0.751519 |
| 13 | -0.0520637 / 0.00185750 | -0.00284026 / 0.846870 | -0.00766476 / 0.611745 |
| 14 | -0.0430131 / 0.00548352 | 0.00202513 / 0.896407 | -0.00341104 / 0.836012 |
| 15 | 0.0131050 / 0.685470 | -0.00949203 / 0.456691 | -0.00845100 / 0.530877 |
| 16 | 0.0226263 / 0.470293 | -0.00930884 / 0.450844 | -0.00750171 / 0.569350 |
| 17 | -0.0607488 / 0.0000214359 | 0.00140889 / 0.902633 | -0.0106987 / 0.387124 |
| 18 | -0.0625901 / 0.000150718 | 0.00175774 / 0.881690 | -0.0129240 / 0.307870 |
| 19 | 0.0164018 / 0.563890 | -0.00249980 / 0.857837 | -0.000681933 / 0.962861 |
| 20 | 0.0277170 / 0.237799 | -0.00763990 / 0.584072 | -0.00467944 / 0.743822 |
| 21 | -0.0481392 / 0.00279384 | 0.00138355 / 0.908534 | -0.00823138 / 0.556029 |
| 22 | -0.0469821 / 0.00634515 | 0.00331545 / 0.798967 | -0.00749283 / 0.618771 |
| 23 | -0.0141066 / 0.633399 | -0.00358835 / 0.786817 | -0.00508661 / 0.727770 |
| 24 | 0.00625061 / 0.840103 | -0.00521285 / 0.710891 | -0.00453547 / 0.768667 |
| 25 | -0.0634734 / 0.000478763 | 0.00690788 / 0.671712 | -0.00487040 / 0.770399 |
| 26 | -0.0465713 / 0.00470494 | 0.00740954 / 0.659052 | -0.00138132 / 0.935479 |
| 27 | — / — | — / — | — / — |
| 28 | — / — | — / — | — / — |

## S14.3 Pre-plant-filter geographic check (six source panels)

| Region | Effort | Islands / blocks | Status | Isolation–richness beta | Nominal p |
|---|---|---|---|---:|---:|
| northern_midlatitude | published | 91 / 27 | fit | -0.236333 | 0.013576 |
| northern_midlatitude | raw | 91 / 27 | fit | -0.119796 | 0.096356 |
| northern_midlatitude | none | 91 / 27 | fit | -0.246594 | 0.010276 |
| tropical | published | 127 / 47 | fit | -0.093697 | 0.006471 |
| tropical | raw | 127 / 47 | fit | -0.077528 | 0.001493 |
| tropical | none | 127 / 47 | fit | -0.104006 | 0.017375 |


These overlapping analyses are sensitivities, not replication. All 26 estimable upstream directions are negative. Northern raw-effort and own-flora-richness upstream checks lose nominal significance; high-effort depth support n47 cannot be fitted. High-only SC-conditioned depth fails Holm (.05076); genus-equal and strict-geometry sensitivities weaken support. Literal-native north depth n58 is negative but does not resolve origin-dependent selection or provide a tropical native contrast.

## S14.4 Genus accounting and adverse functional results

Northern broad depth slope -0.04781855 = -0.04197571 genus-equal reference composition +0.00367097 species loading -0.00951382 residual. Literal-native n58: -0.06347345 = -0.06604587 +0.00387833 -0.00130591. Other-block species reference is not a phylogeny or historical mainland source. Same-roster residual contrast Holm .155913/.332107; six genus-label adjusted tests p=1; species-disjoint donor coverage gate failed. Do not treat the accounting as proof of colonization or evolution.

The northern marginal isolation–depth beta +.0013752 (p=.91061) and richness-adjusted -.0081757 (p=.56836) differ by +.00955087, an exact omitted-variable identity with no independently estimated confidence interval or mediation inference. All 25 block deletions retain positive accounting product. This is not evidence for historical channel loss.

- No robust reproductive trait–bee richness endpoint in either original family. SC conditioning is not adjustment for all selfing components.
- Bombus strict source flags n17, insufficient fit; inclusive n86, all 12 composition coefficients nominal p>.12 and all incremental blocked-CV gains negative; zeros are non-detections, not absence.
- EuPollTrait common female ITD/derived tongue n52/14 blocks inclusive; strict n9 and tropical n0. Scalar family-residual effects positive (opposite simple matching); full family shares fail Holm, coverage adjustment removes support and prediction gains. Derived tongue is not independent measured mouthpart length.
- Direct measured-mouthpart optimistic 189-name union (111 verified and 78 provisional names, unresolved publication/deposit discrepancy): no island with >=5 matched taxa and >=50% richness coverage; all 384 regional panels fail the predeclared gate. No biological estimate.
- Prior DoPI within-network/genus, bird genus-restricted and hawkmoth matched-island tests did not identify robust specific-channel mechanisms; retain original S10.1 results including simulated EuPPollNet removals (not actual decline).
- No additional same-source search. No within-species evolution, mediation, pollinator identity from flower traits, regional difference or functional matching established.

# Appendix S15. Post-hoc tube-depth denominator audit

H1 original binary endpoints are unchanged. The source runner verified the original broad-input geography and retained all support and adverse outcomes; exact source hashes are in the author provenance ledger. The following is the recorded three-category common-denominator audit: one-vs-rest beta-binomial slopes per local SD log isolation, Holm6 per evidence scope.

| Evidence | Region | Islands | Shallow/open beta / Holm p | Intermediate | Deep |
|---|---|---:|---|---|---|
| All | north-high | 240 | -.068509 / .301464 | +.124112 / .290139 | -.385370 / .197124 |
| All | southern extra | 213 | -.145058 / .007160 | +.069400 / .065223 | +.163814 / .014159 |
| Direct | north-high | 233 | -.037201 / .643523 | +.098136 / .643523 | -.374801 / .305723 |
| Direct | southern extra | 203 | -.098199 / .162521 | +.026941 / .643523 | +.145557 / .205645 |

The northern-high binary positive sign does not reproduce under the common denominator; Direct southern directions recur but lose adjusted support. No central latitude overlap or adequate literal-native support; exact historical WCVP source inputs were unavailable during this audit. The later H1 input recovery did not rerun this audit. All taxonomy components fail the recorded Holm family. Full 24 composition, 171 delete-block, 32 taxonomy and other source rows are retained in the original artifact, not replaced by this selected summary. No hemisphere interaction or causal mechanism.

# Appendix S16. Retrospective plant-assembly alternatives to the tropical depth–symmetry response

## S16.1 Methods

These outcome-informed follow-ups examine two candidate contributors to the broad Direct-only tropical S8 contrast, the difference in the isolation slope of radial-symmetry prevalence between deep and shallow/open tube carriers. Analyses were specified before fitting each new comparison, after the original S8 result was known. Published species-level dispersal [31] or life-form [32,33] classifications were joined by exact normalised binomial names; missing categories were not imputed. The dispersal source was pinned to the published code repository, commit 1735259680abfdc6dfe71959ab77dfb85949ffe1 (SeedData.csv); the life-form source was the LifeForm Trait Database v1 (doi:10.6084/m9.figshare.20764777.v1). Exact matches covered 270 and 551 of the 718 original paired-carrier species for dispersal and the joint life-form classification, respectively. Matched carrier analyses reconstruct the outcome and compare adjusted and unadjusted estimates on the same eligible island roster and nuisance specification. Separate contextual analyses exclude all globally eligible paired floral taxa from both source and target predictor compositions; the response remains the broad Direct S8 floral contrast, including the panels with native-context predictors. Candidate-only mainland taxa are those absent from the recorded island roster, not observed colonisation failures. Source-relative category shares use the two existing candidate-source definitions and mainland listing-breadth matching. Spatial-block CR1 inference uses finite-block t references; slope changes use shared-cluster covariance. Each original correction family is retained, not pooled across the outcome-informed diagnostics. Full exact support, provenance, source-matching limits and all unsuccessful slots remain in the underlying records.

### Table S16a. Matched changes in the tropical floral isolation coefficient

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

Slopes are on the original raw log-isolation scale. Carrier matched baselines use the documented carrier subset and reaggregated nuisance variables; nonpaired baselines include the source-support covariates before adding composition predictors. The life-form and dispersal subsets differ, and the four nonpaired All models use different predictors/support covariates even when island counts agree. Do not compare coefficient changes across these rows as a formal test, add their attenuations, claim joint adjustment, or estimate a percentage of the biological mechanism explained. Native-context predictor rows do not estimate a native-only floral outcome; their original S8 slopes already lack nominal support (P=.23193 dispersal; P=.23654 life history).

## S16.2 Results and interpretation

In the 176-island dispersal-known carrier comparison, the positive floral slope persisted after adjustment; the matched change was imprecise (nominal P=.07846). The deep hydrochory-share slope was positive (Holm6 P=.02286) but represented four deep-classified species. Removing all six water-coded species left a positive remaining-mode adjusted floral slope (.0234723 on 165 islands; same-mask change P=.27339). The independently specified joint life-form carrier analysis retained a positive floral slope (pointwise interval [.00936035,.02775607]), with an unsupported adjusted-minus-baseline difference after Holm5 correction. Woodiness-only sensitivity associated the woody share among deep-tube carriers negatively with the contrast (Holm3 P=.00479608); this does not establish a depth-specific difference or a supported joint life-history explanation. The life-cycle-only analysis supported a deep annual-share slope (Holm2 P=.044366), not a demonstrated contrast between depth classes.

Source-relative differences represent a separate community-level outcome. In the geographic candidate-source strict recorded-native/nonendemic dispersal comparison (91 islands, 35 blocks), water-coded representation was +10.4392 percentage points (Holm4 P=.000715), and wind-coded representation was -9.2252 points (Holm4 P=2.6593e-13). The corresponding 91-island common-mode climate estimates were +11.656 and -9.887 points. All 16 nested original panels supported both directions; no adjusted distance slope passed its within-panel Holm family. In the life-form comparison on a common 96-island strict recorded-native/nonendemic mask, perennial herbs were underrepresented by 6.034 and 6.020 points for geographic and climate candidate sources (Holm3 P=.0004065 and .0002225). The unweighted geographic difference was +.339 points, so the inference concerns the listing-breadth-matched reference. Woody perennial enrichment was supported only in the broad-recorded scope, not robust strict-native comparisons. The strict source-relative support is selected: 91/1,545 islands for the main dispersal comparison and 96/1,545 for the common-mode life-history comparison. Both comparisons retain taxonomic sorting and unequal trait documentation; they do not identify native colonisation probabilities. Median documentation coverage was 58.33% versus 16.40% for source-listed target versus candidate-only dispersal taxa, and 75.69% versus 61.04% for the primary life-form cohort.

In all four nonpaired contextual dispersal models, none of the 16 within-panel mode/change tests passed Holm adjustment; the corresponding life-history models had 0/12 supported tests. The selected broad S8 life-history cohort nevertheless showed source-relative compositional gradients, including declining woody-perennial differences, which did not yield a supported floral bridge. Thus the documented assembly alternatives have informative positive results of their own but do not establish a sufficient explanation of the focal floral association. Their unsupported tests cannot demonstrate absence or equivalence. No joint life-history-plus-dispersal fit was performed.

The original S8 contrast, all frozen core estimates and earlier adverse findings remain unchanged. These supplementary diagnostics use nested samples of the same recorded floras and are not independent replications. The dispersal source was reconstructed as a verified normalised index, not recovered as the original local CSV bytes; the life-form analysis verified the exact v1 source and used its published CC BY 4.0 licence. That licence does not establish rights to the underlying island compilation. Full aggregate diagnostic families, code, exact input provenance and access limits remain separately archived.



# Appendix S17. Integrated retrospective extensions of H1–H4 (19–21 December 2026)

The four original hypotheses, frozen primary estimates, figure panels and original multiplicity families are unchanged. These extensions are exploratory, nested and not independent replications. The machine-readable aggregate tables, code, input provenance and replay procedures are in [analysis/article_a_tropical_sc_20261219](../../../analysis/article_a_tropical_sc_20261219/). Relative links below refer to that directory. PP denotes percentage points. The H1–H4 organization is interpretive; the extended tests were developed after the primary analysis.

## S17.1 H1 — shared reproductive capacity and regional autonomy

On equal-island models adjusting log area and four climate PCs, compare observed slopes with worldwide WP clade-20 expectations using 9,999 species-coherent permutations within compatibility states (depths 10 and 40 as sensitivity). Exclude documented introduced occurrences; the WCVP range-compatible sensitivity does not prove focal island nativeness. Common regional SD of log isolation = 2.605; local tropical slopes use the panel SD.

| Panel | Islands | Observed or excess (PP) | Inference |
| --- | ---: | --- | --- |
| Tropical all known compatibility, no documented introduction | 957 | +5.77 observed, +4.94 expected, +0.83 excess | permutation p = .5835 |
| Tropical SC only | 900 | +2.19 observed, +1.97 expected, +0.21 excess | p = .9293 |
| Tropical SC Direct | 894 | +0.58 excess | p = .7936 |
| Northern midlatitude SC | 1,797 | −0.26 regional excess | common isolation scale |
| Southern extratropical SC | 188 | +4.01 regional excess | nominal p = .0243 |
| Southern SC, at least five scored species | 121 | +1.49 excess | p = .1886 |
| Southern SC, native or range-compatible | 106 | +3.96 excess | p = .2532 |

Regional maxT p = .1147; southern minus northern +4.27 PP, adjusted p = .1147. Direct southern evidence +4.32 PP (p = .0220) overlaps the main sample. Every single block/species/clade deletion retained the positive southern direction, but minimum denominator restrictions attenuated it. Clade depths 10 and 40 produced smaller omnibus P values; these are sensitivity results, not the primary depth-20 result. Removing 992 introduced occurrences in the tropical SC comparison changed the excess only +0.055 PP (paired p = .7801). Only 485/2,471 tree-matched tropical SC species have known autonomy before origin filtering; 44 SI-labelled species also scored positive autonomy, not necessarily in the same experiment. Excluding those combinations retained an unsupported excess. Do not identify selective enrichment within compatible lineages or attribute missing-data uncertainty to introductions alone.

Sources and outputs: [README.md](../../../analysis/article_a_tropical_sc_20261219/README.md), [REGIONAL.md](../../../analysis/article_a_tropical_sc_20261219/REGIONAL.md), conditional.csv, regions.csv, contrasts.csv, deletion.csv, flags.csv.

## S17.2 H2 — different dimensions of floral reassembly

The core H2 conditional accessibility and tropical radial–deep contrast remain the central tests (Appendices S4, S8, S9 and S16). The paired southern scarcity extension (S17.4) provides a test on common trait carriers. Holding species, island, and phylogenetic null identical is important because each marginal trait has different coverage and phylogenetic variability. Its strict shallow/open endpoint had only 37 SC species on 79 southern islands, with no randomizable symmetry or tube-state variation at depth 20. Retaining intermediate as non-shallow increased the roster to 73 species and 89 islands; observed slopes for autonomy, radial symmetry and shallow tubes were +2.79, −5.98 and +2.36 PP per SD of scarcity, versus +3.31, −5.86 and +0.62 under the null. The shallow-minus-autonomy excess was +2.25 PP (maxT p = .4638); radial-minus-autonomy +0.39 (adjusted p = .9792). Joint radial-and-shallow remained invariant within strata. The ordering does not establish a stronger response of one trait family; results changed with tube coding and clade depth. See [MATCHED.md](../../../analysis/article_a_tropical_sc_20261219/MATCHED.md), matched_flow.csv, matched.csv, matched_support.csv and paired_null.json.

## S17.3 H3 — trait-linked reproductive constraints

The depth-specific GloPL extension averages supplementation log response ratios equally across methods, sites and publications for each species; Web of Life positive visitor links are deduplicated within network and assigned to nine taxonomic proxy groups. Pair diversity measures probability that two distinct recorded visitor labels belong to different groups; this is not visit frequency or effective pollination. Match exact names after normalization. Cross-source overlap is insufficient for mediation (none of the 19 species jointly scored for depth, pair diversity and pollen limitation matched sites within 10 km). Widest single-cluster intervals are conservative descriptive checks, not simultaneous crossed-dependence models.

| Contrast | Species | Estimate [95% interval] | p |
| --- | ---: | --- | --- |
| Shallow vs intermediate/deep visitor pair diversity | 229 | +.0258 [−.0316, .0833] | .364 |
| Shallow vs intermediate/deep PL | 63 | −.624 [−1.188, −.059] | .0317; Holm3 .0952 |
| PL per unit visitor pair diversity | 82 | −.138 [−.712, .436] | .634 |
| Shallow vs deep PL | 25 | −1.437 [−2.500, −.373] | Holm across three depth pairs .0352 |
| Shallow vs deep PL, measurement-method adjustment | selected study cells | −1.106 | .108 |

Mean PL by shallow/intermediate/deep = .123/.469/1.560. Method adjustment, autonomy conditioning (17 plants) and phylogenetic GLS (18 extreme-depth species) reduce resolution. Strict depth-20 strata lack exchangeable depth labels. The original H3b trait-specific coefficients are not a formal direct difference of SC and autonomy effects within the same experiment.

Visitor-specific pollen receipt was reanalysed from Newman et al. (doi:10.1086/738374, doi:10.5061/dryad.nk98sf81g), 153 visits of Tritoniopsis revoluta at two South African sites; 125 matched locality × taxon group mouthpart means (not visiting individuals). Taxon-by-site intercepts hold local visitor context constant. Absolute length gap slope on log(1 + pollen grains) was +.022 per 10 mm (p=.800); longer tube slope +.553 for long-proboscid flies versus +.128 for shorter-mouthed insects, difference +.425 [.194,.656], nominal p=.000384. Shared length-range estimate +.432. Repeated individual plants/insects could not be identified. Absolute gap is mechanically length-dependent; no general mediation mechanism can be inferred. A separate Ros et al. morph-by-treatment seed experiment (doi:10.1111/j.1095-8312.2011.01705.x) yields short minus long log supplementation ratios −.862 [−2.030,.305], p=.148 under independent-arm delta approximation; not the original model or same populations. Sources: [BRIDGE.md](../../../analysis/article_a_tropical_sc_20261219/BRIDGE.md), [REACH.md](../../../analysis/article_a_tropical_sc_20261219/REACH.md), bridge_models.csv, bridge_sensitivity.csv, reach_results.csv, reach_seed.csv.

## S17.4 H4 — regional pollinator context, functional substitution and source-plant dependence

### S17.4.1. Southern pollinator records and shared trait carriers

Of 188 southern islands, 71 had focal species IDs (seven bee families and Syrphidae); 117 did not, including 45 with no family-assigned background insect records. Scarcity based on recorded richness and effort was not a biological absence estimate. The isolation-by-low-richness excess on the 71 islands was +.92 PP (p=.7479, VIF 11.47); rarefaction at five and ten records gave −1.05 and −1.51 on smaller rosters. The southern autonomy excess was +3.56 after scoring-coverage and scored-denominator interactions (p=.0723). Arbitrary completion of all unknown autonomy states yielded bounds −16.65 to +26.21 PP. Non-detection-by-isolation contrast after accounting for background records and traits was −1.04 PP (p=.6782). Among 43 islands with matched network portfolios, majority-bee versus mixed visitor plants showed an excess difference −.50 PP per SD relative bee scarcity (p=.8771). No stable differential response can be attributed to scarcity or missingness alone. The S17.2 paired tests use a joint whole-vector phylogenetic permutation, preserve trait covariance and adjust three contrasts with maxT.

GBIF 2000–2025 live family/species queries lack a download DOI; the original certificate failure required a disabled-certificate retrieval through the workspace proxy. Verify acquisition and formal dataset attribution before submission. Sources: [SOUTHERN.md](../../../analysis/article_a_tropical_sc_20261219/SOUTHERN.md), [EFFORT.md](../../../analysis/article_a_tropical_sc_20261219/EFFORT.md), [GUILD.md](../../../analysis/article_a_tropical_sc_20261219/GUILD.md), [MATCHED.md](../../../analysis/article_a_tropical_sc_20261219/MATCHED.md).

### S17.4.2. Northern visitor morphology, mainland–island differences and missing traits

Three focal families (Apidae, Syrphidae, feeding Sphingidae); 2010–2021 GBIF reported presence points with coordinate uncertainty at most 1 km. Mouthparts initially matched to observed species lengths. For every island, source pool is a 500 km (1000 km sensitivity) mainland window, not an inferred ancestral pollinator community. Relative long-mouthpart thresholds within families and fixed absolute reach thresholds address different questions. Trait-matched and source-rich nested rosters are not independent replications.

| Comparison | Panel | Result |
| --- | --- | --- |
| Three-family relative long scarcity | 137 islands | excess +.091 PP, clade p=.7224; spatial p=.7586 |
| At least two matched species per family | 56 northern islands | +.726 PP, clade p=.0272; spatial p=.1602 |
| Hawkmoth scarcity, control bee/fly length and shares | same 56 | +.525 PP, spatially studentised clade p=.3516 |
| Hawkmoth association × scarcity | same 56 | +1.23 PP, spatially studentised clade p=.4258 |
| Rich mainland source and signed deficit | 50 northern islands | +.190 PP, studentised p=.7876 |
| Slope bend at zero rarefied deficit | same 50 | excess +2.881, mixed p=.0425; after matched replacement +1.653, p=.2876 |
| Mouthpart diversity decrease with imputed lengths | same 50 | +.426 PP per .1 decline [−1.278,2.131], pooled p=.598 |
| Tail species loss plus backup richness | same 50 | joint p=.972 (5% tail), .971 (10% tail) |

Important audit: among the measured long-species universe the 183 island incidences were all recorded on the paired mainland. Apparent rarefied gains did not represent real species additions. In the full three-family roster 261/3,585 island incidences were island-only, including 254 of unknown mouthpart length; strict nesting 32/50 islands (211/276 without trait selection). Matched turnover and nestedness .399 and .121 (raw .046 and .692). Under a shared sampling-frequency null, expected matched containment .588 versus .600 observed; this is not evidence of genuine replacement. Known-length species were more widespread; missingness cannot be regarded as random.

Of 504 initially unknown island species, 67 had body-size proxies, 456 synthetic phylogenetic placements and three additional published lengths; 501 remaining values and missing mainland species were drawn from a family-specific Gaussian log-length model including genus, synthetic shared-path and residual covariance. Poor trait transfer, sparse size measurements and model-dependent covariance limit the imputation. Mean pairwise log-length distance was .804 mainland versus .843 island (17 declines); richness loss need not imply lower mean functional dispersion. In the upper 5% source tail, .399 of names were missing but only .033 of draws/island cases lacked any visitor reaching the cutoff. Function can be retained despite species loss, but potential mouthpart reach cannot establish actual pollen transfer.

Sources: [LONG.md](../../../analysis/article_a_tropical_sc_20261219/LONG.md), [MOTH.md](../../../analysis/article_a_tropical_sc_20261219/MOTH.md), [TRIO.md](../../../analysis/article_a_tropical_sc_20261219/TRIO.md), [NORTH56.md](../../../analysis/article_a_tropical_sc_20261219/NORTH56.md), [DEPENDENCE.md](../../../analysis/article_a_tropical_sc_20261219/DEPENDENCE.md), [SUPPLY.md](../../../analysis/article_a_tropical_sc_20261219/SUPPLY.md), [BEND.md](../../../analysis/article_a_tropical_sc_20261219/BEND.md), [TURNOVER.md](../../../analysis/article_a_tropical_sc_20261219/TURNOVER.md), [NESTING.md](../../../analysis/article_a_tropical_sc_20261219/NESTING.md), [FD504.md](../../../analysis/article_a_tropical_sc_20261219/FD504.md), [UPPER.md](../../../analysis/article_a_tropical_sc_20261219/UPPER.md).

### S17.4.3. Detection-adjusted redundancy and complete loss (fixed 276 islands)

The expanded northern midlatitude roster has 34 spatial blocks. Rarefied 20-mm zero/one/several reaching visitor categories did not show zero-only enrichment: zero minus several −1.39 [−4.08,1.31] PP. Annual repeated records (2010–2021) support family-specific occupancy and encounter models with source record count and island/year effort. 500 parameter and mouthpart draws account for uncertainty; no false positives, working conditional occupancy independence and closure remain assumptions. Later detected fractions (predicted vs observed: .032/.039 Apidae, .024/.025 Syrphidae, .079/.093 Sphingidae) evaluate record prediction, not known latent presence.

The fixed reach reference is a distribution of 392 deep-class plant literature-extracted numerical corolla depths (NHM pinned archive; median 32.5 mm, IQR 25.3–45), not individually verified field measurements. Use the same reference for every island (avoids constructing predictor from response). Independent alpine means cover just six eligible island plants, preventing a full measured-depth panel. At each depth d, M is recorded mainland reaching richness, E expected island reaching richness conditional on the candidate set, Z probability of zero reaching species. Continuous loss is log2(1+M) − log2(1+E), including negative gains; average loss and Z over source-supported depths. Models control source capacity, depth support, richness, effort, family composition, geography, climate and plant scoring; outcome is shallow fraction minus WP-20 expected fraction. Standardize exposures by between-island SD of draw means. Pool within/between-draw covariance with spatial-block and window-overlap dependence; WP permutations retain species occupancy (9,999 draws). Compare both interacting terms jointly; block CV tests prediction, not causality.

| Outcome | Continuous loss | Complete loss | Difference | P (difference) |
| --- | ---: | ---: | ---: | ---: |
| Direct class, 1,685 plants | −.199 | −.114 | −.085 [−1.753,1.584] | .918 |
| Numeric <10 mm, 1,546 plants | +.053 | −.470 | +.523 | .572 |

Primary class block RMSE additive predictor baseline/continuous/zero/joint = 3.5683/3.5770/3.5721/3.5923 PP. No positive nominally significant slope or difference across 16 configurations. Conditional absence probability had only seven islands above .5; correlation of residualized exposures .689 (VIF 1.93). No equivalence margin set. Sources: [VANISH.md](../../../analysis/article_a_tropical_sc_20261219/VANISH.md), [DETECTION.md](../../../analysis/article_a_tropical_sc_20261219/DETECTION.md), [REDUNDANCY.md](../../../analysis/article_a_tropical_sc_20261219/REDUNDANCY.md).

### S17.4.4. Dependence of the independent mainland plant pool

WCVP native regional union source pools (77 TDWG regions, 69,391 vascular species in total) do not use realized island floral composition. Network association is not dependence. The strict ≥20-mm empirical visitor association covered 121 plants (median .94% of candidate pool) and only five positive species; class joint interaction difference +.070 (spatial/source p=.900), numeric +.145 (p=.843). Direct single-visit data from Ballantyne et al. corrected S3a (doi:10.1038/s41598-020-78538-1) covered 13 species/70 islands, not all 276; exact exclosure evidence from Wenzell et al. (doi:10.1002/ece3.11443), Wang et al. (doi:10.1002/ece3.9920) and Koptur et al. (doi:10.2179/0008-7475.86.1.100) has insufficient independent spatial variation. Different pollen, fruit and seed outcomes are not equivalent.

Page and Nicholson et al. (doi:10.1002/ajb2.1764; FigShare 16160265) supplied 623 source records for 102 plants, normalized within study/site/year/plant/endpoint; 75 eligible multi-visitor experiment groups. Frequency × single-visit effectiveness estimates a relative contribution among resolved visitors, not a causal selective-exclosure effect. Rodger et al. (doi:10.1126/sciadv.abd3524, PMC8514087) supplied 1,174 distinct plants and 1,528 population/study records of total pollinator contribution PC. Multiply PC by the relative focal long-mouthpart contribution in the three measured families; never score missing length or dependence as zero. Strict ≥80% resolved contribution and at least two resolved visitor taxa. The original direct PC intersection was eight pool species on 256 islands (all-NH including native crops and northern island studies).

The final expansion adds EuPPollNet v1.3.0 (pinned commit 806744c52d1ef7b64b756ad9ea68f20a7de2da9f; 623,476 records; 49 accepted Rodger matches before scope/quality filtering) and weighted Web of Life pollination networks. Require recorded four orders in EU metadata, positive weighted WOL links, at least five units and two classified visitors, ≥80% resolved visit weight; exclude known duplicate DOIs. 116 qualifying plant × site-year networks (99 EU, 17 WOL; 8,981 visits and 841 interaction units). Efficiency calibration uses 63 northern pollen experiments, 29 studies and 53 plants, within-experiment centered log efficiency by visitor group/genus, no flower morphology or island outcome as predictor. Held-out study AND plant MSE 1.174 vs 1.441 equal-efficiency. Study bootstrap and shared plant–visitor residuals propagate uncertainty. Exact same plant/taxon transfer from an individual measured experiment yielded no new qualifying species. Hybrid score uses observed Page contribution where available and calibrated network share otherwise. Smooth 10-mm transition at .25 log-mm mimics uncertainty, not a universal biological threshold.

| Score | Pool species | Islands | Class loss × dependency | Class zero × dependency | Difference (spatial p) |
| --- | ---: | ---: | ---: | ---: | --- |
| All-NH calibrated | 24 | 273 | +.090 | +.442 | −.352 (.635) |
| All-NH hybrid | 29 | 273 | +.114 | +.205 | −.091 (.873) |
| Mainland hybrid | 17 | 273 | +.147 | −.00005 | +.147 (.836) |

| Numerical depth response | Loss × dependency | Zero × dependency | Difference [95% interval] | Spatial p | WP p |
| --- | ---: | ---: | ---: | ---: | ---: |
| All-NH calibrated | −.256 | +.604 | −.860 [−3.077,1.357] | .436 | .0141 |
| All-NH equal | −.265 | +.552 | −.816 [−3.128,1.495] | .477 | .1092 |
| All-NH hybrid | −.197 | +.069 | −.266 [−1.874,1.341] | .738 | .5151 |
| Mainland hybrid | −.088 | +.237 | −.326 [−2.386,1.735] | .750 | .4770 |

The calibrated numerical-depth block-CV RMSE is 4.088 (continuous interaction) vs 3.957 (complete-loss interaction), additive 4.073; hybrid RMSE 4.053 vs 4.066, additive 4.061. All 12 new configurations have 500/500 estimable draws. Inference uses spatial-distance/block covariance and plant clade permutations; the nominal .0141 is exploratory, not independent confirmation or a spatially supported mechanism. Median assessed species per all-NH source pool = 16, median full vascular source-pool coverage .257%; no zero imputation, three islands remain unsupported. The pure geographic mainland scope also includes native crops; all-NH additionally admits northern island-origin evidence. Calibrated dependence is a cross-study approximation, not experimental selective long-tongue removal or measured island-level pollination service. 

Detailed sources, assumptions, data checksums, support and alternative thresholds: [MAINLAND_INTERACTION.md](../../../analysis/article_a_tropical_sc_20261219/MAINLAND_INTERACTION.md), [direct_effectiveness_notes.md](../../../analysis/article_a_tropical_sc_20261219/direct_effectiveness_notes.md), [expanded_dependence_notes.md](../../../analysis/article_a_tropical_sc_20261219/expanded_dependence_notes.md), [rodger_dependence_notes.md](../../../analysis/article_a_tropical_sc_20261219/rodger_dependence_notes.md), rodger_support.csv, rodger_efficiency_cv.csv, rodger_replay_results.csv, rodger_replay_cv.csv. Actions run [50602286377](https://github.com/zuizui0223/island/actions/runs/50602286377) checked pinned EuPPollNet inputs and independently refit the paired contrasts from anonymous sufficient statistics. Licensed input fits were executed locally, and full data permissions/reviewer access and archive release remain open. 

### S17.4.5. Plant-specific depth matching within candidate source pools

The 276-island panel was re-expressed as plant-by-island cells using independent WCVP source-plant membership, the existing numerical depth subset, and the same 500 detection and mouthpart draws. Evaluate loss and complete-loss probability at each plant's own depth, not a community reference. Require source reach in ≥95% of draws; exclude recorded introductions, retain only groups with variation in recorded plant occurrence, and compare the same species across islands within spatial blocks while absorbing island intercepts. Control source reach, source area fraction, and depth interactions with geographic, climate and pollinator covariates. A plant not recorded is not a verified absence; broad source membership does not establish colonization opportunity. Conditional models are linear probability models in PP, with a conservative sum of phylogenetic-clade and spatial-block cluster covariance and between-draw uncertainty; inclusion–exclusion two-way clustered sensitivity has the same inference. Exposure SD is panel-specific; subset comparisons are descriptive.

| Panel | Islands | Species | Variable cells | Loss | Complete loss | Difference p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Species × block and island fixed effects | 268 | 1,076 | 39,052 | −.766 | −.258 | .753 |
| Species and island fixed effects | 276 | 1,115 | 61,555 | −.598 | −.430 | .931 |
| Native or range-compatible recorded cells (unknown records excluded) | 268 | 969 | 28,252 | −1.051 | −.243 | .673 |
| Depth ≥10 mm | 268 | 455 | 17,754 | −.425 | −.258 | .961 |
| Depth ≥20 mm | 268 | 146 | 4,497 | −2.800 | −.704 | .723 |

Main intervals for loss and zero: [−3.622,2.090] and [−1.338,.823]; direct difference −.508 [−3.803,2.786]. All eight configurations (including source support and detection sensitivities) have 500/500 estimable draws, and both coefficients are negative in all eight, but overlapping panels do not provide eight independent confirmations. Only 223/39,052 main cells have mean zero probability >.5, all depth at least 20 mm. The deep subset remains imprecise. These results do not establish that potential function loss filters the distribution of individual plants or that complete loss is uniquely important. See [H4_SPECIES_REACH.md](../../../analysis/article_a_tropical_sc_20261219/H4_SPECIES_REACH.md), h4_species_support.csv and h4_species_results.csv for the full design, covariance diagnostics and aggregate replay. Source-window overlap is not modeled separately across blocks, and fixed species effects do not remove unmeasured plant-specific habitat differences within blocks.

### S17.4.6. Actual pollen delivery versus visitation in matched island and mainland plants

Reanalysis of Hiraiwa and Ushimaru (2024), Functional Ecology, doi:10.1111/1365-2435.14527, public Figshare v1 (doi:10.6084/m9.figshare.25025000.v1). Join pollen measurements to site–season metrics using two reported numerical keys; 572 original flowers, 551 flowers in 119 paired species–site–season cells (five Izu island, three Honshu sites; ten species). Use species-by-season fixed effects and the independently pooled mean tube depth of each plant species, scaled per 10 mm. Equal cell weights; conservative sum of site and plant cluster-score covariance, t(7). This is an exploratory reanalysis of one published study, not external replication of that study. All-cell standardized pollen slope −.432 [−1.011,.147], p=.121; log(1+mean pollen) slope −.739 [−1.410,−.069], p=.035.

On the shared complete-case sample (88 cells, 416 flowers, 16 species–season strata), the standardized pollen and visit slopes were −.603 (p=.037) and +.162 (p=.560). The direct paired contrast, standardizing both endpoints on the same 88 cells, was −1.127 [−1.943,−.310], p=.014; log-pollen versus standardized visit contrast −.636 [−1.255,−.017], p=.045. The paired standardized contrast was negative throughout leave-one-site and leave-one-plant analysis. Adjustment for visitation retained a negative pollen slope (−.615, p=.032); joint adjustment for measured matching and visitor breadth weakened its nominal support (p=.064). These are not tests of visit-frequency equivalence, causal mediation or measured individual-visitor efficiency. Eight sites constrain spatial inference, and the result is sensitive to endpoint and complete-case selection.

An auxiliary public network screen matched the same plant and visit-recording method between geographically nearby island and mainland sites. No same-study pairs qualified at 500 km, and the stringent 1,000-km support was only two species. Relaxed EuPPollNet matching and equal 20-record rarefaction retained 59 pairs (19 plants, seven island and eight mainland studies); island-only recorded visitor share was .651 versus .153 from pooled common-frequency draws. For potential three-family reach at fixed 10 mm, mean lost mainland share was .115 and novel island share .015; at 20 mm, .196 and .001. These fixed-depth scenarios and public taxon reach draws do not identify total functional compensation, and cross-study differences and clustered pairs preclude a general causal replacement claim. Web of Life had no qualifying matches. No protected raw rows are redistributed. Full design, source checksums, support and results: [H4_REWIRE.md](../../../analysis/article_a_tropical_sc_20261219/H4_REWIRE.md).

### S17.4.7. Regional visitors, alternative channels and source-pool composition

**Direct regional reach comparison.** The expanded geographic occurrence screen found 1,054 islands with precise records of at least one focal family. Rarefaction of mainland/island records, direct trait support, mouthpart coverage of at least 50% and regional support gates reduced the common comparison to 348 islands (306 northern midlatitude, 42 tropical; 59 blocks; 606 island-family rows). Southern and high-northern samples could not support regional slopes. Use the same 500 mouthpart draws, fixed family-specific thresholds (10 mm Apidae, 5 mm Syrphidae, 30 mm feeding Sphingidae), 1,000-km mainland windows (500-km sensitivity), within-family standardization, WP-20 clade residuals, coherent plant-label permutation and joint spatial/source covariance. Selective loss is the difference in fraction of trait-resolved rarefied richness reaching each threshold, separate from log richness loss. One unit of total weight per island across family rows; endpoints share islands but not necessarily scored plants. This analysis estimates potential reach, not detection-adjusted occupancy or actual pollen delivery.

| Floral outcome | Tropical minus northern reach-loss slope (PP) | 95% interval | Spatial/source p | WP p |
| --- | ---: | --- | ---: | ---: |
| Shallow/open | +.001 | [−.846,.848] | .999 | .999 |
| Radial | +.051 | [−.199,.300] | .686 | .443 |
| Plain colour | −.174 | [−.976,.627] | .665 | .312 |

All spatial Holm p = 1. For shallow flowers, richness-loss regional contrast +.760 (p=.125), reach-minus-richness contrast −.760 (p=.185). In 152 hawkmoth-only islands the shallow reach-loss regional contrast was −.073 (p=.917). These analyses did not identify superior explanation by potential reach.

**Observed co-visitation versus source overlap.** Web of Life weighted and unweighted positive links and the pinned EuPPollNet data (doi:10.5281/zenodo.15183272, version 1.3.0) were classified consistently, with duplicate DOIs removed, unresolved links excluded and broad-order EU studies selected. Restrict to bee-visited plants, sites with at least two detected guilds and at least three eligible plants. Rarefy to two distinct visitor labels conditional on a bee label; estimate the probability of any non-bee or butterfly/bird co-visitation; weight sites equally within studies and studies equally. This conditional measure does not assess single-guild communities or effectiveness.

| Web of Life island screen (k=2) | Northern (8 study labels) | Tropical (4 study labels) | Difference [95% Welch interval] | Study-label permutation p |
| --- | ---: | ---: | --- | ---: |
| Any non-bee alternative | .754 | .949 | +.195 [.039,.352] | .0242 |
| Butterfly/bird alternative | .145 | .376 | +.231 [−.299,.762] | .135 |

Any-alternative difference remains positive when deleting any one study label (+.169 to +.246), but strict resolved-coverage support is only one study per region, k=3 has only three tropical studies, and qualifying tropical mainland studies are absent. Thus a regional difference in co-visitation is not a demonstrated buffering mechanism or a region-by-island interaction.
 
Independent candidate mainland pools constructed using WCVP regions and the same geographic windows contain empirical alternative scores for 320 plants from 29 mainland studies; 107 plants have nonzero butterfly backup and none has reliably nonzero bird backup. On the 311-island comparison (285 N, 26 T, 54 blocks), median assessed source coverage was 1.76% of the full native candidate pool. Joint backup-by-reach/richness-loss and regional interactions (Apidae and Sphingidae; Syrphidae failed support) yield no supported modification: shallow −.215 (p=.632), radial −.140 (p=.309), plain +.340 (p=.392), Holm p=.927 for all. The nominal radial reach-minus-richness contrast −.528 (p=.024) does not recur at 500 km or in the hawkmoth-only analysis. The separate 305-island whole-vector clade null for floral diversity (Rao Q over paired depth/symmetry/colour) also gives an uncertain regional modifier −.082 [−.583,.418], p=.743.

**Guild composition and retained opportunity.** An independent iNaturalist/GBIF occurrence-platform screen (2010–2021; no eBird) compared Bombus, six butterfly families and three nectar-bird families on shared island/mainland source geometry. Joint rarefaction uses expected source richness S, island richness I, shared richness J, and retained source contribution J/sum(S). No failed request is a biological absence; ratios conditional on source presence are not true occupancy or dispersal estimates. Of 177 screened islands, 106 retained at least 30 joint records and all three direct floral traits (70 N, 36 T). Mean source Bombus share was 9.18% N versus 2.37% T; expected shared contribution 3.63% versus .0103%; conditional retention 37.1% (68 islands) versus 5.7% (10 islands). The paired net richness-loss isolation-slope differences Bombus minus butterfly (−.601; 108 islands, p=.033) and Bombus minus nectar bird (−.648; 48 islands, p=.045) run opposite to preferential Bombus loss on this measure. Neither identifies actual dispersal capacity. Source composition and all three retained contributions did not explain the regional isolation slopes (paired shallow change p=.437, radial .354, plain .430), and spatial-block prediction did not improve. In 94 islands the any-guild versus single-guild shallow loss contrast was +1.173 [−.652,2.997], p=.199; radial −.242 (p=.256, 100 islands), plain −.333 (p=.412, 96 islands). These are independence/alternative-opportunity scenarios, not measured effective substitution.

Sources, full covariance, support gates and sensitivities: [H4_MACRO.md](../../../analysis/article_a_tropical_sc_20261219/H4_MACRO.md), [H4_BACKUP.md](../../../analysis/article_a_tropical_sc_20261219/H4_BACKUP.md), [H4_DISPERSAL.md](../../../analysis/article_a_tropical_sc_20261219/H4_DISPERSAL.md), [H4_GUILD_RETENTION.md](../../../analysis/article_a_tropical_sc_20261219/H4_GUILD_RETENTION.md), [H4_FLORAL_GUILD.md](../../../analysis/article_a_tropical_sc_20261219/H4_FLORAL_GUILD.md), [H4_FUNCTIONAL_SUBSTITUTION.md](../../../analysis/article_a_tropical_sc_20261219/H4_FUNCTIONAL_SUBSTITUTION.md).

### S17.4.8. Matched three versus six guilds and source dependence

Extend the same 177-island frame with other bees, hoverflies and hawkmoths (six groups: Bombus, butterflies, nectar birds, other bees, hoverflies, hawkmoths). Public occurrence acquisition [50667546516](https://github.com/zuizui0223/island/actions/runs/50667546516) returned 129 failed requests out of 1,416, zero subtraction mismatches; failed calls are not used as zeros. At the 30-record threshold 81 islands have complete six-group occurrence support globally. Exact local source-site matching failed the tropical support gate. The feasible WCVP native source-pool transfer uses the same mainland polygons with >=80% approximate TDWG level-3 geographic assignment and >=1% assigned source area per region; network observations may be elsewhere on the mainland. On each trait endpoint use identical source species/site sets and island rows for three- and six-guild versions, equal sites within study and studies within plant, >=3 source plants per trait state. Do not use realised island flora to construct predictors.

Let A_g = min(1,S_g) be a recorded opportunity and R_g = A_g J_g/S_g the retained opportunity (S=0 yields no documented source opportunity). For a plant-site's observed guilds, the independent-channel scenario defines any-source opportunity 1−product(1−A_g), retained opportunity 1−product(1−R_g). Their difference is modeled opportunity loss, not estimated pollination probability. Selective loss is negative-state minus positive-state plant mean; the six-minus-three contrast tests incremental loss conditioned on the three-guild contrast. Additional-channel rescue fraction is the ratio of regional mean focal-three loss covered by retained additional opportunities to the regional mean focal-three loss. New channels also introduce source opportunities, so total six-guild loss can rise even where additional channels provide rescue.

| Endpoint | N/T islands | North/Tropical rescue (%) | Incremental six vs three beta [95% CI] | Paired six replacing three isolation-slope change [95% CI] |
| --- | --- | --- | --- | --- |
| Plain | 53/20 | 29.5 / 3.7 | +.475 [−3.495,4.444] | −.273 [−1.502,.956] |
| Radial | 53/21 | 29.2 / 8.5 | +.156 [−.976,1.287] | −.396 [−1.728,.937] |
| Shallow | 53/21 | 27.8 / 8.4 | −.377 [−1.891,1.137] | +.666 [−.606,1.937] |

The rescue summaries are descriptive, not inferential regional differences. Models adjust region × standardized isolation, area, four climate PCs, effort, sampling and source-state counts, studies, source richness and original guild share; WP-20 centered plant proportions, spatial/source HC3 kernel and common spatial-block CV. Three vs six replacing three regional slope change p=.653/.548/.293. No nominal p<.05 for the additional-guild term in 21 sensitivity fits; common-three and >=50% linked-visitor coverage shallow comparisons fail tropical support. Block CV RMSE three vs six: plain 2.595→2.890, radial .858→1.019, shallow 3.261→3.485 PP. 

A complementary source dependency proxy used the negative-minus-positive floral state difference in observed distinct visitor taxon shares (all resolved visitors in denominator), interacting each guild's share difference with its recorded opportunity loss. Main effects of share and loss are included, separately and jointly over all six groups; pooled loss is the sum of groupwise raw dependency contrasts × raw loss. Sensitivity uses exclusively recorded guilds, not physiological dependence. At primary effort, on the same 73–74 islands:

| Group | Plain beta (p) | Radial beta (p) | Shallow beta (p) |
| --- | ---: | ---: | ---: |
| Bombus | +.028 (.976) | +.070 (.836) | −.284 (.635) |
| Butterfly | −.359 (.394) | +.033 (.920) | −.002 (.998) |
| Nectar bird | −.745 (.712) | +.210 (.262) | +.629 (.898) |
| Other bee | +1.193 (.311) | +.107 (.685) | −1.114 (.132) |
| Hoverfly | +.344 (.564) | −.005 (.973) | −.253 (.675) |
| Hawkmoth | +.022 (.954) | +.010 (.925) | −.549 (.269) |

Among 122 fitted model triplets and 187 overlapping interaction estimates, none has nominal p<.05 (minimum .05687). The joint six-guild model numerically attenuates shallow region slope +2.518 to −.619, but the paired change is imprecise (−3.137 [−17.639,11.364], p=.661), condition number 164, and spatial CV RMSE worsens (3.244→6.067). The low-dimensional pooled measure gives shallow beta −.709 [−3.131,1.714], p=.554; regional slope +2.518→+2.724 (paired p=.854). Neither model demonstrates explanation of regional trait response. All are cross-sectional proxies; actual timing of loss and plant dependencies are not measured.

Full derivation, all endpoints and sensitivity results: [H4_SIXGUILD.md](../../../analysis/article_a_tropical_sc_20261219/H4_SIXGUILD.md), [H4_SIX_FUNCTION_MODEL.md](../../../analysis/article_a_tropical_sc_20261219/H4_SIX_FUNCTION_MODEL.md), [H4_DEPENDENCE_LOSS.md](../../../analysis/article_a_tropical_sc_20261219/H4_DEPENDENCE_LOSS.md). Actions replays [50669028292](https://github.com/zuizui0223/island/actions/runs/50669028292) and [50676229550](https://github.com/zuizui0223/island/actions/runs/50676229550) reproduce estimates from anonymous sufficient matrices, not private-data ingestion.

### S17.4.9. Empirically weighted pollination importance: direct support and transfer

Use the public paired data accompanying Page ML, Nicholson CC et al. (2021), *American Journal of Botany* 108, 2196–2207, doi:10.1002/ajb2.1764 (paired table doi:10.6084/m9.figshare.16160265.v1, metadata doi:10.6084/m9.figshare.16337136.v1). This reuses the paired compilation in S17.4.4 but addresses six-guild regional floral response, rather than the northern length-dependent Rodger overlap. There are 623 rows, 102 plant species and 69 study IDs. Observations with nonnegative paired values are classified using the named visitor taxa and original group; ambiguous/broader taxa kept in the denominator, not assigned to focal groups. Normalize frequency v and importance v×e within plant, study, site, year, outcome and frequency metric. Strict subset: native noncrop plants, conspecific pollen grains per visit, explicit rate measures, at least two reported taxa and positive denominators (58 contexts, 47 plants, 26 study families). Expanded native-all-endpoint and all-frequency modes retain 79 contexts/67 species and 94 contexts/82 species respectively. Context-normalization does not equate pollen, fruit or seed endpoints or estimate lifetime reproduction.

| Guild | Raw rows | Plants (overlapping) | Strict relative frequency | Strict relative importance | Strict study labels |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bombus | 145 | 54 | 1.354 | 1.450 | 16 |
| Butterfly | 28 | 13 | .724 | .392 | 7 |
| Nectar bird | 21 | 10 | 1.102 | 1.113 | 4 |
| Other bee | 252 | 81 | 1.078 | 1.128 | 19 |
| Hoverfly | 72 | 32 | .782 | .595 | 5 |
| Hawkmoth | 11 | 8 | 1.342 | .172 | 5 |
| Other/unresolved | 94 | 46 | .768 | .655 | 17 |

The factors are context-mean normalized per reported taxon and study averaged, not absolute efficiencies or universal guild ranks. Study-level variation and sparse bird/moth data limit transfer. Additional Dryad acquisitions (10.5061/dryad.17pp3, 10.7280/D19X0D, 10.5061/dryad.05qfttf1n) failed (401/403); first two already appear in the meta-analysis; the latter has deposition data, not necessarily paired visitation. No fabricated rows or new independent study count.

**Direct analysis:** only exact measured plant species in the independent candidate source pools; compare trait-state differences of guild loss weighted by the measured frequency or importance share. At >=30 joint records and >=3 measured plants of each state, strict N/T support is plain 0/0, radial 15/0, shallow 13/0; all-frequency support is 16/0, 15/0, 15/0. Relaxing to one plant/state in all-frequency support gives 22/4, 19/1 and 49/2. Strict local-source geography also gives no eligible tropical islands. No valid regional contrast under the existing minimum 35 islands and eight per region; **direct test not estimable**, not evidence of no effect.

**Secondary transfer:** preserve the six-guild source-network plants and island support. Multiply observed visitor taxon counts by relative frequency or importance calibration factors (include other visitors in the denominator), then normalize. Hybrid replaces inferred shares with exact measured shares for any matched plant, including measurements transferred across localities. Median exact coverage in strict hybrid = 0% plain, 2.59% radial, 5.45% shallow. The calibrated comparisons use the same 73–74 islands. Models: baseline M0, M1 visitation-weighted loss, M2 M1 plus importance-minus-visitation contrast, M3 importance-weighted loss instead. Same controls and inference as above; calibration factor uncertainty is not fully propagated.

| Endpoint | M2 incremental beta [95% CI] | p | Regional slope M0→M3 | Paired change p | CV RMSE M0/M1/M3 |
| --- | --- | ---: | --- | ---: | --- |
| Plain | +.167 [−3.478,3.811] | .926 | −.760→−.743 | .993 | 2.603/3.154/3.176 |
| Radial | +.423 [−.347,1.193] | .270 | +.045→−.045 | .830 | .901/1.012/1.017 |
| Shallow | −.472 [−1.372,.428] | .292 | +2.518→+2.602 | .916 | 3.244/3.376/3.382 |

Across 72 fitted families (144 overlapping coefficients for incremental and importance terms), none has nominal p<.05. Hybrid shallow regional slope +2.518→+2.722 (paired p=.818). The transferred calibration does not improve prediction or show explanation of the regional contrast. It is not a direct measure of plant-specific effective losses and cannot refute the proposed channel-dependent mechanism.

Public paired data acquisition [50679182858](https://github.com/zuizui0223/island/actions/runs/50679182858) (artifact 17386963701, SHA256 e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a). [50679818466](https://github.com/zuizui0223/island/actions/runs/50679818466) verifies public-data calibration, coverage gate and local model coefficient replays from anonymous Schur sufficient matrices; it does not rerun private plant matching. Raw data are not committed; source license and editorial reviewer access require confirmation. Full sources, code and all sensitivities: [H4_EFFECTIVENESS.md](../../../analysis/article_a_tropical_sc_20261219/H4_EFFECTIVENESS.md).

### Integration across H1–H4

The extensions sharpen the distinction of H1 between compatible lineage composition and autonomous reproduction, motivate H2 as a joint-architecture rather than a simplification hypothesis, add H3 evidence for visitor-dependent functional consequences, and frame H4 as a distinction among taxonomic loss, potential channel overlap and effective pollen delivery. The regional comparisons and the local pollen-delivery contrast motivate the source-dependence × functional-substitution hypothesis, but the six-guild regional mechanism remains unidentified. They do not establish a causal history, a formal global regional interaction or a universal threshold of pollination function. Preserve the original positive core findings and their original test families without selecting favourable nominal results from the developmental extensions.
