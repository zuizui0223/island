# Supplementary information

## One reproductive constraint, two routes to reproduction across the world's islands

Appendices S1–S7 describe the data, core analyses and limitations. S8–S9 examine paired floral architecture and candidate mainland reference composition; S10–S11 present animal-channel limitations and matched-carrier comparisons; S12 documents source citations; S13 provides additional methods and sensitivities; S14 describes the matched bee richness analysis; S15 evaluates tube-depth denominators; S16 evaluates retrospective plant-assembly alternatives to the tropical symmetry–depth response; S17 summarises subsequent regional source-retention and functional-replacement tests under contemporary H4 (not former H4 = H3b). Table S2b reports the separate numerical sensitivity. Literature citations refer to the main manuscript reference list. Some table filenames retain earlier hypothesis labels (former H3 = H3a; former H4 = H3b).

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

Each publication again contributes total weight one and uncertainty is publication-cluster robust. Table S6a reports two-sided t P values with df equal to the number of publications minus one. The 24 December hash-verified original-input replay reproduced all six estimates, standard errors and counts; recomputing these finite-publication P values reproduced every displayed value. Asymptotic normal-reference P values are retained only in the machine-readable replay receipt and are not the manuscript's inferential reference.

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

On the exact same mask and covariates, the difference of the two component slopes equals the slope of D_i to numerical precision. The two additional unconditioned H1 component tests form a Holm2 family. H2 component estimates are descriptive. All four fitted difference slopes reproduce their parent outputs. For the updated Figure 4, the original Direct ledger and geographic inputs were restored and hash-verified. All displayed component and conditioned paired slopes and spatial-cluster standard errors matched the frozen estimates. Equal-island means within distance bins show observations; fitted prevalence and paired differences use the original models at mean nuisance covariates within central 90% predictor support.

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

The corrected H2 results therefore support a partially separable floral response: accessibility estimates remained positive after reproductive-assurance adjustment in all four regions, but FDR support was concentrated in northern high latitudes and the tropics. The strength and detailed form of the additional floral response are geographically contingent (Figure 3b).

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

Mutual polygon overlap >=0.90, 225 matched units; single-state species-direct H/M endpoints. Primary 14 endpoint tests, separate eight SC-conditioned floral tests, both Holm-adjusted within original families. Equal-island linear models, log10(FinalRichNat+1), corrected log distance, log area, four climate PCs, published effort log10(coverage_adj+0.01), spatial-block CR1 finite-cluster t. Same depth rosters: north-mid 88/25, tropics 115/45. Original unconditioned upstream Holm2 .024012/.010558. North-mid bee–depth Holm14 .041489 and SC-conditioned Holm8 .048682; tropical both 1. All other endpoint tests in those families unsupported. Common-support regional contrasts both Holm=1. These families are not interchangeable. The updated Figure 5 additionally refitted the four displayed matched-depth models on the restored original Direct ledger, geography and archived bee match. Both regional rosters, bee and distance slopes, and clustered standard errors matched the frozen results. Observed bins use equal-island means (log richness in panel a); model curves use mean nuisance covariates within central 90% predictor support.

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


---

# Appendix S17. Regional pollinator context: source composition, retention and potential functional replacement

## S17.1 Scope and design

These December 19–21 outcome-informed extensions test the animal-side H4, not H3b (the earlier archive's H4). The working expectation is that poorly replaceable visitor channels would selectively filter plant assemblages, and that differences in source opportunity and retention could account for geographic variation in isolation–floral trait relationships. The main manuscript's matched published native-bee result in S14 is unchanged. The follow-ups use smaller, overlapping rosters, not independent replications, and were not selected into the original frozen result family. They test recorded floristic composition rather than within-species evolutionary change or realised pollination service.

Three outcome fractions (white/green/brown primary colour, radial symmetry, shallow/open tube) use unambiguous direct-evidence species, exclude documented introductions, and are centred on worldwide WP clade reference means (depth 20; 10/40 sensitivities). Different traits need not share plant carriers. The geography and climate controls derive from the existing corrected island frame. Mainland source windows are contemporary candidate pools, not known ancestors. Exact matching and explicit minimum trait, island and regional coverage criteria are maintained; failed queries and unresolved trait states are not zeros. Occurrence dates 2010–2021. Source-to-island loss uses expected richness under equal-record hypergeometric rarefaction, not presence–absence truth, actual migration or service. In the six-guild geographic panel, groups are Bombus, other bees, six butterfly families, three nectar-associated bird families, Syrphidae and Sphingidae; participation alone does not establish effective pollination. Source and island expected shared richness is the sum of products of species inclusion probabilities under independently equalized record draws. Let S be expected source richness, J shared expected richness, A=min(1,S) and R=A×J/S when S>0 (otherwise no modelled source opportunity). A−R is an opportunity-loss proxy.

To distinguish availability from composition change, the source guild share and conditional shared retention were estimated separately. For the focal-family reach screen, family-specific mouthpart length thresholds and 500 existing posterior draws quantify a potential-reach composition deficit separately from total rarefied richness loss. In the plant-linked analyses empirical mainland network co-visitors were restricted to existing WCVP candidate mainland source pools; this requires geographic transfer of network observations when local source-site support is insufficient. Plant-site portfolios retain recorded guild associations. Three- vs six-guild comparisons use identical plant/site and island rows within each endpoint. An independence scenario uses 1−product(1−A) and 1−product(1−R) for any-channel opportunities; it does not imply actual independent functioning. Expected selective loss contrasts negative versus positive floral states, and models distinguish mean loss from trait-selective loss. Controls include area, climate PCs, isolation × region, effort, source characteristics and sampling/coverage; where applicable, spatial/source kernels and HC3 inference, paired cross-model contrasts and common held-out spatial blocks are used. Region-specific tests require fixed support gates; geographic holdouts do not ensure independent source pools. Sensitivities overlap, p values in the exploratory families are nominal unless stated otherwise, and no claim of equivalence follows from unsupported results.

## S17.2 Source and reach results

The three-guild source screen included 106 common islands (70 northern midlatitude, 36 tropical, 39 spatial blocks). The source Bombus share averaged 9.18% versus 2.37%, while contributions of shared Bombus richness to total source richness were 3.63% versus 0.0103%; these are conditional on the observed roster. The adjusted regional isolation contrast for shallow/open, radial and plain colour changed 0.718→0.128, −0.100→0.068 and −0.979→−0.361 pp respectively; paired change p=.437, .354 and .430. Held-block RMSE did not improve. In the 177-island screen, paired net richness-loss isolation slope differences Bombus minus butterfly and Bombus minus nectar birds were −0.601 (108 islands, nominal p=.033) and −0.648 (48 islands, p=.045), opposite the predicted preferential Bombus richness loss. These are not dispersal rates or plant-specific losses.

The three-family potential-reach analysis located 1,054 candidate islands but had comparable primary support on 348 (306 northern, 42 tropical; 59 blocks; 606 island-family rows). Southern extratropical and northern high latitudes failed regional coverage requirements. Family thresholds were 10 mm Apidae, 5 mm Syrphidae and 30 mm Sphingidae; at least 50% covered rarefied richness on both sides and at least 10 records were required. Regional reach-loss contrasts (tropical minus northern, pp per within-family SD) were shallow +0.001 [−0.846,+0.848], radial +0.051 [−0.199,+0.300], plain −0.174 [−0.976,+0.627]; all Holm spatial p=1. The shallow reach-minus-richness regional contrast was −0.760 pp (nominal p=.185). No superiority of selective reach loss was established.

For six-guild matched richness (53 northern/23 tropical islands, 32 blocks), unadjusted tropical-minus-northern unshared richness fraction was +12.99 pp [−4.32,+19.98], source-composition component −0.38 pp and shared-retention component +13.37 pp. Overlap weighting on isolation, area and matched effort reduced the descriptive difference to +2.76 pp [−8.25,+9.21]; including mainland source richness yielded +0.28 pp [−9.62,+7.63]. Without Bombus the analogous adjusted gap was +2.17 pp, and −0.09 pp when including source richness; intervals included zero. Climate-adjusted overlap failed. The adjusted samples target different overlap populations and the attenuation is not causal attribution. No floral trait outcome is used in this decomposition.

## S17.3 Plant-linked opportunity tests

Table S17a reports the identical-support three- vs six-guild comparison at ≥30 records. M0 = geographic baseline; M1 adds three-guild selective loss; M2 adds three-guild loss and six-minus-three selective loss; M3 replaces the three-guild predictor with six-guild loss. Regional slopes are tropical minus northern in pp per SD isolation; coefficients for the incremental term are pp per predictor SD. The marginal baseline regional slope itself was unsupported at nominal .05 for all three endpoints. Strict local-site source matching yielded zero eligible tropical islands. The feasible transfer used only source-eligible plants, minimum three per state; no island flora used as predictor.

| Trait | Islands north/tropical | Regional slope M0/M1/M2/M3 | M2 increment [95% CI] | Paired M3−M1 change p | Spatial CV RMSE M1/M2/M3 |
|---|---:|---|---|---:|---|
| Plain colour | 53/20 | −0.760/−0.402/−0.234/−0.676 | +0.475 [−3.495,4.444] | .653 | 2.595/2.805/2.890 |
| Radial symmetry | 53/21 | +0.045/+0.354/+0.202/−0.042 | +0.156 [−0.976,1.287] | .548 | 0.858/0.995/1.019 |
| Shallow tube | 53/21 | +2.518/+1.883/+1.744/+2.549 | −0.377 [−1.891,1.137] | .293 | 3.261/3.511/3.485 |

Across 21 sensitivity fits the incremental term had no nominal p<.05 (minimum .445). The hypothetical proportion of lost three-channel opportunity rescued by added channels was 29.5%, 29.2%, 27.8% in northern cohorts versus 3.7%, 8.5%, 8.4% in tropical cohorts for plain, radial and shallow traits, respectively. These are ratios of regional mean opportunity quantities, without a direct regional contrast or biological validation. Adding guilds can increase total loss when it expands source opportunity; these fractions are not realised compensation.

The original three-guild portfolio scenarios (94–100 islands, endpoint-specific support) yielded primary backup-effect p=.199, .256 and .412 for shallow, radial and plain, respectively. Species-dependent lost-opportunity interactions (187 correlated estimates) had no nominal p<.05. A decomposition into mean loss and selective loss yielded no supported selective coefficient or regional interaction in 45 estimable sensitivity panels and all 45 adding-selective models worsened spatial CV. These tests do not establish the absence of functional dependence or substitution.

## S17.4 Empirical contributions and hypothetical replacement

We used Page/Nicholson noncrop native plant contexts containing matched visit rate and conspecific pollen delivery per visit, normalizing visits and visits × pollen deposition across reported visitors in each context. The strict dataset comprised 58 contexts, 47 plants and 26 study families. Exact species contribution weights and the six-guild source proxy were linked to candidate source plants. Strict direct island-colour, symmetry and tube samples had 0, 15 and 13 islands, respectively, with zero tropical support. Thus no direct regional coefficient exists. The feasible hybrid analysis transfers study-weighted guild-level calibration factors to network visitor counts when exact species measurements are unavailable; medians of measured source species coverage were 0%, 2.59% and 5.45% across the three endpoints. It cannot be described as a globally measured plant-specific contribution.

In the 73–74-island transfer model, the incremental importance-minus-visit coefficients for plain, radial and shallow outcomes were +0.167 [−3.478,3.811], +0.423 [−0.347,1.193] and −0.472 [−1.372,0.428] (nominal p=.926,.270,.292). Paired regional slope changes were unsupported (p=.993,.830,.916); no incremental or importance coefficient was nominally supported across 72 correlated model families. Geographic baseline vs pollen-weighted RMSE was 2.603→3.176, 0.901→1.017 and 3.244→3.382.

A complementary exact-species candidate occurrence analysis had 463 plant–island pairs from 30 measured plants across 58 islands. In the small northern colour contrast (135 pairs, 13 plants, 19 islands), importance-weighted loss × plain colour was +2.492 [1.434,3.550], nominal p=.000475; visit-weighted loss × colour alone was +2.669 [1.670,3.668], while the incremental importance-minus-visit coefficient was −0.488 [−4.852,3.876], p=.806. The radial contrast was unsupported (p=.252); the tropical colour contrast and other regional interactions were not estimable. Recorded occurrence is not occupancy or colonisation, and this is not evidence of added explanatory value of pollen weighting.

An independent exact-species total-animal-dependence dataset (Rodger et al., not guild-specific replacement) yielded 136 islands/232 plants: northern isolation slope −0.0394 [−0.0667,−0.0121], family-label null p=.070; tropical interaction −0.0113 [−0.0622,0.0396], p=.761. Functional group breadth had 102 islands/155 plants; neither the northern slope nor the regional interaction was supported. Excluding GloPL-derived measurements weakened the dependence result (66 islands, −0.0165 [−0.0552,0.0221], p=.398). This is relevant to the limits of weighting the H4 visitor opportunity proxy, not a new pollen-limitation test; no H3 estimates are changed.

The cross-guild flow scenario allocated hypothetical retained capacity (0.5 or 1 times retained opportunity weighted by importance) to lost donor channels, without double counting capacity. Off-diagonal flow does not imply observed behavioural rewiring. No rescue coefficient was nominally supported across 18 sensitivity panels, and no net-loss model improved geographic-block CV versus its geographic baseline (six improved relative to loss-only models).

## S17.5 Morphological matching and measurement limits

Exact species matches combined published flower tube length and symmetry with visitor mouthpart length and comparable body size (body length or intertegular distance; never mix different size metrics). Derived mouthpart predictions were excluded. The scenario requires mouthpart reach ≥ tube length and comparable body size within a factor 1.5 for bilateral flowers or 2 for radial flowers relative to the lost visitor; these thresholds are assumptions rather than fitted physiological constraints. Actual floral opening width, reward position, pollen contact and behavioural changes were not observed. Unknown pairs were treated as unknown, with optimistic and conservative model scenarios rather than statistical bounds. Capacity is spent at most once.

The source inventory included 2,279 plant tube lengths, 1,907 symmetry taxa, 412 mouthpart length taxa, 573 intertegular distances, and 338 body lengths. In the mainland network only 407/1,094 plants had exact tube length and 40/1,835 visitor species had exact mouthpart length; 95 plants had at least one fully specified alternative pair. The median exposure-weighted complete-pair fraction was 1.41%, 1.44%, 2.39% (plain, radial, shallow). At ≥50% coverage only one northern island (radial) was eligible; no regional fit. Independent strict-predicate empirical pollen/visitation audit found 13 jointly measured rows for 10 plants, zero tropical rows, and zero contexts with two complete visitors; no empirical calibration of morphology-to-delivery thresholds was possible.

Across 18 correlated sensitivity panels, optimistic morphology net-loss models improved block-held-out RMSE compared with unrestricted flow in 11/18 but in 0/18 compared with geographic-plus-coverage baseline. No incremental morphology coefficient was nominally significant; the exploratory radial incremental model at capacity 0.5 yielded +0.860 [−0.290,2.011], p=.137 and RMSE 1.088 vs geographic baseline 1.115, not robust to capacity 1. This is not evidence of a predictive morphology mechanism. We preserve this partial favourable comparison alongside the adverse results.

## S17.6 Interpretation, provenance and reproducibility

The evidence supports a restricted correspondence between bee richness and northern floral depth (S14) and describes differences in visitor source portfolios, but does not establish a regional interaction or demonstrate that alternative guilds compensate for loss of particular effective pollinators. Neither the broader guild count nor more detailed opportunity models supply the missing global functional evidence. Local paired pollen-receipt versus visitation evidence is not integrated as a global H4 result. All earlier pollen-addition tests remain H3a/H3b. Follow-up analyses involving visitation × single-visit conspecific pollen deposition are animal-side contribution estimates, not pollen-addition limitation measurements.

Pinned analysis records (complete methods, model families, source IDs, raw-data access limits and aggregate replay instructions):

- [Three-guild source composition and retention](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_FLORAL_GUILD.md); [three-family potential reach](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_MACRO.md); [three-guild portfolio](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_FUNCTIONAL_SUBSTITUTION.md).
- [Six-guild matched comparison](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_SIX_FUNCTION_MODEL.md); [species-dependent loss](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_DEPENDENCE_LOSS.md); [empirical contribution calibration](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_EFFECTIVENESS.md); [species-level empirical panel](https://github.com/zuizui0223/island/blob/dbdb9f16a9c14c0343d3e94875ef8ffa2bfdc4c0/analysis/article_a_tropical_sc_20261219/H4_EMPIRICAL_SPECIES_PANEL.md).
- [Adjusted regional retention](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_macro_supply_retention_20261221/ADJUSTED.md); [selective loss decomposition](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_selective_loss_20261221/README.md); [total animal dependence](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_empirical_macro_20261221/RESULTS.md).
- [Cross-guild replacement](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_crossguild_replacement_20261221/README.md); [morphological replacement](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_morphological_replacement_20261221/README.md); [paired morphology coverage audit](https://github.com/zuizui0223/island/blob/3dd91269ceb9db12a3b393b878d13b4751656492/analysis/h4_morphological_replacement_20261221/PUBLIC_PAIR_AUDIT.md).

Public source acquisition and selected anonymous aggregate coefficient/finite-flow replays were performed through GitHub Actions (e.g. runs 50667546516, 50706193059, 50707308471, 50710468612, 50711871581, 50712469755 and 50713272844). Protected raw flora and source joins were fitted locally; aggregate replay is not a complete raw-data replication. Some source retrievals failed with access restrictions. These records do not grant redistribution rights. This appendix is an editorial integration of completed analysis, no refit or new results, and does not alter the frozen selectors or earlier appendix tables.

### S17.7 Additional source citations

The additional H4 sources below are distinct from the GloPL pollen-addition dataset and its H3 analyses. Dataset identifiers refer to the inputs recorded in the pinned methods above, not a claim that a later release was used.

- Page ML, Nicholson CC et al. (2021). A meta-analysis of single visit pollination effectiveness comparing honeybees and other floral visitors. *American Journal of Botany* 108, 2196–2207. [Paper](https://doi.org/10.1002/ajb2.1764); [paired visitation/effectiveness data](https://doi.org/10.6084/m9.figshare.16160265.v1); [metadata](https://doi.org/10.6084/m9.figshare.16337136.v1). Used for the contribution weighting in S17.4.
- Rodger JG et al. (2021). Widespread vulnerability of flowering plant seed production to pollinator declines. *Science Advances* 7, eabd3524. [Paper](https://doi.org/10.1126/sciadv.abd3524); [data](https://doi.org/10.6084/m9.figshare.14607882). Used for total animal-dependence and breadth in S17.4, not for guild-specific replacement.
- EuPPollNet (2025). EuPPollNet: A European Database of Plant-Pollinator Networks. *Global Ecology and Biogeography* 34, e70000. [Paper](https://doi.org/10.1111/geb.70000). The exact EuPPollNet and Web of Life snapshots used for observed visitor portfolios are identified in the pinned portfolio and network-rebuild records in S17.6; a European network database is not a global sample of local interactions.
- Floral trait inputs for S17.5: [Keasar compiled flower-trait lookup, record 17157828](https://zenodo.org/records/17157828) and [FloRes, record 6963646](https://zenodo.org/records/6963646). Visitor inputs: [pinned pollimetry direct measurement compilation](https://github.com/liamkendall/pollimetry/tree/5234bba4373342c907d393e78768e929d98617b8), [Melin et al., Supplementary Table S5](https://doi.org/10.1371/journal.pone.0217839.s005), [pinned tropical morphometrics](https://github.com/kilian-fru/tropTongue-analysis/tree/c256af02996c477ce37cdc7db021775115cd4851), [EuPollTrait, record 18032357](https://zenodo.org/records/18032357) and [Neotropical skipper measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC4412924/). The hawkmoth source and exact acquisition hashes are in the pinned morphology record and acquisition run 50712469755. Only the actual measured input columns described in S17.5 were used; no derived mouthpart estimates were substituted.

These links identify the principal added inputs. The pinned acquisition records retain file-level checks and source-specific restrictions; the complete primary-study provenance of compiled trait rows and permissions for reviewer redistribution still require author review.


# Appendix S18. Complete displays retained from the prior main figures

These figures retain the full previous main-figure panels after the main display was reorganised around the two responses. No models were refitted.

**Figure S11. Recurrent self-compatibility and variable floral associations.** Individual isolation slopes with pointwise 95% t(G−1) intervals for broad and WCVP-compatible flora, in All and Direct-only evidence. Filled symbols indicate nominal two-sided unadjusted P < 0.05; no Holm correction or pooled score is used. Coefficients are standardized within trait, region and scope. Full estimates are in Supplementary Table S2.

**Figure S12. Floral accessibility beyond measured reproductive traits.** Regional isolation coefficients for reproductive assurance (selfing_core), generalized accessibility after conditioning on reproductive assurance, and plain colour after the same adjustment. Error bars use finite-cluster t critical values. Panel titles report the finite-cluster BH-adjusted q value for generalized accessibility in the primary all-analysis scope: support is concentrated in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913), not uniformly across regions. H2 is conditional decomposition, not causal mediation or proof of a named pollinator pathway.

**Figure S13. Floral reassembly and taxonomic composition.** (a) All eight broad Direct reproductive-conditioning slots (Table S8b); open diamonds denote matched unadjusted slopes, filled circles adjusted slopes, solid lines pointwise 95% spatial-cluster intervals and dashed lines joint genus/geography sensitivity ranges (not confidence intervals). Each row uses its own matched island cohort; n is the island count. SC, self-compatibility; autonomy, autonomous/delayed selfing. (b) Between- and within-genus components of the tropical island–candidate-mainland covariance difference (Table S9b); diamonds show their sum, not the total joint-prevalence difference. (c) Climate-disjoint radial–deep joint-prevalence contrasts decomposed into depth and conditional symmetry terms (Table S9c; different cohorts from b). These post-hoc comparisons describe composition, not causal turnover or evolutionary change.

**Figure S14. Native bee richness and northern shallow/open-tube prevalence.** (A) Native bee richness and isolation on identical depth cohorts; distance is standardised within cohort. (B) Shallow/open-tube prevalence against log10(native bee richness + 1), conditional on distance, area, climate and effort, before and after assemblage self-compatibility adjustment (SC). (C) Marginal and bee-adjusted distance–depth slopes; nominal P values. (D) Descriptive northern genus-reference composition, species loading and residual. Intervals are pointwise spatial-cluster 95% intervals; no inferential intervals on the additive components. Holm families are the original two-test upstream, 14-test endpoint and eight-test SC-conditioned families. Direct regional contrasts unsupported; no mediated effect or measured service. Retrospective comparison.

