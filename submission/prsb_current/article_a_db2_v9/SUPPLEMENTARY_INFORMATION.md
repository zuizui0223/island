# Supplementary information

Reproductive assurance increases with island isolation while floral architecture diverges across regions

## S1. Sampling, source material and frozen input

The 4,379-flora union is a fixed subset of the 4,505 recorded floras; 1,037,175 unique island–species pairs are retained. The original geography comprises 8,264 units. The recovered owner V9 checkpoint (1 January 2027) contains the complete versioned All and Direct + source state tables, candidate ledger and reviewed evidence. Exact original occurrence, geography and roster hashes were verified by the replay. All contains 326,805 atomic rows and Direct + source 180,662; 231,879 of 318,885 target species-axes were resolved in the original V9 receipt. Of 326,805 All atomic rows, 2,532 signatures fail the allowed-state ontology; Direct + source has none. The frozen analysis is reproduced without silently modifying those rows. Focal classifiers exclude unrecognised values. The original prospective evidence grades and any rights restrictions are retained and no new permission is inferred.

GSHHG level-1 polygons exclude continental land and one continental split component. The 103 coordinate-preserving GBIF block downloads used 2-km query buffers with no year cutoff; final assignment used original polygons. The initial roster contains 1,039,757 distinct pairs and 115,328 names. Species-specific High and Medium evidence constitutes historical Direct; genus-by-trait inference supplies Low without family or global fallback. Reviewed source additions retain original states where disagreement remains unresolved. Recorded floras include native, introduced and unresolved-origin records.

The source-augmented V9 is an author-selected, retrospectively chosen checkpoint after several DB2 versions were examined. V10–V24 are retained in the legacy archive, with mixed and null findings. Later expansions changed some estimates, including attenuation of the northern bee-depth association. These are not independent samples or confirmatory replications, and V9 is not claimed to be the only admissible database. The prior mixed-version comparison is retained in the versioned analysis archive. The historical Actions replay of 57 focal aggregate inputs agreed with its local parent at tolerance 10⁻⁶; the full original V9 input tables were recovered and the local 56 H1, 16 H2, 12 H3b and 12 bee models rerun, plus the unchanged H3a gradient. H1 point estimates differed by at most 2.08 × 10⁻⁶; H2, H3b and H4 coefficients matched to floating-point precision. The new paired-depth comparison uses V9 source states, not later versions.

## S2. Reproductive assurance and individual floral traits

SC is compatibility, mating system is realised predominantly or obligately selfing versus outcrossing, and autonomous/delayed selfing is visitor-independent capacity versus absent. Binary trait definitions and denominators follow the frozen original configuration; intermediate depth and unclassifiable trait states are not in the shallow/open-versus-deep denominator. Seven traits × four regions per evidence scope are reproduced. Geographic strata are absolute latitude <23.4366° (tropics), 23.4366–66.5634° N (upper bound excluded), ≥66.5634° N, and ≤−23.4366° (southern extratropics). Models include log area and four climate PCs; all predictors are standardised within fit, minimum 50 islands, finite-cluster t inference. Supplementary figure S1 presents binned observations and predicted curves for selfing mating system and autonomous selfing.  Individual tests are nominal two-sided with cluster-t intervals; dependence among traits and geographic blocks is not equivalent to 28 independent trials. The All and Direct + source scopes share records.

### Table S1. Complete V9 traitwise estimates

| Scope | Region | Outcome | Islands | β | 95% CI | p |
| --- | --- | --- | --- | --- | --- | --- |
| All | N mid | self compatibility | 2084 | 0.05607 | 0.01435 to 0.09779 | 0.009034 |
| All | N high | self compatibility | 388 | 0.1363 | 0.03591 to 0.2366 | 0.008591 |
| All | Tropical | self compatibility | 1278 | 0.1222 | 0.03446 to 0.21 | 0.006777 |
| All | S extra | self compatibility | 261 | 0.1696 | 0.03371 to 0.3054 | 0.01573 |
| All | N mid | selfing mating system | 1956 | 0.04696 | 0.01816 to 0.07576 | 0.00171 |
| All | N high | selfing mating system | 352 | 0.06963 | 0.01708 to 0.1222 | 0.01028 |
| All | Tropical | selfing mating system | 916 | 0.3275 | 0.08638 to 0.5686 | 0.008274 |
| All | S extra | selfing mating system | 220 | 0.1266 | -0.005833 to 0.259 | 0.06042 |
| All | N mid | autonomous selfing | 1999 | -0.02533 | -0.09942 to 0.04877 | 0.4985 |
| All | N high | autonomous selfing | 343 | 0.04676 | -0.01161 to 0.1051 | 0.1143 |
| All | Tropical | autonomous selfing | 1264 | 0.1025 | 0.009516 to 0.1955 | 0.03105 |
| All | S extra | autonomous selfing | 252 | 0.1146 | -0.02275 to 0.252 | 0.09951 |
| All | N mid | plain colour | 2077 | 0.005251 | -0.03325 to 0.04375 | 0.7869 |
| All | N high | plain colour | 382 | 0.0345 | -0.015 to 0.08401 | 0.1685 |
| All | Tropical | plain colour | 1372 | 0.03409 | -0.0286 to 0.09679 | 0.2835 |
| All | S extra | plain colour | 266 | 0.07391 | 0.03737 to 0.1105 | 0.0002084 |
| All | N mid | generalized form | 1981 | 0.04623 | 0.01223 to 0.08023 | 0.008296 |
| All | N high | generalized form | 345 | 0.05747 | -0.003656 to 0.1186 | 0.06487 |
| All | Tropical | generalized form | 1165 | 0.1046 | 0.03574 to 0.1734 | 0.003249 |
| All | S extra | generalized form | 254 | 0.1151 | 0.02556 to 0.2046 | 0.01317 |
| All | N mid | actinomorphic symmetry | 2165 | -0.02269 | -0.05546 to 0.01008 | 0.1722 |
| All | N high | actinomorphic symmetry | 406 | 0.0725 | 0.0344 to 0.1106 | 0.0003283 |
| All | Tropical | actinomorphic symmetry | 1481 | 0.01773 | -0.04749 to 0.08295 | 0.5912 |
| All | S extra | actinomorphic symmetry | 300 | 0.03139 | -0.04415 to 0.1069 | 0.4059 |
| All | N mid | shallow open tube | 1808 | 0.02303 | -0.03599 to 0.08204 | 0.4398 |
| All | N high | shallow open tube | 206 | 0.3639 | 0.02416 to 0.7036 | 0.03632 |
| All | Tropical | shallow open tube | 1066 | 0.0128 | -0.09792 to 0.1235 | 0.8191 |
| All | S extra | shallow open tube | 208 | -0.2242 | -0.3438 to -0.1047 | 0.0005413 |
| Direct + source | N mid | self compatibility | 2042 | 0.03664 | -0.02261 to 0.09589 | 0.2223 |
| Direct + source | N high | self compatibility | 373 | 0.1306 | 0.02091 to 0.2403 | 0.02042 |
| Direct + source | Tropical | self compatibility | 1235 | 0.1132 | 0.04815 to 0.1782 | 0.0008033 |
| Direct + source | S extra | self compatibility | 253 | 0.1303 | 0.02665 to 0.234 | 0.01508 |
| Direct + source | N mid | selfing mating system | 1914 | 0.06628 | 0.02795 to 0.1046 | 0.0009176 |
| Direct + source | N high | selfing mating system | 342 | 0.08511 | 0.03092 to 0.1393 | 0.002626 |
| Direct + source | Tropical | selfing mating system | 702 | 0.107 | 0.01223 to 0.2017 | 0.02732 |
| Direct + source | S extra | selfing mating system | 209 | 0.01233 | -0.05625 to 0.08092 | 0.7177 |
| Direct + source | N mid | autonomous selfing | 1968 | 0.006291 | -0.04931 to 0.06189 | 0.8225 |
| Direct + source | N high | autonomous selfing | 329 | 0.1144 | 0.01923 to 0.2095 | 0.01932 |
| Direct + source | Tropical | autonomous selfing | 1210 | 0.1557 | 0.08248 to 0.229 | 5.286e-05 |
| Direct + source | S extra | autonomous selfing | 246 | 0.09368 | -0.03379 to 0.2212 | 0.1452 |
| Direct + source | N mid | plain colour | 2068 | 0.006333 | -0.03461 to 0.04727 | 0.7592 |
| Direct + source | N high | plain colour | 380 | 0.03132 | -0.01231 to 0.07494 | 0.1563 |
| Direct + source | Tropical | plain colour | 1359 | 0.03189 | -0.0337 to 0.09749 | 0.3374 |
| Direct + source | S extra | plain colour | 262 | 0.09352 | 0.0598 to 0.1272 | 1.803e-06 |
| Direct + source | N mid | generalized form | 1958 | 0.03977 | -0.009783 to 0.08933 | 0.1142 |
| Direct + source | N high | generalized form | 324 | 0.02204 | -0.03519 to 0.07927 | 0.444 |
| Direct + source | Tropical | generalized form | 1110 | 0.1676 | 0.08556 to 0.2497 | 9.925e-05 |
| Direct + source | S extra | generalized form | 241 | 0.1583 | 0.05827 to 0.2583 | 0.00277 |
| Direct + source | N mid | actinomorphic symmetry | 2160 | -0.02252 | -0.0534 to 0.008359 | 0.1507 |
| Direct + source | N high | actinomorphic symmetry | 405 | 0.06413 | 0.02455 to 0.1037 | 0.001931 |
| Direct + source | Tropical | actinomorphic symmetry | 1476 | 0.01029 | -0.05456 to 0.07514 | 0.7539 |
| Direct + source | S extra | actinomorphic symmetry | 300 | 0.03416 | -0.04023 to 0.1085 | 0.3589 |
| Direct + source | N mid | shallow open tube | 1804 | 0.02472 | -0.03441 to 0.08385 | 0.4081 |
| Direct + source | N high | shallow open tube | 201 | 0.3513 | 0.00896 to 0.6937 | 0.04453 |
| Direct + source | Tropical | shallow open tube | 1046 | -0.004091 | -0.1127 to 0.1046 | 0.9406 |
| Direct + source | S extra | shallow open tube | 196 | -0.1769 | -0.3304 to -0.0234 | 0.02514 |

## S3. Regional accessibility and morphological reassembly

Scores use the fixed three components and at least two informative states; mixed signatures spanning opposite states are excluded. Island scores are equal-species means, models use equal island weights and spatial-block sandwich errors. Supplementary figure S2 shows the full adjusted accessibility curves. Composite accessibility slopes are conditional on measured reproductive assurance, climate and area. Normal-reference p values match the V9 replay. The All northern-midlatitude p value lies near the conventional threshold; a finite-cluster t reference is slightly more conservative. Positive southern composite estimates coexist with an opposite binary-depth response. A difference in the p values of two regional slopes is not evidence that the slopes differ.

### Table S2. Adjusted and unadjusted accessibility

| Scope | Region | Adjusted | Islands | β | SE | p |
| --- | --- | --- | --- | --- | --- | --- |
| All | N mid | False | 1922 | 0.02339 | 0.01097 | 0.0329 |
| All | N mid | True | 1922 | 0.02164 | 0.011 | 0.04926 |
| All | N high | False | 324 | 0.1141 | 0.02933 | 9.971e-05 |
| All | N high | True | 324 | 0.1148 | 0.03039 | 0.0001584 |
| All | Tropical | False | 1044 | 0.0444 | 0.02059 | 0.03108 |
| All | Tropical | True | 1044 | 0.04934 | 0.02126 | 0.02029 |
| All | S extra | False | 229 | 0.05731 | 0.03986 | 0.1506 |
| All | S extra | True | 229 | 0.05205 | 0.04252 | 0.221 |
| Direct + source | N mid | False | 1899 | 0.02069 | 0.01018 | 0.04214 |
| Direct + source | N mid | True | 1899 | 0.01724 | 0.01039 | 0.09704 |
| Direct + source | N high | False | 305 | 0.1005 | 0.03008 | 0.0008317 |
| Direct + source | N high | True | 305 | 0.09996 | 0.03164 | 0.001583 |
| Direct + source | Tropical | False | 997 | 0.05247 | 0.02222 | 0.01819 |
| Direct + source | Tropical | True | 997 | 0.04998 | 0.02237 | 0.02545 |
| Direct + source | S extra | False | 217 | 0.1008 | 0.03524 | 0.004215 |
| Direct + source | S extra | True | 217 | 0.06805 | 0.0318 | 0.03234 |

### Table S3. Common-unit northern-minus-southern slopes

Original V9 aggregate contrasts; not refitted in this supplement. Regional coefficients and errors are divided by within-cohort distance standard deviations. Holm within four-comparison families.
| Scope | Endpoint | North | Difference | 95% CI | Holm p |
| --- | --- | --- | --- | --- | --- |
| all | shallow open tube | N mid | 0.09009 | 0.04035 to 0.1398 | 0.00232 |
| all | shallow open tube | N high | 0.229 | 0.08385 to 0.3741 | 0.007603 |
| all | adjusted accessibility | N mid | -0.008755 | -0.04083 to 0.02332 | 0.5853 |
| all | adjusted accessibility | N high | 0.02685 | -0.01161 to 0.06531 | 0.3372 |
| direct | shallow open tube | N mid | 0.07312 | 0.01356 to 0.1327 | 0.0512 |
| direct | shallow open tube | N high | 0.2069 | 0.05672 to 0.3572 | 0.03116 |
| direct | adjusted accessibility | N mid | -0.01608 | -0.04038 to 0.008218 | 0.3796 |
| direct | adjusted accessibility | N high | 0.01571 | -0.01761 to 0.04903 | 0.3796 |

### Table S4. Within-island depth-conditioned radial symmetry

The tropical Direct + source analysis contains 1,387 paired trait species. Single-state radial or bilateral symmetry, shallow/open or deep tube; ≥5 species per class and ≥10 paired species. Minimum 50 islands and ten blocks; intermediate tube depths excluded. The paired fraction of flora is included in the model alongside log carrier number, geographical and climate covariates. A paired marginal contrast (radial prevalence minus shallow/open prevalence) provides the second endpoint for the eight-slot Holm family. The eight-slot Holm family assigns p = 1 to unestimable slots. Insufficient support is not a biological null. Points in figure 4 are binned observations; adjusted comparisons are whole-flora estimates, not carrier-specific reproduction.
| Scope | Region | Islands | Deep β | Shallow β | Difference | 95% CI | Holm p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All | N mid | 812 | 0.00583 | -0.003093 | 0.008924 | -0.005357 to 0.0232 | 1 |
| All | N high | 12 | — | — | — | — | — |
| All | Tropical | 363 | 0.0243 | -0.009721 | 0.03402 | 0.02478 to 0.04327 | 2.014e-09 |
| All | S extra | 53 | 0.004365 | -0.007108 | 0.01147 | -0.00718 to 0.03013 | 1 |
| Direct + source | N mid | 802 | 0.005101 | -0.002861 | 0.007962 | -0.006833 to 0.02276 | 1 |
| Direct + source | N high | 12 | — | — | — | — | — |
| Direct + source | Tropical | 342 | 0.02539 | -0.008487 | 0.03387 | 0.02449 to 0.04326 | 3.657e-09 |
| Direct + source | S extra | 52 | 0.00851 | -0.007889 | 0.0164 | -0.005168 to 0.03797 | 0.642 |

### Table S5. Tropical paired slopes before/after reproductive adjustment

Each row uses identical islands before and after adjustment; minimum ten informative reproductive species. The 95% intervals and p values are spatial-cluster t references. The three adjustments are overlapping diagnostic fits, not independent replication.
| Scope | Adjustment | Islands | Before β | After β | After 95% CI | After p |
| --- | --- | --- | --- | --- | --- | --- |
| All | min2 | 357 | 0.03414 | 0.02926 | 0.01978 to 0.03874 | 3.757e-08 |
| All | SC | 363 | 0.03402 | 0.03042 | 0.02164 to 0.03921 | 1.593e-09 |
| All | autonomy | 363 | 0.03402 | 0.02896 | 0.01922 to 0.0387 | 9.527e-08 |
| Direct + source | min2 | 321 | 0.03414 | 0.02881 | 0.02053 to 0.0371 | 1.477e-09 |
| Direct + source | SC | 341 | 0.03345 | 0.0295 | 0.02076 to 0.03825 | 3.369e-09 |
| Direct + source | autonomy | 340 | 0.03392 | 0.02919 | 0.01971 to 0.03868 | 4.002e-08 |

### Table S6. Regional white-flower composition

The frozen V9 colour states were joined once per species to the original 4,379-island roster. The denominator consists of island–species records with colour signatures made up solely of recognised named states: white, yellow/orange, green/brown inconspicuous, red/pink, and blue/purple. Unresolved or non-specific multicolour signatures are excluded; combinations of recognised states are retained. White-only means the exact single recorded state white, whereas white-containing includes any eligible signature containing white. Both endpoints are proportions of classifiable species within an island and then equally weighted across islands in each original geographic stratum. No covariate adjustment, floral abundance weighting, causal inference or ancestral-state reconstruction is involved. Primary eligibility is at least 10 classifiable species per island. White-only rankings are unchanged with minimum five or twenty species in both scopes; white-containing prevalence is highest in the tropics at each threshold. All thresholds, denominators and original hashes are in results/white_colour_v9.json; the reconstruction script is summarize_v9_white.py. This is not the plain-colour trait used in table S1 and does not indicate pollinator identity. For context, the montane New Zealand survey (main reference 30) recorded visits from multiple insect orders to 75 of 82 well-sampled plant species; flies accounted for approximately 71% of recorded individuals. Colour-dependent visitation in main reference 31 is context-specific. These regional examples do not identify a global fly effect.

| Scope | Region | Islands | Classifiable pairs | White-only (%) | White-containing (%) |
| --- | --- | --- | --- | --- | --- |
| All | N mid | 1735 | 525919 | 14.07 | 47.28 |
| All | N high | 263 | 34416 | 17 | 49.36 |
| All | Tropical | 945 | 232666 | 23.89 | 58.98 |
| All | S extra | 186 | 46809 | 25.51 | 49.04 |
| Direct + source | N mid | 1717 | 479375 | 14.96 | 46.85 |
| Direct + source | N high | 256 | 31139 | 18.53 | 49.68 |
| Direct + source | Tropical | 903 | 169714 | 26.56 | 55.49 |
| Direct + source | S extra | 173 | 40047 | 29.35 | 48.13 |

## S4. Experimental pollen limitation

GloPL distance association β = 0.09191, SE = 0.03806, normal-reference p = 0.01575 (1,408 measurement cells; 1,248 sites; 919 publications). Scores are matched by exact normalised accepted names and converted to 0–1. Distinct eligible samples are used for the two trait axes. Publication total weight equals one within each model; effect type and measurement conditions are considered. Supplemental-only and no-zero-constant sensitivities follow the V9 replay.

### Table S7. Score–pollen limitation associations
| Scope | Score | Subset | Species | Cells | β | SE | p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All | reproductive | primary | 490 | 776 | -0.3148 | 0.0975 | 0.001246 |
| All | reproductive | supplemental only | 303 | 523 | -0.1082 | 0.09048 | 0.2319 |
| All | reproductive | no zero constant | 486 | 762 | -0.3171 | 0.09815 | 0.001237 |
| All | accessibility | primary | 178 | 304 | -0.3851 | 0.1237 | 0.001849 |
| All | accessibility | supplemental only | 123 | 230 | -0.4163 | 0.1316 | 0.001555 |
| All | accessibility | no zero constant | 174 | 297 | -0.3933 | 0.1237 | 0.001474 |
| Direct + source | reproductive | primary | 488 | 774 | -0.3148 | 0.09749 | 0.00124 |
| Direct + source | reproductive | supplemental only | 301 | 521 | -0.1085 | 0.09046 | 0.2305 |
| Direct + source | reproductive | no zero constant | 484 | 760 | -0.3171 | 0.09814 | 0.001231 |
| Direct + source | accessibility | primary | 175 | 300 | -0.3826 | 0.1247 | 0.002154 |
| Direct + source | accessibility | supplemental only | 121 | 227 | -0.4105 | 0.1332 | 0.002058 |
| Direct + source | accessibility | no zero constant | 172 | 294 | -0.3907 | 0.1245 | 0.001694 |

## S5. Native bee richness and flower depth

Published bee polygons were matched to 225 units with mutual overlap ≥0.90. At least ten classifiable species per relevant trait were required; bee models use spatial-block CR1 finite-cluster t inference. Geometry-matched bee richness is an animal-community correlate, not a measure of effective pollen delivery or of the loss of a functional guild. The matched model includes log isolation, area, four climate PCs and the original effort covariate. SC-adjusted models use the same eligible cohort as the common-cohort unadjusted model. In the northern Direct + source analysis, the conditional slope is negative; the corresponding All estimate is weaker and tropical estimates are not clear. In the archived post-V9 comparison, adding structural-absence records weakened the bee-depth slope on a common island cohort; this is material version dependence rather than unnoticed independent replication.

### Table S8. Bee-richness associations with shallow/open prevalence
| Scope | Region | SC | Common | Islands | β | 95% CI | p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All | N mid | False | False | 90 | -0.0298 | -0.0607 to 0.001098 | 0.05806 |
| All | N mid | False | True | 90 | -0.0298 | -0.0607 to 0.001098 | 0.05806 |
| All | N mid | True | True | 90 | -0.02787 | -0.05985 to 0.004102 | 0.0847 |
| All | Tropical | False | False | 115 | -0.03337 | -0.09514 to 0.02839 | 0.2821 |
| All | Tropical | False | True | 115 | -0.03337 | -0.09514 to 0.02839 | 0.2821 |
| All | Tropical | True | True | 115 | -0.02313 | -0.08037 to 0.0341 | 0.4197 |
| Direct + source | N mid | False | False | 89 | -0.04649 | -0.07272 to -0.02025 | 0.001211 |
| Direct + source | N mid | False | True | 89 | -0.04649 | -0.07272 to -0.02025 | 0.001211 |
| Direct + source | N mid | True | True | 89 | -0.04548 | -0.07587 to -0.01508 | 0.004957 |
| Direct + source | Tropical | False | False | 115 | -0.01919 | -0.07984 to 0.04147 | 0.527 |
| Direct + source | Tropical | False | True | 115 | -0.01919 | -0.07984 to 0.04147 | 0.527 |
| Direct + source | Tropical | True | True | 115 | -0.005521 | -0.06134 to 0.0503 | 0.8429 |

## S6. Figure data and reproducibility

The source-to-figure pipeline re-joins the V9 owner state tables and fixed roster, with island-level counts and score tables retained in owner custody. Only aggregate values, curves and bins (at least ten observations per bin) are deposited here. Geographic grid counts contain no trait states. Models are displayed at mean standardised covariates or as marginal predictions over the observed covariate distribution, with pointwise intervals on explicit coefficient panels. The main figures do not use the former DB1 point estimates. The original native-compatible and grade-specific specialised sensitivities from DB1 have not been represented as V9 replications; they remain in the historical SI and may be used only with their version disclosed.

The frozen-source and reconstruction manifest, original input references and rendering scripts are provided in the repository. The private owner ledger and island-level trait data are not automatically redistributed; review-access arrangements remain to be verified. 

### Supplementary figures

### Figure S1. Breeding-system response curves

Equal-island binned observations and beta-binomial predictions for selfing mating system and autonomous selfing in All evidence. Self-compatibility curves are in main figure 2.

### Figure S2. Full adjusted accessibility response curves

All conditional nuisance-adjusted bin means and marginal model lines for each region; slopes for both evidence scopes with pointwise normal-reference 95% intervals. Each curve uses its own axis range; use the slope panel for effect-size comparison.

