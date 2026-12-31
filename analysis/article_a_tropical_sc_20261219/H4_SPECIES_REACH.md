# H4 — Does plant-specific loss of potential pollinator reach predict recorded island occurrence?

## Finding (20 December 2026)

A stricter, species-specific test did not identify a robust occurrence effect or a stronger complete-loss effect. This is a new estimand, not a repetition of shallow-share models: compare records of the **same plant species** among islands within a spatial block and compare different plants on the same island, restricting to independent native candidate source pools. The exposure is evaluated at each plant's own literature-extracted depth rather than a common reference distribution. Neither non-records nor modeled reach probabilities verify ecological absence.

| Model | Islands / plants / variable candidate cells | Loss | Complete loss | Loss − complete | p (difference) |
|---|---|---:|---:|---:|---:|
| Species × spatial block + island FE (primary) | 268 / 1076 / 39052 | −0.766 | −0.258 | −0.508 [−3.803,2.786] | .753 |
| Species + island FE | 276 / 1115 / 61555 | −0.598 | −0.430 | −0.167 | .931 |
| Only native or WCVP region-compatible recorded occurrences | 268 / 969 / 28252 | −1.051 | −0.243 | −0.808 | .673 |
| Include source-unsupported depths | 268 / 1077 / 39075 | −0.803 | −0.224 | −0.579 | .723 |
| Depth ≥10 mm | 268 / 455 / 17754 | −0.425 | −0.258 | −0.167 | .961 |
| Depth ≥20 mm | 268 / 146 / 4497 | −2.800 | −0.704 | −2.096 | .723 |
| Half encounter rate | 268 / 1076 / 39052 | −0.735 | −0.281 | −0.453 | .813 |
| Double encounter rate | 268 / 1076 / 39052 | −0.395 | −0.263 | −0.132 | .924 |

Units are percentage points of **recorded occurrence** per between-cell SD of each exposure's across-draw mean. Primary loss interval [−3.622,2.090] (p=.586), zero interval [−1.338,.823] (p=.628). For the ≥20 mm subset the loss interval is [−12.299,6.699]; zero interval [−4.704,3.296]. All signs are negative across these nested models, consistent with the ecological prediction that diminished suitable visitation could reduce representation, but the estimates do not establish that effect. The loss estimates are numerically more negative than complete loss, not robustly different. Only 223 of 39,052 primary candidate cells have mean complete-loss probability >.5 (all depth ≥20 mm); this is not 223 independent islands. Partial correlation .228 (primary), .544 (≥20 mm). Low variance and broad confidence intervals prevent an equivalence interpretation. The earlier calibrated dependence-specific lead was on a different modifier/outcome and cannot be claimed confirmed or refuted by this analysis.

## Panel and estimand

Reuse the frozen 276 northern islands, 34 blocks, 500 paired source/occupancy/mouthpart draws, three-family focal scope (Apidae, Syrphidae, feeding Sphingidae) and regional WCVP mainland plant candidate pools described in DETECTION.md, REDUNDANCY.md and MAINLAND_INTERACTION.md. Literature-extracted corolla depth midpoint (ordered min/max in cm, exact taxon, 1–100 mm) from the previous pinned NHM source; not individually verified field measures or nectar height. Require direct ledger tube class and WP placement; resolve exact accepted names through previous WCVP map, excluding ambiguous duplicate mappings. Include species known in the global recorded island dataset, not an exhaustive source-only flora. Initial 65,508 source-eligible candidate cells, 1,605 species; 20,846 non-introduced recorded cells (3,190 native, 10,137 regional compatible, 7,519 unresolved). Exclude cells with recorded introduced status. The strict sensitivity also **drops** unresolved recorded cells; it does not reclassify them as non-records. A cell with no plant record is a non-record, not verified non-occurrence, failed colonization or extinction. Regional source distributions are broad candidate pools, not island-specific mainland censuses.

For individual plant depth d (rounded to integer mm), L=log2(1+M(d))−log2(1+E(d)), Z=probability no candidate visitor can reach d, with M the recorded mainland richness and E the detection-adjusted expected island richness. Main source support requires M(d)>0 in at least 95% of all 500 draws, fixed independently of the response (65,416 cells before variation). Restrict comparisons to groups with both a positive and negative record (species × spatial block, or species for global model), removing island singletons iteratively; 268 islands/26 blocks have such within-region variation. This conditioning defines the estimand among variable groups and is not an unconditional distribution model. 276 islands/34 blocks are retained in species-only FE. The sensitivity allowing all source depths fixes the roster without the support threshold. Higher encounter rate reduces inferred nondetection; multiplier .5 or 2 follows previous detection_panel.py (fitted occupancy component retained).

Use Frisch–Waugh–Lovell to remove plant-by-block and island intercepts exactly: within-group demean, solve residualized island dummy normal equations by Moore–Penrose inverse, then demean again. Species effects absorb fixed species-level traits and phylogenetic differences; plant depth × climate/area/isolation/records/richness/family share/diversity/coverage (linear and squared standardized log depth) captures depth-specific geographic gradients. Include plant's source-region area fraction and draw-specific log2(1+M(d)) as nuisance controls. None of these correct plant detection conditional on flower depth or prove true service. Model linear probability (100 × observed indicator) as local average percentage-point contrast; no prediction of individual probabilities is claimed. Source alignment and regional blocks address geographic clustering, but source-window overlap across blocks is not modeled separately here. Reuse existing clade-20 grouping for cross-species score dependence, not a random trait permutation; no clade-exchangeability claim.

Pool 500 within-draw cluster sandwich covariance plus between-draw covariance. Primary covariance uses sum of clade and spatial-block CR1 score meats (conservative overlapping-intersection double-counting; CR1 finite cluster counts, no full FE parameter count correction), t reference min(clade,block)−1. Inclusion–exclusion two-way cluster covariance as sensitivity; some individual-draw matrices are non-PSD (reported, no clipping); pooled matrices positive for all eight configurations. Same conclusions. Direct loss-minus-zero contrast uses joint covariance, not difference of p-values. Exposure SDs calculated over the rows of each support panel, so subset slopes not formal between-depth effect differences. The sensitivity panels overlap. No adjustment across exploratory comparisons, no inferred threshold.

## Replay and access

Run from the analysis directory with previously authorized private inputs:
```
OPENBLAS_NUM_THREADS=1 python h4_species_panel.py
OPENBLAS_NUM_THREADS=1 python h4_species_fit.py
OPENBLAS_NUM_THREADS=1 python h4_species_replay.py
```
Private files and candidate island/species roster remain excluded from version control. The Actions replay solves the two FWL coefficients from anonymous within-draw crossproducts, pools uncertainty and verifies support; it does not rerun the private-data FE residualization. All 4,000 fits (8×500) are estimable. No plant species names, coordinates or raw protected data in the released sufficient statistics. The legacy mouthpart/occupancy and source pools retain all limitations in the linked methods.
