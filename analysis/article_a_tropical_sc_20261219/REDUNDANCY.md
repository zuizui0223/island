# Detection-adjusted functional redundancy versus complete loss on the same 276 northern islands

## Paired comparison

Neither hypothesized positive association is supported. In the primary direct-class response, jointly estimated slopes per one between-island SD are -0.199 percentage points for continuous loss (95% interval -1.145 to +0.747; P=.671) and -0.114 for probability of complete loss (-0.955 to +0.726; P=.784). The direct standardized slope difference is -0.085 (-1.753 to +1.584; P=.918). Using only plants with numerical flower depths gives +0.053 and -0.470, respectively (difference +0.523, P=.572). No positive coefficient or standardized slope difference was nominally significant under either test across the 16 configurations. The primary residualized predictor correlation averaged .689 (VIF 1.93); source-supported reference depth coverage averaged 98.2%, but fell to 12.5% for the sparsest island/draw. Only seven islands had mean conditional complete-loss probability above .5. These are not tests of equivalence; the uncertainty remains substantial.

Spatial leave-one-block-out prediction does not favor the continuous-loss model. For the direct-class response, base / continuous / complete / joint RMSE are 3.5683 / 3.5770 / 3.5721 / 3.5923 percentage points. For the numeric-only response they are 4.0221 / 4.0491 / 3.9844 / 4.0097. The slight improvement for complete loss in the latter has a negative slope, opposite to the anticipated enrichment. Do not claim that a significant negative permutation test in isolation establishes the mechanism.

## Fixed roster and definition

Use exactly the 276 islands, 34 spatial blocks, candidate pollinator pools, 2010-2021 annual detection histories and 500 shared parameter and mouthpart-length draws of DETECTION.md. For each draw, island and integer flower depth d, let M(d) count reaching species recorded in the 500 km mainland source window, and E(d) be the sum of posterior occupancy probabilities over all reaching candidate species (including island-only records). A recorded island species has probability one. The zero probability Z(d) is the product of absence probabilities under conditional independence, verified numerically identical to the earlier detection analysis. M is observed source richness, not a detection-corrected mainland estimate. E is expected reaching species richness, not effective pollen transfer.

Primary continuous loss is log2(1+M(d)) - log2(1+E(d)); gains remain negative. This measures a continuous relative deficit in potential redundancy including the contribution of zero counts. It is the log of the expected count, not the expected log count. Complete loss is Z(d). Adding Z to the continuous model tests a separate association with total failure at equal continuous deficit, not a literal discontinuity in observed pollen delivery.

Average both exposures over the same fixed 392-species distribution of numerical depths among direct deep-class plants, conditional on M(d)>0 for each island/draw. This compares loss only where a source function could be recorded. Include the fraction of reference depths supported by the source and the weighted mean log2(1+M) as nuisance controls; test all depths without this restriction as sensitivity. No island is omitted. This does not use realized island flower depths to construct its predictor, avoiding response leakage. The reference and outcomes are as in DETECTION.md (1,685 plant species in the direct-class response, 1,546 in the numerical-only response with shallow <10 mm). These are species-specific literature-extracted trait values, not verified individual field measurements across all species. The independent 26-species alpine dataset (11 >=10 mm) provides a narrower reference sensitivity, with only six measured plant species occurring in the island dataset.

## Inference

Keep the prior plant WP depth-20 clade expectation and 9,999 coherent within-clade permutations over plant labels, with depth-10 and depth-40 sensitivity. Use the same climate, geography, richness, effort, coverage, family shares and functional diversity controls as DETECTION.md; additionally control numerical source capacity and supported depth fraction. For each predictor divide all draws by the common SD of its across-draw island mean, without per-draw rescaling. This puts standardized slope contrasts on a common scale but not a common biological unit. Fit base, continuous only, complete only and joint OLS models on the same island outcomes, and test the joint loss-minus-zero slope. Use the same equal mixture of spatial-block membership and mainland window overlap kernel for HC3 covariance. Pool both within-draw and between-draw covariance (500 draws), t(33) intervals and approximate joint F test. The WP test uses the common average linear coefficient weights and 9,999 shared null outcomes. These are exploratory sensitivity tests with no familywise correction.

For all four models and each draw, leave out a whole spatial block, refit on the remaining blocks and predict held-out excess. Report square root of the average squared predictive error over all draws and islands (not the RMSE of a draw-averaged prediction). This is conditional prediction given a fixed global phylogenetic reference; source windows can overlap across blocks, so it is not wholly independent geographic validation. Report the paired block win count, not an iid significance test. Inspect correlation and VIF to assess distinguishability.

## Reproduction

From the authorized local archive and the DETECTION.md intermediates, run:

    OPENBLAS_NUM_THREADS=1 python redundancy_panel.py
    OPENBLAS_NUM_THREADS=1 python redundancy_fit.py /path/to/expanded/archive
    python redundancy_replay.py

CI refits all 16 comparisons from anonymous FWL crossproducts and reconstructs covariance pooling, the direct standardized contrast, and spatial held-out RMSE from block-level squared-error aggregates. The raw detection histories, occupancy model, coefficient covariance estimation, blockwise fits and plant permutations are computed locally. No raw locations, plant incidence matrices or occurrence data are uploaded. See redundancy_support.csv, redundancy_results.csv and redundancy_cv.csv.

Detection-model probabilities are not direct observations of true absence: opportunistic records, closure, candidate-pool limitations, unmodeled occupancy dependence and limited visitor families remain. None of these associations is a causal test of floral evolution.
