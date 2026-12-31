# Do losses of long-reaching visitors predict excess shallow flowers?

The two joint models give little evidence of an association. In 50 northern islands, missing long species often coexisted with at least one visitor meeting the same estimated reach threshold. These are comparisons of potential reach from records, not temporal loss or measured pollen delivery.

| 500 km mainland tail | Fraction of source tail species missing | All source tail names missing | No species reaches cutoff | Joint P |
|---|---:|---:|---:|---:|
| Top 5% | .399 | .100 | .033 | .972 |
| Top 10% | .419 | .037 | .012 | .971 |

Fractions average over islands and 500 draws. At 20 mm, backup richness averaged 5.57 mainland and 4.37 island, with lower mean backup counts on 36 islands. Conditional on backups, a 10 percentage point increase in the missing fraction predicted −0.015 percentage points of excess shallow share (95% interval −0.646 to 0.616) for the 5% tail and −0.066 (−0.861 to 0.728) for the 10% tail. Per additional backup lost the estimates were +0.159 (−1.299 to 1.617) and +0.138 (−1.289 to 1.564). Neither result rules out meaningful effects.

## Design

Use the same three families, 50 islands, 14 spatial blocks, 713 plants, species-shared length imputations and within-family record matching as [FD504.md](FD504.md). Limitations there apply, especially poor genus transfer for bees and hawkmoths. For each draw take the longest ceil(p × mainland richness) species, including cutoff ties. Use separate models for the nested 5% and 10% sets. The first predictor is the fraction of these mainland species missing from the paired island list. The second is signed mainland minus island backup richness, max(number reaching the cutoff − 1, 0) on each side. Use 20 mm as a working scenario and 10 and 30 mm as sensitivities. Plant depth is categorical. Neither individual nectar depths nor actual floral access are known.

Regress WP-centered shallow percentage on both predictors, mainland log tail cutoff and backup count, both log retained richnesses and FD504 controls. The main table uses a full unit of missing fraction. Pool mean coefficients, within-draw HC3 covariance with an equal mixture of block membership and source-window overlap, and 1.002 times between-draw covariance. Approximate t tests use 13 df and the joint Wald statistic divided by two uses F(2,13). Also compare each pooled slope to 9,999 paired WP within-clade label permutations. Exploratory, unadjusted tests. No draw is an additional island.

[Full results](upper_results.csv) cover both radii and 64 specifications. Quantile uses a one-unit log2 decrease of the 95th or 90th percentile. Replacement credits any island species above or at the source cutoff. Count includes the first reaching species. Positive truncates only backup gains. Range_control adds mean pairwise log-length distance and its decline. Across specifications joint P was at least .788. Including all moths at 1,000 km gave one nominal 10% tail plant P=.0152 with pooled P=.530. Omitting moths left 249 and 271 estimable draws at 500 and 1,000 km after rank or leverage exclusions. All primary draws were estimable.

[Complete loss](upper_zero.csv) separates disappearance of all tail names from no taxon meeting that cutoff. The latter had at least five positive islands in only 8/500 and 0/500 draws at 500 km. Do not infer a binary threshold response. As a diagnostic, regress on the island-specific draw probability and mean backup decline with averaged controls. The conditional test per 0.1 probability increase does not propagate between-draw slope variance.

## Execution boundary

After FD504 inputs, run python upper_panel.py then OPENBLAS_NUM_THREADS=1 python upper_fit.py /path/to/archive and likewise upper_zero.py. Keep all private inputs and intermediate draws local. GitHub Actions runs check_upper.py, solving both residualized normal equations for each of 500 draws from upper_sums files, rebuilding sandwich covariance and pooled intervals, recomputing P values from upper_null slopes and checking the sensitivity and complete-loss tables. It does not regenerate protected records, length imputations or plant labels. Upper_sums stores the symmetric residual predictor Gram matrix, two response cross-products and symmetric score covariance in that order. The [first replay](https://github.com/zuizui0223/island/actions/runs/50591418190) covers the primary models.
