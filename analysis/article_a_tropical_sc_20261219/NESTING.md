# Are island visitor lists subsets of mainland lists?

## Conclusion

Strict containment fails for the three recorded families. In the 500 km primary panel, 32 of 50 islands had every species recorded on the candidate mainland. Among 3,585 island-by-species occurrences, 261 were recorded only on the island in that pair, including 254 with unknown length. The name and historical-key comparisons each counted 261. Of 49 islands with species recorded in at least two years, nine retained island-only names under this repeat filter (117 of 2,118 incidences). Missing mainland records do not prove endemism or absence.

| Mainland radius and island selection | Strict subsets including ties | Mean fraction shared before matching | Mean fraction shared after matching | Matched turnover | Matched nestedness component |
|---|---:|---:|---:|---:|---:|
|500 km original rich sources|32/50|.954|.600|.399|.121|
|500 km expanded|79/104|.973|.532|.463|.107|
|500 km no trait selection|211/276|.953|.456|.539|.080|
|1000 km original rich sources|39/50|.975|.592|.406|.131|
|1000 km expanded|90/106|.987|.522|.473|.110|
|1000 km no trait selection|231/284|.961|.441|.555|.086|

The 183 previously reported shared long incidences represent nine long species on 49 islands. One of the 50 had no recorded long species and is excluded from the fraction for long species. The full panel had 556 species, including 52 with usable lengths. Known species occurred on 20.56 islands on average versus 4.99 for the remainder. Of 1,069 known incidences, seven were island-only (0.65%), versus 254 of 2,516 unknown (10.10%). By family the island-only counts were 203 hoverflies, 55 apid bees and three hawkmoths.

## What the corrections change

1. Raw mean Simpson turnover was .046 and the nestedness component .692. With equal record counts the means were .399 and .121. The paired difference (nestedness minus turnover) was −.278, spatial block 95% interval [−.379, −.177]. It stayed negative on dropping each block. The islands still had fewer species in 94.5% of paired draws. The source-overlap sensitivity gave approximate P=.000016 for the component difference.
2. Sampling alone can produce substantial apparent turnover. Under a common pooled frequency distribution, expected matched containment was .588, close to .600 observed. Observed minus reference ranged from −.015 to +.022 on deleting one spatial block. Thus the component comparison cannot establish biological replacement.
3. Under within-family random assignment of length coverage, mean island-only fraction was 5.50% (observed 0.65%, lower-tail P=.0001). Matching island occupancy and record frequency gave 0.70% (P=.4205). With effort matching as well, observed 17.48% versus 17.49% (P=.4918). Only 32 of 52 covered species could exchange with uncovered ones in these strata. For the long subset six of nine could move, raw frequency-matched P=.3942. The evidence is consistent with coverage concentrated among commonly recorded species. The tests do not recover missing lengths.

## Design and limitations

Use [SUPPLY.md](SUPPLY.md) and [TURNOVER.md](TURNOVER.md) windows and rosters, 2010–2021 present records with reported uncertainty up to 1 km, identified binomials with keys, across Apidae, Syrphidae and Sphingidae. This scope excludes other visitor guilds. Retain names without measurements. Require unambiguous within-side keys for trait assignment. The no-trait-selection sensitivity uses northern midlatitude islands with records from each family on both sides, irrespective of scored richness or mainland long species. This retained 276 of 284 at 500 km and 284 at 1000 km. Samples overlap. Unknown includes ambiguous trait assignments.

For each pair and family draw the smaller record total independently without replacement from each side. For island richness I, mainland richness M and shared count S, containment is S/I, Simpson turnover is 1−S/min(I,M) and the nestedness component is Sørensen dissimilarity 1−2S/(I+M) minus turnover. Average 999 realized draws per island then weight islands equally. Spatial intervals use block sums of centered island differences with G/(G−1) and t with G−1 degrees of freedom. The secondary kernel uses HC3 intercept scores, equal weights for blocks and overlapping source circles from BEND.md and the same t reference. Draws are not independent islands. These are pairwise metrics, not a matrix-wide ordering test.

The analytic table uses ratios of expected counts. For each species the inclusion probability is one minus the hypergeometric zero probability. Expected sharing sums the products. Under random allocation of two disjoint samples of size m from pooled family records, expected island-only contribution is the probability of absence in m minus that in 2m. Trait subsets are evaluated after matching all records. Raw fractions exclude islands lacking the subset. The 9,999 one-sided mask permutations use a common species label across islands and pool incidences, preserving counts by family alone or also by floor log2 of occupied islands and floor log2 of records per occupied island. No mainland occurrence is used to form strata. All tests are exploratory. Frequency can reflect ecology and observation. Matched counts cannot equalize spatial coverage, taxonomic error or detection.

## Replay

After the SUPPLY.md private input preparation, including source_panel.py, run in this directory. Keep all private tables local.

    python nest_panel.py /path/to/unpacked/archive
    python nest_fit.py
    python nest_draws.py
    python check_nest.py

CI checks aggregates only. See [raw and analytic summaries](nest_results.csv), [paired draws](nest_draws.csv) and [mask tests](nest_masks.csv).
