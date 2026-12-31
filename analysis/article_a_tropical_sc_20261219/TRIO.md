# Island flower depth and recorded long-tongued visitors in three families

## Decision

No robust general association. The three-family richness and diversity controls cover Apidae, Syrphidae and Sphingidae only. These are taxonomic proxies for functional groups. Occurrences cannot establish visitation, effectiveness or true absence. The global search yielded 133 northern midlatitude, three tropical and one southern extratropical islands in the focal analysis. No southern generalization is warranted.

## Estimates

Direct shallow versus intermediate/deep, excluding open or ambiguous flowers and documented introductions. A positive excess means a greater shallow fraction than expected from the within-clade null towards fewer long-tongued species. Slopes are percentage points per panel SD unless binary. The 137 islands span 27 blocks and 1,715 scored plants. Median recorded richness is 30 and median number matched is 12. Median coverage is 40.7%.

| Panel | Islands | Excess | Plant permutation P | Spatial P |
|---|---:|---:|---:|---:|
| At least one matched species per group and five total |137|+0.091|.7224|.7586|
| Same islands, no long species recorded vs any |137 (5 without)|−0.530|.6453|.5508|
| Also adjust for group proportions |137|+0.164|.5280|.4816|
| Exclude Apis mellifera and reselect |107|+0.288|.2631|.3239|
| At least two matched species per group |56|+0.726|.0272|.1602|
| Same 56, also adjust group proportions |56|+0.506|.1423|.3182|
| Same 56, continuous within-group ranks |56|+0.155|.6317|.7558|

The 56 islands are all northern midlatitude (17 blocks, 758 plant species). The joint interaction of scarcity with meeting the two-per-group cutoff in the 137 islands was +0.860 (permutation P=.1241, spatial P=.2286). The narrower result is sensitive to group composition and threshold. Separate same-island slopes were +0.651 for hawkmoths, +0.331 for hoverflies and −0.337 for apid bees (permutation P=.0223, .2741, .4065). The smallest P becomes .0669 under Holm for these three only. These are separate models, not independent causal effects. All CSV P values are nominal across overlapping exploratory tests.

## Design

Filter 2010–2021 PRESENT points by local original boundaries and reported uncertainty ≤1 km. Inclusive also permits missing uncertainty. Retain binomial names with species keys. Match exact names, excluding multi-key names from trait assignment. Use species once per island and group. Long means at or above the source-table upper quartile within each group (11.9, 5.525 and 44.925 mm in Apidae, Syrphidae and Sphingidae). The index averages the three below-threshold proportions equally. Missing lengths are excluded from this calculation. The thresholds are relative to source coverage, not a mechanical cutoff. Rank uses the fraction of reference species longer than each matched visitor. Under10 and under20 apply common mm thresholds. Pooled weights each matched species equally. The label wild only excludes A. mellifera.

Equal island weights, controlling log1p total distinct recorded species across the three groups, Simpson diversity (one minus sum of squared group species shares), log1p records, measured fraction, geographic regime, four climate PCs, log area, continental isolation, log1p eligible plant count and plant coverage gap. Richness and diversity include unmatched species. Composition adds two independent shares. See LONG.md for the plant null (9,999 coherent permutations, WP depth 20) and separate spatial CR1 test. No visitor phylogeny adjustment. Minimum 50 islands, ten blocks and five per binary category. The five-species minimum here spans three families, unlike MOTH.md.

## Data and replay

Use MOTH.md setup and private_moth.csv. Save the two global archives locally as fly.zip ([GBIF](https://doi.org/10.15468/dl.2x6ayb), key 0422391-210914110416597) and apidae.zip ([GBIF](https://doi.org/10.15468/dl.z2nrfn), key 0044394-260226173443078). Download via https://api.gbif.org/v1/occurrence/download/request/KEY.zip replacing KEY. The fly archive contains 1,816,834 data lines verified by line count versus 1,817,907 in metadata. The bee archive contains 8,062,586. Different archive dates imply unequal reporting lags. No island shapes are uploaded.

Use [tropical measurements](https://raw.githubusercontent.com/kilian-fru/tropTongue-analysis/c256af02996c477ce37cdc7db021775115cd4851/03_final_data/mean_traits.csv) as bee.csv. Additional sources are [Goulson et al. Table 1](https://dspace.stir.ac.uk/bitstream/1893/835/1/Goulson%20et%20al-Biod%20Cons2.pdf), [Gilbert 1985 pp. 92, 96–97](https://ecology.nottingham.ac.uk/~plzfg/pdf%20files/1985%20Gilbert_ecomorphology.pdf) and [Apis mean of 14 specimens](https://doi.org/10.5061/dryad.nk98sf81g). For flies reconstruct geometric lengths as 10^(size + relative proboscis) from rounded log morphometrics. No intertegular distance predictions. Measurements differ by protocol and locality. Exact-name transfer misses synonyms and geographic variation.

Run with Python 3.11+, keeping private intermediates local.

    python trio_join.py /path/to/archive fly apidae
    python trio_panel.py
    OPENBLAS_NUM_THREADS=1 python trio_fit.py /path/to/archive
    python check_trio.py

The flow table precedes the all-three filter. Support includes skipped panels. CI checks aggregate consistency only.
