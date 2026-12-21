# Measured hawkmoth mouthparts and standardized non-detection

## What can be tested

Within the earlier southern sample with visitor controls, eight islands in four blocks have at least one measured species at reported uncertainty ≤1 km. Only one has two or more. Thus we cannot jointly identify the mouthpart contrast and adjust for whole-community richness and diversity. Keep the two diagnostics separate. No island is classified as biologically lacking pollinators.

## Measured hawkmoth diagnostic worldwide

Replay the historical public [GBIF download](https://doi.org/10.15468/dl.6a4pz9), Sphingidae only, 2010–2021 present records. Intersect coordinates locally with original GSHHG geometries. We found 73,310 points within 751 island boundaries before uncertainty screening. Use the 166 feeding species in the repository's research/hawkmoth_bridge/feeding_proboscis_cc0.csv ([source](https://doi.org/10.5061/dryad.m37pvmdg3)). Match exact scientific names with nonmissing historical keys and omit Isognathus rimosa because two keys share the name. This exploratory match lacks the original 151-species current-key validation. Use the table's upper quartile (44.925 mm) as a relative threshold. This is not a floral access cutoff. Count each measured species once per island. Unknown lengths never count as short.

With ≥5 measured species and known coordinate uncertainty ≤1 km, 50 islands in 28 spatial blocks contribute 1,868 directly scored plant species. Only three islands have no measured long species, precluding the binary fit. Per SD increase in fraction below threshold, the shallow-flower share slope is +0.48 percentage points versus −0.30 expected, excess +0.78 (phylogenetic P=.1050, spatial P=.2710). Deleting one block at a time gives +0.11 to +1.13. At ≥2 species (exploratory support diagnostic) 56 of 197 islands have no long record, excess +0.65 (P=.3531). Single-species and two-species panels are detection-sensitive diagnostics outside the prior five-species criterion.

Adjust for region intercepts, records and distinct species of hawkmoths, measured fraction, log area, four climate PCs, continental isolation, scored plant count and coverage gap. No broader insect diversity control is available worldwide. Known and inclusive panels differ only by accepting missing uncertainty in the latter. Occurrences do not demonstrate residency or floral visits.

## Southern archive

For the six groups defined in LONG.md, calculate the exact probability of seeing neither Sphingidae nor Nemestrinidae in a fixed number of recorded insects sampled without replacement. Adjust as in LONG.md including partial bee/hoverfly richness and record-based Simpson diversity. Using ten records on 54 islands gives −0.14 points per SD (permutation P=.8987, spatial P=.8923). Excluding the two focal families from the diversity covariate gives +0.23 (P=.8200). At five records on 62 islands the estimate is negative (−2.73, nominal permutation P=.0429, spatial P=.0696). Block deletions cross zero. This isolated opposite sign does not support enrichment. Sampling standardization cannot correct taxon-specific underreporting.

## Reproduction

Use LONG.md local inputs and SOUTHERN.md GSHHG files. Save https://api.gbif.org/v1/occurrence/download/request/0228511-210914110416597.zip as hist.zip. No island coordinates are sent to any service. Run python moth_join.py /path/to/archive then python moth_fit.py /path/to/archive then python check_moth.py. Keep private_moth.csv local. CI checks aggregate arithmetic and support only.

Plant selection and 9,999 clade permutations follow LONG.md, with repeated species assigned consistently. Model gate is 50 islands and ten blocks plus at least five islands per binary category. The support file includes skipped tests. The no_long field is −1 for probability panels. Coefficients contrast non-detection versus detection or one SD of a continuous predictor. P values are unadjusted across overlapping exploratory analyses. No frozen manuscript changes.

## Matched checks

Restricting the five-record calculation to the same 54 islands as the ten-record estimate gives −0.19 (P=.8493). The larger negative slope depends on adding islands. In the global 50-island diagnostic, shallow versus deep alone gives +0.82 (961 plants, spatial P=.0437, phylogenetic P=.0700). Depths 10 and 40 for the original shallow versus intermediate/deep endpoint give +0.30 and +0.10. Evidence is sensitive to conditioning and insufficient for a mechanism claim.
