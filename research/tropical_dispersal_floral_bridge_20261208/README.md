# Tropical H2: direct bridge from nonpaired dispersal composition — 8 December 2026

**Decision:** water enrichment/wind deficit in candidate-source comparisons is a separate assemblage result, not a supported explanation of the tropical conditional symmetry–depth isolation gradient. All four pre-specified bridge panels ran. Zero of sixteen mode/attenuation tests pass Holm within-panel correction. Keep the earlier coauthor manuscript unchanged; this is a supplementary discussion diagnostic, not new primary H2.

## Execution

The [protocol](PROTOCOL.md) was committed at b84fbbd4b1dd833c9acf2b10d2bf27db9d896a3b before the bridge fit. Local execution verified the two source scripts' original Git blobs and all six exact input hashes. Recomputed all 32 previous whole-flora panels (16 original and 16 common-mode panels), agreeing in every numeric field within absolute tolerance 1e-10 and all discrete fields exactly with the preserved private receipt. Reconstructed the original S8 257-island slope 0.027620206725441798. The nonpaired source relative differences exclude every globally eligible paired-floral taxon from both target and source-only taxa; they use identical original source assignments, breadth matching and support rules. Full-rank fits on common-island source-mode masks, all-recorded 256 islands/66 blocks, native-nonendemic contextual predictor 78 islands/33 blocks. The outcome remains **broad Direct** S8 in all four panels, not native-only floral composition. Base models contain original S8 nuisance variables plus nonpaired documentation, coverage and source-listed share covariates. Three standardized nonpaired source-relative mode differences (animal dispersal reference) added jointly. CR1 finite-block t; paired difference uses shared block influence covariance with model-specific finite sample corrections. Runtime same local Python 3.13.5, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3.

## Matched results

| Nonpaired predictor | Source pool | Islands | Original S8 slope on same mask | Support-adjusted baseline | Dispersal-adjusted slope | Change Holm4 p |
|---|---|---:|---:|---:|---:|---:|
| All recorded | nearest 5 | 256 | .027796 | .029628 | .027042 | .61027 |
| All recorded | climate 10 | 256 | .027796 | .031440 | .029680 | 1 |
| Native/nonendemic | nearest 5 | 78 | .006127 | .006244 | .002098 | 1 |
| Native/nonendemic | climate 10 | 78 | .006127 | .003067 | .001941 | 1 |

Primary adjusted slope .0270423 (95% pointwise interval [.0077581,.0463264], nominal p=.006711). Paired change -.00258564 (interval [-.00660485,.00143357], nominal p=.20342; Holm=.61027). The climate source sensitivity adjusted slope .0296803 (interval [.0140577,.0453030], nominal p=.000328), paired change -.00175952 (nominal p=.41371; Holm=1). Arithmetic attenuations 8.73% and 5.60%, not fractions of causal explanation or variance explained.

Primary standardized nonpaired water contrast coefficient +.0285667 (interval [-.00783560,.06496892], nominal p=.12191, Holm=.48765); climate sensitivity +.0282766 (Holm=.56071). In the native/nonendemic predictor cohort it is negative in both modes, and the original S8 slope already lacks nominal support on that 78-island mask (p=.23193) before any conditioning. Do not interpret the weak slope in this cohort as removal of a formerly supported association. No mode coefficient or distance change passes Holm4 in any panel; all four adjusted design condition numbers 12.77–23.47. [Rounded aggregate readback](PANELS_ROUNDED.csv) preserves all four panels, support and key estimates. Source documentation coverage remains much lower than target coverage (primary medians 21.0% vs 50.5%). These are nested comparisons, not independent replications.

## Ecological implications and proposed coauthor discussion

The three relevant results are complementary, not a causal chain:

1. The [whole-flora candidate-source comparison](../tropical_whole_flora_dispersal_20261208/README.md) supports water-coded overrepresentation and wind-coded underrepresentation even without selecting species for floral documentation; its isolation gradients are unsupported.
2. The [matched flower-carrier test](../tropical_paired_assembly_20261208/README.md) preserves the paired symmetry-depth association under dispersal-category conditioning. Its water-specific signal depends on a small species set, and deletion of that set does not remove the floral association.
3. The present nonpaired-flora bridge provides no supported independent contextual association or attenuation. Different definitions of candidate mainland composition are not true historical source probabilities. Dispersal syndromes do not identify realized ocean transport. Species richness, growth form, habitat, range structure, establishment, introduction, and documentation can all contribute to representation.

Suggested discussion: tropical floral composition is structured by assemblage formation, but broad dispersal composition and floral architecture need not respond through the same process. Source-relative dispersal differences are detectable outside the floral carrier sample, yet those differences do not establish a progressively stronger filter with distance or explain the focal depth-dependent symmetry gradient. This motivates testing independent establishment and visitor traits, rather than assigning residual structure to pollinator selection by elimination. The original result remains exploratory and grade/native-support limited; no within-lineage evolution or direct pollinator mechanism identified. No life-history data tested here.

## Custody and replay

Exact executed script [dispersal_floral_bridge.py](dispersal_floral_bridge.py), Git blob afd6411cdf762e5b8af992a667f77a14c5897f25, SHA256 cb6cc279abfc4c5e8f35512e5c3dd8982bde02bcd4cf5e76eda7c91648734bc8. Private full local receipt SHA256 51d8df0c3a00813ca90d5ad18c8375fe05030117a371292ffb224fa7aa350177. Reproduce the prior whole-flora receipt first with its exact input hashes; then invoke this script with --inputs, --whole-script, --pair-script, --previous and a new private --output. The prior source index is the checksum-verified normalized two-column readback, not the full original CSV bytes. Do not upload the exact source index, protected flora or private island rows, or execute in public CI. The public CSV is a rounded transcription, not the original receipt. No scientific selector, manuscript, source rights or permissions changed.

**Stop rule:** do not search more dispersal categories or thresholds to recover a significant bridge. For the current manuscript, treat this as a bounded alternative-mechanism sensitivity. Further mechanism identification requires independently measured life history or visitor functionality and a separately specified design, not a new interpretation of the same residual.
