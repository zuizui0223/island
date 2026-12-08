# Tropical S8: independent dispersal category conditioning — 8 December 2026

**Decision:** the matched tropical conditional symmetry contrast persists after dispersal-category adjustment. A positive water-dispersal representation slope among deep flowers is supported in this documented subset, but only six species have the water label. The attenuation of the contrast is not conventionally significant. No causal dispersal or pollinator mechanism established; do not promote to primary H2.

## Preflight and actual execution

- Previous [13-species analysis](../tropical_h2_assembly_20261208/README.md) completed at bcd9bae3bb9f9abdc38da730806a42225682247e; the redundant protocol here was superseded without execution. The prior October color-depth result cannot be transferred to symmetry-depth.
- Independent published classification: Jin et al. (2026), doi:10.1111/nph.70967, [source repository](https://github.com/jinlu01/Seed_dispersal_mode/tree/1735259680abfdc6dfe71959ab77dfb85949ffe1), SeedData.csv Git blob b3cb1303843e108dfdb94901492f911e3595aa7b. Parsed all 35,131 rows via the GitHub connector; direct local download was unavailable. The external source file was not restored byte-for-byte locally. Hash-filtered candidate names were joined by exact normalized accepted-name equality locally. Two manual label-transcription errors were found and corrected before outcome fitting; 270 unique source pairs and the sorted normalized name-tab-category FNV32 checksum 028743ef match the full-source readback. No name, matched table or private identifier is released.
- Original S8 input SHA256s verified; original 257-island/66-block/718-species slope 0.027620206725441798 reproduced within 1e-10. The prefit [coverage gate](INDEPENDENT_DISPERSAL_PREFLIGHT.md) passed: 270/718 species, 5,949/10,531 paired occurrences; median island carrier coverage 59.79%; 176 islands/62 blocks/265 matched species with >=5 carriers at both depths. Four cell species counts (radial-deep, bilateral-deep, radial-shallow, bilateral-shallow) 69,48,122,26. No genus filling or imputation.
- [Analysis rules fixed before fitting](INDEPENDENT_DISPERSAL_ANALYSIS.md) at ebf08ec6905aac69f9205f29b1473cb4046799d7. Actual Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0; equal island OLS, CR1 spatial-block t intervals, shared-cluster influence covariance for the coefficient difference. All planned fits completed, full-rank designs (condition numbers 10.63/11.39).

## 1. Matched carrier result

| Model | Slope | 95% pointwise interval | p |
|---|---:|---|---:|
| Original broad 257 islands | .027620 | .015395, .039846 | .00002757 |
| All original carriers, same 176 islands | .029200 | .020491, .037910 | 7.45e-9 |
| Dispersal-known carriers, original covariates | .034192 | .021552, .046833 | 1.12e-6 |
| Dispersal-known carriers, reaggregated coverage/count | .034222 | .021798, .046645 | 7.70e-7 |
| Also adjust six depth-specific dispersal shares | .025457 | .015599, .035314 | 2.80e-6 |
| Adjusted minus matched baseline | -.008765 | -.018558, .001028 | .07846 |

The adjusted point estimate is about 25.6% smaller (arithmetic coefficient change, not explained variance or mediation). The paired difference does not meet .05. Keeping original covariates gives .025465, difference -.008728 (p=.07210). The residual association is not evidence of pollinator selection; unmeasured dispersal, source pools, taxonomy, establishment, introduction and documentation remain possible explanations. These are selected documented carriers, not the entire flora. Coverage, grade and origin caveats of the original S8 remain.

## 2. Dispersal-mode representation within depth categories

| Endpoint | Raw log-isolation slope | Holm6 p |
|---|---:|---:|
| Deep / anemochory | -.009186 | .41047 |
| Deep / hydrochory | +.007811 | .02286 |
| Deep / autochory | +.001472 | 1 |
| Shallow/open / anemochory | +.000563 | 1 |
| Shallow/open / hydrochory | +.001735 | 1 |
| Shallow/open / autochory | +.000335 | 1 |

Zoochory is the compositional reference. No direct depth-specific difference test. Only 6 hydrochory-classified species (4 deep, 2 shallow) in the 265-species matched cohort; widespread repeated occurrences do not supply six independent mechanistic replications per island. Hydrochory does not establish seawater survival; the four-category source includes heterogeneous primary syndromes, not observed mechanisms. Some previously documented ocean-dispersed taxa are assigned other categories. See Wasowicz & Green (2026), doi:10.1111/nph.71512, for the published caution against equating syndromes and realized dispersal. Source data and floral compilation are not guaranteed independent of all original references. No causal or species-wide generalization.

## 3. Coauthor interpretation proposal

The ecological implication is that dispersal-associated representation may contribute to the sorting of floral combinations, rather than only changes in floral adaptation after colonization. One documented coastal species set removes the earlier color-depth far-tail association but scarcely alters the symmetry-depth response. Broader dispersal-category conditioning leaves a positive paired symmetry-depth association, with uncertain attenuation. Together with genus composition and reproductive conditioning, this supports treating different floral combinations as distinct assemblage responses, not a uniform simplification mechanism. The water-dispersal signal is a narrow lead; a whole-flora/source-pool comparison with independent dispersal evidence, native status and life-history support would be needed before assigning a filtering mechanism. The current coauthor manuscript and its figure/table estimates are unchanged.

## Replay and custody

Executed code exact blobs: coverage.py 0c61d82431b8bc79aed8361c526a4aa03fe865a7; dispersal_analysis.py 1490cf395bbe7c986a8cbe4dbbdc8e92943b72cf. Both are local-only and expect authorized files in /tmp/island-tropical-h2 (or change ROOT in a private copy). Do not invoke the coverage.py CLI in public CI; its main routine emits local name hashes for the connector matching step. To reconstruct public_matches.tsv, read the pinned full external CSV, verify the blob, normalize Accepted_Name using norm(), restrict to the 718 parent species from prep(), remove conflicting categories, sort by name, and write normalized name and exact category (no header, tab separated). Check 270 rows and FNV32 028743ef. No partial match file committed. The local analysis has been run using that checked matched TSV; direct full CSV replay remains unverified. [Aggregate summary](SUMMARY.json) contains no matched source rows. Exact local receipts SHA256: coverage 5aa95cb2609b7873c12d3e62baccb0196c635b10bc0e5f4ce251cbc5222a405a; analysis 73c675170940044bc3483ff55b54ac094eb0946448fb77bed8b63f5937c8e085. The committed aggregate is a transcription, not a byte-for-byte receipt. No new sharing, rights authorization, manuscript promotion, or independent causal replication.


## Completed hydrochory influence screen

[All seven fixed deletion slots](HYDROCHORY_INFLUENCE_RESULT.md) passed. All-six removal: 165 matched islands; adjusted slope .021806 → .023472 (change p=.27339). The deep water-share association is sensitive to individual species; no general marine dispersal or causal explanation. Manuscript unchanged.
