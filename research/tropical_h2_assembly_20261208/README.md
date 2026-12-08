# Tropical H2: genus contribution and the limited explanatory role of a known ocean-dispersal set

**Actual private run, 8 December 2026.** The earlier tropical yellow/orange–deep far-tail result does not generalize as a sufficient explanation for the distinct S8 symmetry-by-depth isolation contrast. Do not replace frozen science or the current coauthor manuscript. This is a retrospective same-data diagnostic, not prospective validation.

## Exact parent and execution

[Protocol fixed before this execution](PROTOCOL.md), commit 4e81d358ec67d0d6283ed7bdedaabb360cc3e9cf. Reassembled the original owner-only progressive archive (SHA256 b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999, CRC pass); verified the three original S8 input hashes (flora, Direct evidence ledger, corrected geography). The 13-species October dispersal configuration matched Git blob 216942e28b56cde4530b761002164a4d489c86cc and SHA256 4e1b11ca80fc036f9b7e2f4694508f7e22243d4dc1fb0354d9476ad448a33ebb. Reconstructed original trait pair, island masks, nuisance design and CR1 spatial-block t inference from the source code; parent slope, sample and block counts agree in every estimable panel within fixed absolute tolerance 1e-10. This uses local Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 / pandas 2.2.3, not an exact original environment certification.

Executed [audit.py](audit.py), Git blob e8b3abc5c452dfcbf7e47ef1e7190ce1d3217250, SHA256 85e020bbf841d12f6fb82cdc023d1492d508ccad514f4e1b268378a60cd98b4f. Private complete local receipt SHA256 0a0bf36dec91b43ba4605e2bdf07efa5d9e4e098d5bc3cc206e3fe2eab2f63ce. The [public aggregate transcription](SUMMARY.json) intentionally omits named genus rankings and small species/category counts. No protected rows, identifiers, or private storage links committed. For authorized offline replay, restore original exact files to an owner-only directory as flora.csv.gz, ledger.csv.gz, geo.csv and copy the above Git-pinned October config to ocean.csv; execute `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/tropical_h2_assembly_20261208/audit.py --inputs /private/exact_inputs --output /private/new_output`. Keep ALL generated files private until a rights review. The local outputs are not a new persistent private Drive archive.

## 1. Genus contribution to the exact conditional slope

For each island, decompose its observed contrast as a sum over genera, using the original entire-island deep and shallow denominators. All row-level identities and the slope sum pass. This is descriptive arithmetic on local occurrences, **not** a within-genus causal effect or a measure of colonization probability. Denominators, taxon representation, and species-level trait composition all affect the allocation.

| Scope | Islands / blocks | Paired species / genera | Original slope | Positive sum | Negative sum | Top 10 share of positive sum |
|---|---:|---:|---:|---:|---:|---:|
| Broad Direct n≥10 | 257 / 66 | 718 / 371 | .027620 | .087747 | −.060127 | 36.54% |
| Broad Direct n≥30 | 122 / 49 | 684 / 358 | .023452 | .085600 | −.062148 | 35.23% |
| High-only n≥10 | 62 / 30 | 134 / 90 | −.000722 | .071366 | −.072089 | 80.07% |

On the primary 257-island cohort, 137 genera have positive and 115 negative contributions (absolute threshold 1e-12); five largest positive contributions comprise 23.13% of the positive sum, ten comprise 36.54%. Top ten positive contributors have positive whole-flora genus-share slopes in 4/10 and positive non-paired-flora genus-share slopes in 9/10, respectively. On the n≥30 cohort, both counts are 7/10. These are outcome-selected descriptive rankings, not statistical tests of enrichment; contributions and all-flora shares use different denominators. A positive contribution is not equivalent to increasing total genus prevalence. Non-paired flora excludes globally eligible paired species and is still same-database observed flora, not an independent sample, with documented trait coverage itself potentially selective. In the High-only panel the original conditional slope is unsupported (p=.9316); do not promote its concentrated attribution as a supported ecological pattern. Literal-native n=44 is insufficient for the parent gate.

## 2. Known ocean-dispersal species: association, not sufficient explanation

Use only the same 13 literature-qualified species from the separate October colour × depth outcome-informed set. No new species additions. A positive slope of group share among whole recorded flora does not establish historical dispersal; non-paired share avoids mechanically reusing scored focal taxa but is also conditional on documentation. Two share tests Holm-adjusted separately within each scope; secondary nested panels are sensitivities.

| Scope | Whole-flora share slope | Holm p | Non-paired share slope | Holm p | Group's additive contribution to paired slope |
|---|---:|---:|---:|---:|---:|
| Broad n≥10 | .000409 | .06546 | .000190 | .06546 | .006016 |
| Broad n≥30 | .000429 | .0003563 | .000155 | .006649 | .006629 |
| High-only | .000484 | .02713 | .000474 | .02713 | .003839 |

All share slopes positive, but the primary panel does not meet the two-test adjusted threshold. Additive group contribution is 21.78% of the net primary contrast slope, not a causal fraction or variance explained. The distinction from an actual removal is crucial: those species enter numerator AND denominator, so the remaining carriers' relative shares change.

| Scope | Common-support islands after deletion | Matched original slope | Removed-group slope | Paired change (95% pointwise CI) | Recomputed carrier covariates slope |
|---|---:|---:|---:|---:|---:|
| Broad n≥10 | 239 | .033430 | .033125 | −.000305 [−.002597,.001986] | .033347 |
| Broad n≥30 | 122 | .023452 | .022800 | −.000652 [−.002888,.001584] | .023462 |
| High-only | 59 | −.001148 | −.001340 | −.000192 [−.002722,.002338] | −.001438 |

The primary comparison retains 66 blocks and recomputes the focal proportion after removing the set; original slope refit on exactly the same 239 islands and original design. About 99.1% of the matched original slope remains (arithmetic ratio, not variance explained), and the change is imprecise (p=.7911). In the n≥30 sensitivity, the reaggregated-nuisance result is virtually unchanged from the original. This is not a proof that ocean dispersal has no effect; it shows that this specific previously documented species set is not sufficient to explain the conditional contrast. Do not interpret the higher baseline on the remaining 239 islands as an effect of removing species (18 islands no longer satisfy depth support); the matched comparison avoids that confounding.

## 3. Biological interpretation for Article A

[October far-tail result](../../results/tropical_far_tail_dispersal_20261005/README.md) tested yellow/orange × deep given colour, native/nonendemic and >783 km hinge, and its positive association disappeared after removal of this literature-qualified set. The present analysis concerns radial symmetry conditional on depth, continuous isolation, broad observed Direct flora, and a different cohort. Both results are compatible: a dispersal-associated taxonomic subset can explain one joint trait endpoint without explaining another. This illustrates why taxonomic composition is ecologically relevant without being a unitary explanation of all floral combinations.

The [November cross-region genus transport](../chapter1_fd_integration_20261125/FLORAL_GENUS_TRANSPORT_RESULT_20261128.md) improves composition prediction yet transports only ~13–14% of the observed slope. The new within-roster attribution does not contradict that finding; it is a different arithmetic identity, not a held-out prediction. The observed paired contrast is distributed across many positive and negative genus contributions, and the total-flora representation slopes do not all align with those contributions. Thus the data motivate functional reassembly across several taxonomic components and heterogeneous assembly filters; they do not establish a specific sorting mechanism, directional changes within lineages, or preferential retention of long-reach pollinators. Uneven documentation, origin and source-pool coverage remain material rival explanations.

The theoretical context is the distinct dispersal, establishment, interaction, extinction and evolutionary filters in Schrader et al. (2021), doi:10.1111/brv.12782, and the joint contributions of arrival opportunity, breeding system and taxonomic structure in Zell et al. (2025), doi:10.1111/nph.20234. Neither provides evidence of the particular mechanism in these 257 islands. The prior [tropical mechanism note](../../submission/prsb_current/article_a_separated/TROPICAL_FLORAL_MECHANISM_AUTHOR_REVIEW_20261202.md) retains pollinator-side alternative explanations and failed support gates.

### Proposed coauthor discussion (not inserted into manuscript)

The representation of floral combinations in tropical islands cannot be reduced to uniform generalisation. Our source-relative covariance partition and conditional genus-profile transport implicate taxonomic representation without showing what filters produced it. A distinct earlier colour–depth association was sensitive to documented ocean-dispersed species, whereas removal of the same species set from the matched symmetry–depth cohort left its isolation gradient essentially unchanged. This suggests that different floral combinations may reflect distinct components of assemblage formation rather than one shared mechanism. The residual pattern is not evidence of pollinator-mediated selection; it motivates comparison of independently documented dispersal and establishment traits, source opportunities and realized visitor functions on shared eligible cohorts.

**Stop:** the predefined bounded comparison is complete; neither High-only nor literal-native support is rescued. No further claim of causal dispersal or pollination mechanism and no automatic promotion into coauthor manuscript. A stronger next test requires a broadly and independently coded dispersal/establishment-trait source with source-pool matching and coverage audit; not extrapolation of these 13 species to their entire genera. No additional rights clearance, sharing, or change to the existing manuscript package.
