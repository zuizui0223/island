# Does hawkmoth mouthpart composition explain shallow flowers on the same 56 islands?

The fully adjusted estimate remains positive but does not resolve an independent association. This is a follow-up on a selected subset of TRIO.md. It is not independent confirmation.

## Fixed comparison

All 56 northern midlatitude islands had at least two matched species per family at reported coordinate uncertainty ≤1 km. The primary plant endpoint uses 758 species after excluding documented introductions and ambiguous or open flowers. Each island has equal weight. The predictor is the fraction of measured hawkmoth species below 44.925 mm. One SD is 19.25 percentage points. No local length measurements or effective visits are inferred from occurrence data.

All models include island area, isolation, four climate PCs, three-family total richness, records, Simpson diversity of family shares, mouthpart coverage, number of scored plants and unscored fraction. Mouths adds below-cutoff shares in Apidae and Syrphidae (11.9 and 5.525 mm). Shares adds two independent species shares, with Sphingidae implicit. Joint includes both pairs. Richness and shares include recorded species lacking lengths. Geographic regime is constant. The joint design has 18 columns including intercept, with focal variance inflation factor 1.60.

| Controls added | Excess percentage points per SD | Raw slope permutation P | Block-studentized permutation P |
|---|---:|---:|---:|
| None, replay | +0.651 | .0223 | .2378 |
| Other mouthparts | +0.718 | .0133 | .1883 |
| Species shares | +0.455 | .1244 | .4221 |
| Both | +0.525 | .0829 | .3516 |

Observed +0.271 minus expected −0.254 gives +0.525 (block CR1 95% interval −0.467 to +1.516, P=.279). Deleting each block retained positive estimates (+0.095 to +0.907). The change across specifications cannot identify causal mediation. The 23 islands without a recorded long hawkmoth versus the other 33 had a rescaled binary excess of +0.512 points (divide standardized coefficient by binary SD, studentized P=.6975). Non-detection cannot establish absence.

## Joint inference and sensitivity

Keep island occurrences and covariates fixed. Subtract each island's expected shallow percentage under the worldwide island plant WP depth-20 clade null. Allocate the fixed number of shallow states within each clade without replacement, with each species receiving one draw shared across islands. For every one of 9,999 permutations, divide the adjusted excess slope by its own CR1 standard error clustered by 17 spatial blocks. Compare absolute statistics with the plus-one correction. This is student_perm_p. It assumes conditional exchangeability of plant labels. Spatial inference is sensitive to few clusters. As a separate diagnostic on clade-centered outcomes, wild_p enumerates all 65,536 distinct restricted-residual block sign patterns up to global reversal (joint P=.362). This is a bootstrap reference, not an exact causal randomization test.

Across boundaries, spatial HAC uses an HC3 leverage correction and Wendland weights (1-r)^4(1+4r) for chord distance divided by bandwidth r below one, zero otherwise. Studentized permutation P=.264–.340 over 100, 250, 500 and 1,000 km. WP depths 10 and 40 give +0.329 and +0.644 (P=.455 and .270). Restricting to shallow vs deep yields +0.507 (391 species, P=.214). Using negative log geometric mean length in all families gives +0.470 (P=.405). Sampling adds three log1p measured species counts. All tests are exploratory, with no multiplicity correction. Plant phylogeny is modeled, insect phylogeny is not.

## Replay

Use local intermediates from TRIO.md. Run OPENBLAS_NUM_THREADS=1 python north56.py /path/to/archive then python check_north56.py. Summary CI checks five prior model reproductions and arithmetic, without accessing private data.
