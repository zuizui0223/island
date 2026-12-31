# Southern island tube depth and non-detection of candidate long-proboscid families

## Evidence boundary

This is a family-level sensitivity analysis with partial visitor richness adjustment. The available island tables cannot identify true long-tongued species absence, all-pollinator richness or effective local pollination. Sphingidae and Nemestrinidae include long-proboscid visitors but family assignments cannot resolve mouthpart lengths or feeding. Other visitors can have long mouthparts. A hawkmoth trait source (Dryad 10.5061/dryad.m37pvmdg3) was located but species identities are absent from the local family tables.

## Results

Of the earlier 188 southern extratropical islands, 99 had records in the six candidate groups. For 54 islands with at least ten such records and usable plant data, 27 had neither family recorded. With direct tube records for 817 plant species in 21 spatial blocks, the adjusted shallow share difference (no detection minus detection) was +1.74 percentage points, against a within-clade expectation of +0.20. Excess +1.54, permutation P=.5805, spatial CR1 P=.3704. Dropping spatial blocks singly retained the sign (+0.56 to +2.50). No stable enrichment was resolved.

- At 50 records, 26 islands remained, seven without a detection. Excess was −3.32 (P=.3241). With one or more records it was −1.62 (P=.6422).
- WP depths 10 and 40 gave −0.44 and +3.79 (P=.8382 and .1910). Restricting to shallow versus deep gave −0.28 (443 species, P=.8993).
- Replacing the partial richness measure with 17-family richness gave +3.59 (spatial P=.0192, permutation P=.2376). This does not pass the phylogenetic test. All panels overlap and tests are nominal.

## Methods

Use existing 2000–2025 GBIF Insecta family counts (EFFORT.md). Sum records for seven bee families, Syrphidae, Bombyliidae, six butterfly families, Nemestrinidae and Sphingidae. Compute Simpson diversity (1 minus sum of squared record proportions) among those six groups. Background uses only the first four. The bee sensitivity tests non-detection of Apidae and Megachilidae. Sampling is opportunistic and groups are proxies. The 188-island frame inherits prior trait ascertainment.

For bee plus hoverfly richness, join aggregate insect counts to insect_counts.csv by all shared effort fields and then to gbif_spectra.json by identified record total. Average candidate richness values when ambiguous. Twenty of 54 islands have multiple possible values. Substituting all minima or maxima yields +1.56 or +1.59 (scenario checks, not sharp bounds). The unambiguous 34 islands give −0.05 (P=.9855). This reconstruction does not recover visitor identities.

Equal island weights. Controls include log area, log continental distance, four climate PCs, log1p partial richness, log1p records in six groups, log1p family-assigned insects, log1p eligible plant count, unscored fraction and group diversity. Exclude documented introductions and retain unresolved origins. Score shallow against intermediate plus deep, excluding open and ambiguous states. No mating-system filter. Condition on the worldwide island plant pool with WP tips and scored depth. Randomly allocate fixed numbers of shallow states within each clade without replacement, sharing the draw of each species across islands (9,999 draws, seed 20261220). Report the two-sided deviation from the exact expected slope and separately a spatial block test on island residual shares. Neither test establishes causality.

## Replay

Run python long_test.py /path/to/unpacked/archive with README.md setup and the existing private effort directory from EFFORT.md, plus insect_counts.csv and gbif_spectra.json. Frozen local inputs are needed for exact reproduction. No geographic inputs are transmitted by long_test.py. Run python check_long.py for aggregate consistency only.
