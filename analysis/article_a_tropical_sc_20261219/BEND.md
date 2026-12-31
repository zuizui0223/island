# Does the slope change at zero net loss?

**Follow-up correction.** [Species-level audit](TURNOVER.md) found zero island-only long species across all four panels. Gains below refer only to differences in rarefied expected richness. The bend weakens after conditioning on matched replacement.

The primary fitted curve has a minimum near parity by construction of the knot and the estimated slope signs. Evidence for a bend is sensitive to the reference test, source window and definition of shallow share. There is no clear evidence of a stronger response to losses than to equal-sized gains.

## Two direct contrasts

Use the rich-source sample and all deficit-model controls in [SUPPLY.md](SUPPLY.md), including matched mainland long richness. Define x as expected mainland minus island long species after matching records within Apidae, Syrphidae and Sphingidae. Fit one continuous model with x and max(x,0), retaining ties. The outcome is shallow percentage minus the island-specific WP clade expectation. One unit is one expected species. Slopes are percentage points per unit. No side-specific standardization.

1. On the same signed axis the gain-side slope is b, the loss-side slope b+d. The change d tests a common linear slope. At 500 km among 50 islands, observed d = 4.050 and clade expectation = 1.169, leaving 2.881. Observed share alone gave wild P=.14818. The excess bend stayed positive after omitting each spatial block (1.731 to 4.482).
2. For one additional species gained, the slope is −b. For one additional species lost, it is b+d. The difference 2b+d tests equal responses moving away from parity. Loss +0.723 versus gain +2.158 gives −1.436, combined permutation P=.2725 and restricted wild P=.18432. A bend alone cannot establish loss-specific filtering.

| Radius and panel | Loss / gain / tie | b | b+d | d | Combined permutation P | Restricted wild P |
|---|---:|---:|---:|---:|---:|---:|
|500 km original|32 / 17 / 1|−2.158|0.723|2.881|.0425|.05035|
|1000 km original|37 / 12 / 1|−1.136|0.666|1.802|.2217|.2163|
|500 km expanded|61 / 42 / 1|−0.532|0.402|0.934|.0975|.0684|
|1000 km expanded|69 / 36 / 1|−0.376|0.462|0.838|.0946|.0389|

The original 500 km panel includes 50 of 56 islands, 713 plants and 14 spatial blocks. Gains span only seven blocks. The hinge VIF is 29.7 with 20 fitted parameters. Restricting to shallow vs deep drops intermediate flowers and reverses the excess bend (−0.634, combined P=.5875). WP depths 10 and 40 give +0.878 and +3.305 (P=.4495 and .0178). All contrasts are exploratory, uncorrected and use overlapping samples. Richness differences are spatial proxies for potential pollinator availability. They cannot establish changes through time, pollination service or evolution.

## Inference and replay

Combined P uses the v19 sum of spatial CR1 and source HC3 variances to scale each contrast in 9,999 shared-species WP within-clade permutations. This tests label exchangeability. The sum can count dependence twice and serves only for studentization. Source sharing is approximated by fractional overlap of circular mainland windows, without clipping to land. The CSV block intervals and block P use spatial CR1 alone.

For the direct common-slope null use restricted Gaussian wild resampling of clade-centered outcomes with a free x slope (free absolute x slope for the magnitude contrast). Divide restricted residuals by one minus restricted leverage. Correlate multipliers by an equal mixture of same-block membership and window overlap, with unit diagonal. Recompute HC3 statistics with that same kernel. The mixture is a working assumption. The CSV mix_perm_p uses this scale in the label permutations. Wild draws number 99,999 for the primary row and 9,999 otherwise. All simulation tests are two-sided with plus-one correction. Monte Carlo SE near .05 is about .0007 for the primary wild test. Treat .05035 as borderline.

After the SUPPLY.md replay, run from this directory with private intermediates retained locally.

    OPENBLAS_NUM_THREADS=1 python bend_fit.py /path/to/unpacked/archive
    python check_bend.py

The fit verifies the alternative two-magnitude parameterization. CI checks aggregate identities and v19 loss slopes in all 20 configurations. See [bend_results.csv](bend_results.csv).
