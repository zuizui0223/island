# Species replacement versus net richness change

## Finding and correction to the previous interpretation

Every recorded island long species in the matched trait universe also occurred in its mainland window. The 500 km primary panel had 183 island species-by-island incidences, all shared, against 392 mainland incidences counted across windows. The same nesting held in the expanded and 1,000 km panels. Observed replacement has zero variance. Its slope is **unidentifiable**. See [turn_support.csv](turn_support.csv).

The earlier 17 gains and the 43 positive replacement scores arise after effort matching. Rarefaction can downweight rare mainland records of species observed on an island. Differences in record frequencies and sampling can therefore produce both results even with fully nested lists. No evidence here demonstrates actual gains or turnover. The trait filter and unequal mainland and island survey footprints limit inference to the recorded subset.

| Primary contrast, 50 islands, 713 plants | Excess slope | Combined P | Restricted wild P |
|---|---:|---:|---:|
| Signed slope change before R | 2.881 | .0425 | .05035 |
| Signed slope change after R | 1.653 | .2876 | .23288 |
| Matched replacement R | −1.948 | .0499 | .07857 |
| Within-family matched replacement | −1.123 | .3199 | .32783 |
| Unrarefied richness deficit | 0.223 | .5493 | .61000 |

The bend attenuated by 43% with R, with substantial collinearity (hinge VIF 34.8). This does not establish mediation. The negative R coefficient is opposite to the proposed increase. Its mixed-kernel permutation P was .0612. At 500 km in 104 islands it was −0.741 (combined P=.1567). At 1,000 km it was −2.185 in 50 islands and −1.232 in 106 (combined P=.0817 and .0390). The observed share without clade centering gave primary wild P=.1877 for R. None of these tests identifies a mechanism.

## Estimand

Following [BEND.md](BEND.md), the primary panel is the 500 km rich-source subset of the original northern 56, direct shallow versus intermediate/deep, WP depth 20. Reuse the [SUPPLY.md](SUPPLY.md) three-family thresholds, sample, spatial blocks, mainland windows, weights and controls. Match records within family to the smaller sample. For each long species use its probability of detection in a hypergeometric draw on each side. Sum mainland and island probabilities to obtain M and I respectively. Sum products across shared exact names to obtain expected shared richness S. One side is completely sampled within each family.

Define signed loss x = M − I and replacement R = min(M,I) − S. Then M + I − 2S = |x| + 2R. One unit of R pairs one mainland-only and one island-only expected species. This partitions expected counts. Taking the minimum after averaging can give more replacement than averaging the minimum over realized samples. Sparse records can create apparent replacements. Presence records do not establish actual local turnover over time, pollination efficiency or colonization routes.

Regress shallow percentage minus the shared-species clade expectation on x, |x| and R jointly with the previous controls. The primary coefficient is turn. Its test permits both a net slope and a bend at zero. The absolute coefficient is half the slope change. The net coefficient is half the difference between loss and gain responses measured away from zero. The loss_side and gain_side rows fit these responses directly. Each coefficient is in percentage points per unit. Compare bend_before and bend_after to assess whether including R attenuates the previous pattern. This is a conditional association.

Sensitivity models replace R with the sum of within-family replacements and separately fit unrarefied mainland minus island richness with both raw and matched mainland baselines, add replacement among shorter species (turn_short_adjusted), or omit |x| (turn_linear). Group-specific replacement takes the minimum separately within each family. It excludes cases where one family gains while another loses.

## Inference

See [BEND.md](BEND.md) for the spatial and source-window kernels. Combined P uses 9,999 WP label permutations with shared plant labels and joint block and source-overlap studentization. Wild P imposes a zero focal coefficient while retaining all other predictors using equal-weight block and source-overlap Gaussian multipliers and HC3 residual adjustment. Use 99,999 wild draws for the primary panel and 9,999 elsewhere. Raw wild uses the observed share without clade centering. Block intervals use CR1 alone. Tests are two-sided, exploratory and unadjusted for multiple comparisons across dependent panels. Source overlap refers to circular window geometry. Actual shared source populations are unknown.

## Replay

Run the [SUPPLY.md](SUPPLY.md) steps through coast_records.py. Rebuild the private table with the updated source_panel.py. From this directory run

    python source_panel.py
    OPENBLAS_NUM_THREADS=1 python turn_fit.py /path/to/unpacked/archive
    python check_turn.py

Only aggregates enter CI. The code checks shared-count decomposition, all earlier bend results and the equivalence of signed and magnitude parameterizations. See [turn_results.csv](turn_results.csv).
