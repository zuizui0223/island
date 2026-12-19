# Regional contrasts in autonomy among self-compatible species

## Results for review

Following exclusion of documented introduced occurrences, the isolation gradient in autonomous or delayed selfing capacity exceeded the compatibility-conditioned phylogenetic expectation by 4.01 percentage points in the southern extratropics (188 islands, nominal P = 0.0243). The estimated excess was −0.26 in northern midlatitudes (1,797 islands) and 0.21 in the tropics (900 islands). The three-region test did not resolve heterogeneity (maxT P = 0.1147). The southern minus northern difference was 4.27 points (unadjusted P = 0.0331, adjusted P = 0.1147). For direct evidence, the southern excess was 4.32 points (P = 0.0220) and the omnibus P was 0.1151. Direct evidence overlaps the full sample.

The southern excess remained positive under every single block, species or clade deletion. With at least five scored compatible species per island it fell to 1.49 points (121 islands, P = 0.1886). A post hoc contrast of slopes on islands with 1–4 versus at least five scored compatible species yielded an excess difference of 6.79 points (phylogenetic P = 0.2183, spatial block P = 0.0047). The tests address different sources of variation. Restricting to native or range-compatible occurrences yielded 3.96 points (106 islands, P = 0.2532). These results do not establish a sampling mechanism or a regional difference. At clade depths 10 and 40 the omnibus P values were 0.0161 and 0.0174. Depth 20 remains the reference used in the previous tropical analysis.

## Methods and files

Use the inputs and environment in README.md, then run from the analysis directory.

    OPENBLAS_NUM_THREADS=1 python regional.py /path/to/unpacked/archive
    python check_regional.py

The archived geographic regimes are N northern midlatitude, T tropical, S southern extratropical. H northern high latitude is reported separately. S includes higher latitudes. Island regressions have region-specific climate and area coefficients. Primary comparisons use SC species with known autonomy, noIntro, minimum 1 and depth 20. Worldwide reference species include all eligible origin classes. In each of 9,999 draws the same within-stratum species permutation is used across all regions, preserving shared species. Multiplication by precomputed OLS weights yields the slopes.

- regions.csv reports percentage points per common SD of log distance (2.605, computed across geographically eligible N/T/S islands before trait filtering). local_excess and local_se use each sample's SD to reproduce the previous analysis. sparse_minus_dense adds a group intercept and isolation interaction with shared covariate slopes.
- contrasts.csv reports first region minus second. Each draw compares deviations from the conditional expectation. The maximum absolute standardized difference across three pairs gives an omnibus test and single-step adjusted pairwise P values. This tests departures from the shared conditional randomization model. No adjustment spans sensitivity panels or marginal regional tests.
- deletion.csv reports ranges of refitted southern excess estimates with fixed reference means and common scale. Islands left without species are dropped. These are influence diagnostics, not confidence intervals.
- check_regional.py checks units, tropical replication, differences and adjustment. The public workflow verifies aggregates only.
