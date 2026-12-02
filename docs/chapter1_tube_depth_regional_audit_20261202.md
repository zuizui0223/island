# Post-hoc regional tube-depth audit — 2 December 2026

Question: does the opposite sign of shallow/open versus deep in northern high latitudes and southern extratropical floras represent a reproducible ecological difference? The frozen seven-trait H1 remains intact; this is a targeted, retrospective follow-up. No promotion of new results before validation.

## Existing results and known limitations

The 112 frozen H1 rows yield 16 tube fits. All four north-high coefficients are positive (+0.354 to +0.447), all four southern coefficients negative (-0.217 to -0.031). Within the broad All 28-test family, post-hoc Holm values are 0.62519 north-high and 0.03026 south; the four-tube-only family gives 0.13397 and 0.00448. No north-high tube fit passes the four-tube Holm screen in any scope. The southern broad Direct fit does not pass either additional correction; neither WCVP southern fit has nominal support. The active H1 uses nominal pointwise tests, not these extra corrections.

North-high broad All effective variance-contributing blocks 1.586; maximum block variance contribution 0.7866. South broad All 13.142 / 0.1435. These are influence concentration diagnostics, not counts of independent observations. The old October 3 seven-response taxonomic vector audit found family attenuation in north-high broad All (0.300–0.702 bootstrap interval), not a tube-specific result. South vector depth depended on status. Neither establishes a pollinator mechanism.

Source: frozen `results/h1_final_traitwise_t_20261004/traitwise_results.csv`; archived `results/h1_taxonomic_depth_current_20261003/README.md`.

## Frozen follow-up design

1. Verify SHA256 of exact frozen broad flora, all/direct state audits, covariates and H1 config. Reproduce the two binary parent coefficients per evidence scope, island and trial counts exactly and coefficient/SE within 0.002 on another numerical environment. Stop on failure. This tolerance is a numerical-replay gate, not an inferential threshold.
2. Exclude every spatial block in turn, requiring >=50 islands and >=10 remaining blocks. Express all slopes per raw log-distance unit (divide the standardized coefficient by the subset's SD). Report all failed slots, sign ranges and largest changes; do not choose a preferred deletion after outcomes.
3. On the same classified carrier roster use three mutually exclusive groups: shallow/open (absent_or_open or shallow), intermediate, deep. Exclude cross-group multistates and unknowns; within-group multistates remain as in H1. Use one-vs-rest beta-binomial fits on the identical denominator, with Holm across six region-category slots in each scope. These are not independent traits or a multinomial causal model. Positive deep share requires its own evidence; binary decline alone does not establish it across all depth classes.
4. Compare source-backed literal-native flora with broad on exactly the native-eligible islands. If both exact original WCVP/mapping inputs are provided, require hashes and original upgrade counts; otherwise report WCVP unavailable for fresh replay. Literal-native is not a substitute for WCVP. Scope changes cannot identify an introduced-species mechanism.
5. Decompose the binary response into leave-one-species-out family expectations, genus-minus-family expectations and within-genus residual on identical taxonomically eligible species and island rosters. Use equal-island clustered linear slopes, exact additive accounting, a same-support beta-binomial gate and Holm6 across non-observed components. Taxonomy file is the pinned current repository roster (not a frozen H1 input). This is representation accounting, not historical colonization or evolution.
6. Before testing a hemisphere contrast, restrict to the intersection of central 5–95% absolute latitude ranges; a second diagnostic additionally intersects raw log distance and all four climate PC ranges. Require >=50 islands and >=10 blocks in each region. Compare raw-unit slopes with disjoint block labels and conservative minimum cluster df; this does not address repeated-species dependence, does not constitute exact multivariate matching, and remains exploratory. Fail closed on no common support. Do not substitute a convenient latitude band after observing results.

Independent visitor trait or visitation data are needed to test a mechanism (short- vs long-proboscis flies, alternative guilds, native Bombus applicability). No guild inference from flower morphology. Current S10.1 local guild positivity gate failed 0/20 qualified; do not reinterpret non-detection as absence. South America cannot be treated as structurally Bombus-free. If the plant response fails the above gates, retain it as regional descriptive context, not a headline mechanism.

## Execution and custody

Only original island's authorized execution environment. The existing broad parent artifact for run 34232450884 was listed on 2 December (ID 10058653212, expiry 7 December). The original WCVP mapping and range artifacts for runs 32559322028 and 37093097826 were absent from their artifact listings; old full taxonomy-depth artifact also absent. Do not infer raw replay from the committed aggregates. Run the exact parent broad inputs while available; no substitution. Workflow uploads only aggregate result tables and a hash/status receipt, never original species/island rows, evidence text, credentials or cohort keys. Block labels are the pre-existing coarse geography grid, not individual islands. The main submission selector and Article A manuscript are unchanged.


## Geography-only support and first execution receipt (2 December)

The committed corrected geography table (blob 04fb3a8e8a1f7fb44b37231cee85b1989a366844; 8,264 island units) was independently read and aggregated by the fixed analysis-regime labels. These are universe counts, not H1 trait carriers.

| Region | Island units | Absolute latitude median | Central 5–95% absolute latitude |
|---|---:|---:|---:|
| Northern high latitude | 1,357 | 71.487 | 67.138–80.576 |
| Southern extratropical | 776 | 48.454 | 27.598–55.284 |

There is no central marginal absolute-latitude overlap in the geographic universe. Extreme latitude ranges intersect only from 66.565 to 68.848 degrees. A fitted carrier-specific common-support gate is still necessary; the geography-only result cannot substitute for it. This is not a valid symmetrical north-versus-south polar comparison.

First execution 46809394252 at 62aa85a: three synthetic/aggregate tests and exact source-archive download succeeded. The fit stopped before reading biological inputs because checkout YAML LF bytes did not match the Windows-worktree SHA256. Independent byte-hash calculations matched the manifest exactly after CRLF reconstruction (checkout f8a19583f1cd34cb8bf484e385691134ecb30539ac4515a749be67e67ceae676; original b20a672f9a23463f21d1be6d713c5550ced69cc303d620f49fb1f54871d1e9a7). Corrected geography CSV bytes independently matched their original SHA256 without modification. Commit 7bb588e reconstructs the exact original config representation in memory, verifies the original hash, and records both checksums in its receipt. No frozen input or threshold changed. Retry run 46809694741 started; results not yet verified. Original WCVP raw inputs remain unavailable.
