# Article A — factual availability corrections for next author-reviewed version

The previously verified 7 December manuscript and SI are preserved at their original blobs. This is a narrow factual correction docket, not an approved revision, a new fit in the paper, or a new editorial selector. See [actual H1 recovery and cross-runtime replay](ARTICLE_A_H1_RESTORE_AND_REPLAY_20261208.md).

| Location | Existing wording to revise | Proposed correction |
|---|---|---|
| Main, Methods, WCVP paragraph (line 37) | “including unavailable historical inputs” | “including the provenance of historical inputs recovered from private archives” |
| Main, Data and Code Availability (line 269) | “Some original inputs for replaying the WCVP regional-native sensitivity are currently unavailable.” | “The exact WCVP native-range summary and TDWG mapping used in the regional-native sensitivity have been recovered from private preservation archives and verified against the frozen input hashes. Private replay with the recorded Python, NumPy and SciPy versions reproduced the input and sample rosters and qualitative decisions for 111 converged fits; one fit did not converge and 93 of 112 fits met all pre-existing numerical comparison tolerances. All 19 nonpassing slots reached the concentration upper bound. Strict numerical reproduction did not pass; the original OS and unrecorded dependencies remain unverified. Lawful reviewer access and source-specific reuse permissions remain unresolved.” |
| SI, S12.3 (line 587) | “the unavailable WCVP replay inputs” | “the recovered, hash-verified WCVP replay inputs and their access conditions” |
| SI, S8 and S15 historic diagnostic passages (lines 398, 740) | historical availability at the time of the extension | retain the historical scope; clarify that H1 input recovery does not retrospectively perform those extension analyses |

The 7 December focused package has 16 retained parent CSVs including the acquisition roster; the old main availability sentence “17 retained Article A aggregate CSVs” also needs the exact package inventory checked and corrected at the next build. Do not invent a new aggregate count or claim the existing archive was regenerated. No main Results or numerical table changed. Keep the original H1 nominal inference, WCVP compatibility caveat and all adverse findings.


## Additional H1 sensitivity for author review

See the [executed boundary sensitivity and proposed SI paragraph](../research/h1_boundary_sensitivity_20261208/README.md#proposed-author-review-addition-not-inserted-into-frozen-manuscript). This resolves the qualitative robustness question, not the strict original numeric failure. Do not claim all original fits now reproduced.
