# Article A — H1 original-input recovery and cross-runtime replay (8 December 2026)

**Outcome: all seven frozen H1 inputs recovered byte-for-byte; 111/112 models converged in a different local runtime. The full strict numerical replay remains open.** This supersedes the earlier missing-WCVP/TDWG status, not the frozen estimates, model specification or journal choice.

## Exact recovery

The authenticated owner-only Drive backup contains the original progressive archive in two parts (67,108,864 and 38,631,772 bytes). Both SHA-256 hashes match the original split manifest. Concatenated original ZIP length 105,740,636 bytes and SHA-256 `b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999`; full ZIP CRC passed. A separate older private H1 backup contains both the formerly unlisted WCVP range and TDWG mapping archives, which also passed ZIP CRC. This was verified from actual local bytes, not inferred from filenames or storage metadata. Private storage identifiers and biological input rows are not published. No sharing or rights changes.

| Frozen manifest input | SHA-256 | Verification |
|---|---|---|
| flora | 6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a | exact |
| all_audit | c0e5e4b14911caeaeb36ba9243b55ebb7f1b288445ba571c7ddced016ea4f510 | exact |
| direct_audit | 4890da7df53b2e240c4b1493ef93c0814a68435a5e1670e3c0e7c3e6717b90e7 | exact |
| covariates | 08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7 | exact, corrected geography artifact 16132337585 |
| wcvp | 271441009365279780e5c2e3e220a9bc176e98fcfeceaa2a474a6ae55b706f3f | exact |
| mapping | e28351c297ab1ca7416b50b55a99fafd2c5d4ab6c8b984761fe987e0a57953b3 | exact |
| config | b20a672f9a23463f21d1be6d713c5550ced69cc303d620f49fb1f54871d1e9a7 | exact CRLF reconstruction in local copy |

All seven checks match the [frozen H1 manifest](../results/h1_final_traitwise_t_20261004/manifest.json), including the actual manifest from the rerun. The three original model modules have identical Git blob SHAs at the October 4 source commit `a7b19298dc0bf5ff00aff651913037ac1dfaff81` and the current parent:

- `chapter1_h1_traitwise.py`: 2443165673f03c2b3aa447615473f082929692ee
- `chapter1_all_data_probability.py`: 9ce9ad14a275467844c7c997cea5cb4ea914a183
- `chapter1_wcvp_native_compatibility.py`: 956c2e024ae60379ce1acc8ab1ea38942c75b59a

The [public-code-only bundle](https://github.com/zuizui0223/island/actions/runs/47988912379/artifacts/16135986533), CI SUCCESS, was downloaded, both ZIP CRCs and all allowlisted file hashes verified locally. The other three frozen result CSVs recovered from the previous private selected-results backup were verified against the unchanged science selector. All four scope reference CSVs and the full combined reference are hash-pinned. No protected input was used or uploaded in CI.

## Actual independent local diagnostic replay

Run the original module CLI (not an altered optimizer or relaxed numerical guard) on all four scopes, with single-thread BLAS. The available offline environment was Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and pandas 2.2.3, rather than the recorded Python 3.12.14 / NumPy 2.3.5 / SciPy 1.18.1. Network DNS was unavailable, so the exact original runtime could not be installed. This is an explicitly cross-runtime diagnostic, not a pass of the strict replay command.

All 112 model keys and island/species trial counts match the frozen references. WCVP construction matches every manifest count exactly: 1,039,757 original rows; 362,789 compatibility upgrades on 2,281 islands; final 513,320 regional-native-compatible rows and 2,372 islands. The native interpretation is still regional compatibility, not exact island nativeness.

| Scope | Converged | Nominal P < .05 among converged | Frozen nominal support | Rows with all 7 numeric fields within existing tolerance |
|---|---:|---:|---:|---:|
| Broad All | 28/28 | 17 | 17 | 26 |
| Broad Direct | 28/28 | 15 | 15 | 24 |
| WCVP All | 27/28 | 10 | 10 | 22 |
| WCVP Direct | 28/28 | 11 | 11 | 21 |
| Total | 111/112 | 53 | 53 | 93 |

All 111 converged coefficients have the frozen sign and nominal decision. Maximum absolute coefficient difference among converged models = 4.5266608357033555e-6; maximum P-value difference = 5.874027781130331e-5. The existing comparison tolerance rtol=1e-5, atol=1e-7 was not relaxed: 93/112 slots pass all seven numerical fields; 18 converged slots do not. The missing one is WCVP All, northern high latitude, generalized_form; optimizer message ABNORMAL after retry (frozen beta=0.062757209425346, p=0.0573129537205402, nominally unsupported). Do not impute this estimate or treat a failure as a confirmed null. The exact source/runtime dependence of the numerical discrepancy remains unisolated.

### Key biological readback

All four self-compatibility coefficients in broad All and WCVP All retain positive sign and nominal P<0.05.

| Region | Broad All beta | Broad All p | WCVP All beta | WCVP All p |
|---|---:|---:|---:|---:|
| Northern midlatitude | 0.056058264 | 0.005685331 | 0.078650735 | 0.005719585 |
| Northern high latitude | 0.116912424 | 0.006709505 | 0.144240424 | 0.009288927 |
| Tropical | 0.111105110 | 0.018116567 | 0.135098591 | 0.009810112 |
| Southern extratropical | 0.176063691 | 0.011233455 | 0.399446570 | 0.001012481 |

Broad and WCVP Direct SC reproduce the positive estimates in all four regions, with the northern midlatitude nominal result unsupported as before. No new biology, no independent source replication, no replacement of original estimates. The cross-runtime run supports stability of the principal qualitative result; the strict environment/numeric certification remains pending.

The aggregate-only local diagnostic receipt SHA-256 is `607aea7cc5e6d1b7b630738f929e3a556350a0a1db577f5433c5d2f5e7c745e6`. A compact transcription is provided in [H1 restore and replay summary](ARTICLE_A_H1_RESTORE_REPLAY_SUMMARY_20261208.json); neither the private model-input archive nor the full local replay output is released.

## Consequence for the manuscript and next action

The verified 7 December Word/PDF, its exact source files and scientific/editorial selectors are immutable provenance. The author-review correction docket is [here](ARTICLE_A_H1_DATA_AVAILABILITY_CORRECTIONS_20261208.md). Correct the present-tense WCVP missing-input disclosure in the next approved manuscript revision; retain statements that inputs were unavailable during earlier extensions. Do not claim that those extensions were rerun. The active [editorial inquiry](../submission/prsb_current/DATA_ACCESS_GATE.md) now distinguishes input recovery from reviewer rights and strict refit.

Reproduce the original numerical environment privately and rerun the unchanged 112-model CLI once, comparing all four 28-key scopes using the same numeric tolerance. Do not keep fitting in the alternate environment or change the tolerance to manufacture a pass. No source-specific permission, anonymous reviewer access, original-input replay of all H2–H4 extensions, author approval, journal-length confirmation or submission follows from this work.


## Later 8 December checkpoint

The [recorded-version replay and boundary diagnosis](ARTICLE_A_H1_RECORDED_VERSION_DIAGNOSIS_20261208.md) completes the attempted numerical-version restoration above. Python, NumPy and SciPy versions match exactly, but the strict result remains 111/112 converged and 93/112 all-field passes. All 19 nonpassing slots hit the log-concentration upper bound. Do not repeat the same unchanged Linux run. Original OS/BLAS and unrecorded dependencies are unverified. This is a numerical diagnosis, not a changed scientific result.
