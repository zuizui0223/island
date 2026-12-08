# H1 conditional boundary-aware sensitivity — actual result, 8 December 2026

**All 112 slots passed the fixed numerical acceptance criteria; 0 sign changes, 0 nominal decision changes.** This is a retrospective same-data sensitivity, not a successful strict replay of the frozen primary model, new biological evidence, or a replacement estimate. [Protocol fixed before execution](../../docs/ARTICLE_A_H1_BOUNDARY_SENSITIVITY_PROTOCOL_20261208.md), commit 90abf629f48791235b03a42b444d0aaf73b54853.

## Verified execution

Privately restored the same seven exact inputs and five frozen result CSVs, verified all three original model-module Git blobs and exact WCVP coverage, and ran with Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 2.2.3 on Linux x86_64 (glibc 2.41). All 112 keys and island/trial counts match. Synthetic score/Hessian checks (interior and fixed upper face) and direct sandwich calculation passed. The original bounded optimizer initialized every slot; active upper/lower faces fixed from the initial concentration, not from the outcomes of alternative tests. The root solver and analytic Hessian retained the original likelihood, covariates, cluster labels and concentration bound; the sandwich dimension is the number of free coordinates. No lower-face fits.

| Scope | Accepted | Upper face | Interior | Frozen → sensitivity nominal support |
|---|---:|---:|---:|---:|
| Broad All | 28 | 5 | 23 | 17 → 17 |
| WCVP All | 28 | 7 | 21 | 10 → 10 |
| Broad Direct | 28 | 6 | 22 | 15 → 15 |
| WCVP Direct | 28 | 8 | 20 | 11 → 11 |
| Total | 112 | 26 | 86 | 53 → 53 |

Upper bound: 21/28 northern-high-latitude slots, 5/28 southern-extratropical, 0/28 northern-midlatitude, 0/28 tropical. For all 112, projected score infinity norm per island ≤ 5.421e−12 (fixed tolerance 1e−8), active Hessian positive definite, fixed face/interior and KKT conditions satisfied. **101/112 root success flags; 11/112 status 5 (no progress), all at upper bound.** As prospectively fixed within this sensitivity, acceptance rests on score/KKT and local curvature, not flags alone. This demonstrates local stationary solutions, not proof of a unique global maximum or unconditional post-selection inference. No failed slots under the fixed rule.

Maximum absolute slope difference from frozen = 5.20150881215542e−6; maximum absolute P difference = 0.0018175305902073668; maximum relative SE difference = 0.0053264426260597325 (0.533%). Upper-face active Hessian condition numbers 25.35–272.70; interior 24.15–119866.16. These compare different free-coordinate dimensions, not identical matrices. The previously nonconvergent WCVP All northern-high generalized_form slot (234 islands) now satisfies the fixed active-face criteria: beta 0.0627574376588219, SE 0.0322383996994289, 95% CI [−0.0018766621828911, 0.127391537500535], nominal P 0.0567844795887138; frozen beta 0.062757209425346, P 0.0573129537205402. Original optimizer failure and root status 5 retained; projected score 2.4242953323828764e−12, active condition 228.6543567. Neither fit implies a biological null.

Self-compatibility remains positive in all 16 evidence/region/flora slots, with nominal P<.05 in all eight Broad All/WCVP All slots and six of eight Direct slots (both northern-midlatitude Direct slots unsupported). No new claim about universal selfing, causation, formal regional differences or familywise significance. Floral heterogeneity remains the same.

## Files and local replay

- [Exact executed script](h1_boundary_sensitivity.py), Git blob c688338fa45a7e22c96b819b13d5b7cb487a4a70; SHA256 4d4b7dc717e7675ef974c76a28077af033c62b725cfe15fa9eb6801e99c7fa96. Synthetic checks executed within the same actual script. The rounded aggregate readback `boundary_sensitivity_readback.csv` contains 112 fixed keys, status, face, root status, coefficient, SE, p, projected score and active Hessian condition. Numeric precision is explicitly rounded; original local output SHA256 7bc6a6b13f7f5192a2f6253d808e298a34664886c4cc1d6c4149c1237cbc7e4a; local summary SHA256 b0242ee2592f5954ccce9f63839c72ee8ebb0bad0f29cf6f38dc79ccf17938e5. No species, island IDs or private input rows released. 
- Run only with authorized exact private input files in a directory named by the manifest; use the runtime described in the prior [diagnosis](../../docs/ARTICLE_A_H1_RECORDED_VERSION_DIAGNOSIS_20261208.md). From a full checkout: set PYTHONPATH to src, OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1; invoke `python research/h1_boundary_sensitivity_20261208/h1_boundary_sensitivity.py --repo . --inputs /private/restored_inputs --output /private/new_boundary_sensitivity`. The script checks hashes, version, coverage and fixed roster; output must not exist and must be outside the repo. Do not run on protected inputs in public CI.
- The [rounded readback](boundary_sensitivity_readback.csv) is a separate audit, never a replacement scientific table. Frozen primary strict numerical gate remains failed (111/112 convergence, 93/112 all-field comparisons). Conditional inference at selected concentration bounds ignores uncertainty in selecting the face, so it is a robustness check only. Original OS and unrecorded dependencies remain unverified.

## Proposed author-review addition (not inserted into frozen manuscript)

"A retrospective numerical sensitivity addressed the active concentration constraint in the beta-binomial models. We retained the original likelihood, island counts, covariates and spatial blocks, solved the score equations with analytic curvature on the designated free coordinates, and used finite-cluster t inference conditional on the selected face. All 112 model slots satisfied the fixed projected-score, curvature and boundary criteria (101 solver success flags; 11 non-progress flags with small residuals). Twenty-six reached the upper concentration bound. No coefficient sign or nominal significance decision differed from the frozen results. This sensitivity does not establish unconditional coverage at a selected boundary or strict numerical reproduction of the original fit."

**Stop:** no new H1 fit or promotion needed for the current author review. Complete source rights and reviewer access next; strict historical numerical failure remains disclosed. No author approval, package regeneration, source-data sharing or submission.
