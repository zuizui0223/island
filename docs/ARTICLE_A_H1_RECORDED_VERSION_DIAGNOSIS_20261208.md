# Article A — recorded-version H1 replay and dispersion-boundary diagnosis (8 December 2026)

**Decision: all seven original inputs and the three recorded numerical package versions are now matched, but strict H1 numerical replay did not pass.** Do not repeat the same solver run, relax the frozen comparison, or promote a replacement scientific result. The central qualitative H1 findings are stable among the 111 converged models. The original estimates and 7 December review package remain unchanged.

## 1. Actual offline environment recovery

- [Runtime-only workflow 48004169648](https://github.com/zuizui0223/island/actions/runs/48004169648), SUCCESS at `5d5828c83bc1d5a91e307c3a047da5fd5edcdbea`. No repository checkout, protected rows or biological analysis in the workflow. It packages the interpreter and installed public dependencies only.
- Manifest artifact 16142309173; runtime parts 16142438769, 16143085481, 16143126086, 16143036507. Downloaded each exact ZIP; all CRCs and four part SHA-256s passed. Reassembled runtime.tar.gz: 116,378,074 bytes, SHA-256 `cb37cbecc9ad176ec3adcdfa36d68032bc461bf74803dbf6994ebadb61624543`. Runtime receipt SHA-256 `2f682d866bf3054b2f01ee830f9a6b56774b81c48c6fed28bbec8684d9b934bc`.
- Actual local imports Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1 exactly match the original H1 manifest; pandas 2.2.3 is the diagnostic choice, not an established original dependency version. Linux x86_64, glibc 2.41; single-thread BLAS. Original OS/BLAS, pandas and other unrecorded dependencies are not certified identical.
- Independently reconstructed all seven input files and verified every SHA-256, all five frozen result CSVs against the science selector, and three original model modules against the public-code-only receipt. Ran the unchanged full CLI, not a modified optimiser. New local fit manifest SHA-256 `64a0b5a35e3c3c295a679b531c0a3d7515c88c6f6a2b7f5798126a7fc8f87fc6`. No protected data released or sent to CI.

## 2. Full numerical replay outcome

All 112 model keys, island/trial counts and WCVP coverage counters match. Both combined CSVs agree with their four respective scope tables. Check the same eight discrete fields and seven finite numeric fields as the broad replay guard, with rtol=1e-5, atol=1e-7 unchanged. The combined reference and four separate frozen references are SHA-256-verified before comparison.

| Scope | Converged | All seven numeric and discrete checks passed | Nominal support among converged | Frozen nominal support |
|---|---:|---:|---:|---:|
| Broad All | 28 | 26 | 17 | 17 |
| Broad Direct | 28 | 24 | 15 | 15 |
| WCVP All | 27 | 22 | 10 | 10 |
| WCVP Direct | 28 | 21 | 11 | 11 |
| Total | 111/112 | 93/112 | 53 | 53 |

No sign or nominal P<.05 decision changed among the 111 converged models. Max absolute difference of coefficient 4.5266608357033555e-6; P-value 5.874027781130331e-5. All 19 nonpassing slots are the same slots as the earlier diagnostic count, with 16 northern-high-latitude and three southern-extratropical slots. The WCVP All northern-high generalized_form slot still returns ABNORMAL after retry. Its frozen estimate 0.062757209425346 and p=0.0573129537205402 remain historical reported values, not a successful reproduced null. The local full comparator receipt SHA-256 is `5692a4c771634c8abecd9bb21ab56f0680c03fa0e1488580a801d18600387245`.

## 3. Bounded numerical diagnosis, not another biological analysis

Instead of searching for a successful fit or changing the scientific model, instrumented the original solver on the 19 nonpassing slots and four controls fixed as the first context/first endpoint in each of the four scopes (northern-midlatitude self-compatibility). Captured the same optimizer state; evaluated the original numerical Hessian and its sensitivity to multiplying the existing central-difference step by 0.1 or 10 at the **same** state. No replacement coefficients or alternative inferential rule.

The frozen beta-binomial code constrains log(kappa) to [-6, 12], clips that quantity inside the log-likelihood/score function, and uses a central-difference Hessian of the score followed by a pseudoinverse. At the upper bound, a central difference crosses a clipping boundary. This does not estimate a smooth unconstrained derivative in that coordinate. The concentration is exp(12), near the binomial limit, so weak identification of concentration and cancellation in derivatives are plausible contributors.

| Diagnostic | 19 nonpassing slots | Four fixed controls |
|---|---:|---:|
| log(kappa) at upper bound | 19/19 | 0/4 |
| Condition number, original-step Hessian (min–max) | 418,237–15,374,660 | 125–988 |
| Max relative SE span across three steps | 0.07846% | 0.00000328% |
| Median relative SE span | 0.00567% | 0.000000684% |

The failed model has 234 fitted islands, log(kappa)=12, projected gradient infinity norm 0.0021688567, original-step Hessian condition number 1,429,655, and terminates ABNORMAL after 35 iterations in the recorded-version environment. Numerical SE evaluations at its nonconverged point are diagnostic only, never a valid inference. For the 22 **converged** audited slots (18 mismatches + 4 controls), recomputing the nominal decision at the three same-state SE values changes 0/22; the max absolute p deviation from the original-step value is 0.0001943. This is targeted sensitivity, not an all-model boundary census or a formal test that boundary membership causes the discrepancies. The original OS and unrecorded dependencies are still not isolated. Diagnostic receipt SHA-256 `9770d7d8750c9b3eca8386d1de06ae9c9c537377d567e3232f60d219ae678654`.

## 4. Manuscript and stop rule

- The recovered inputs and recorded-version attempt are now documented. Do not claim strict numeric reproduction. The current evidence supports the same nominal qualitative decisions among converged fits, not a new independent ecological replication.
- The boundary finding identifies a specific numerical vulnerability, not a biological null or a justification for changing H1 post hoc. Any future boundary-aware inferential method would be an explicitly labelled sensitivity with fixed complete-family rules, not the current frozen result. No promotion without author decision and verification.
- Stop repeating the unchanged Linux run. A future exact original OS/BLAS/dependency restoration is a separate possibility if actual evidence becomes available; it is not a prerequisite to updating the current author-review limitations.
- Update the author-review data availability correction and unsent editorial enquiry. No rights clearance, reviewer access, H2–H4 rerun, new journal approval, submission, or public deposit. The 7 December manuscript and SI and both selectors are unchanged.

[Compact numerical receipt](ARTICLE_A_H1_RECORDED_VERSION_SUMMARY_20261208.json) records the locally executed comparison and diagnostic in aggregate form only; the full private work directory and raw observations are not published.


## Completed follow-up

The [pre-specified retrospective active-face sensitivity](../research/h1_boundary_sensitivity_20261208/README.md) has now run across all 112 frozen slots with zero sign or nominal decision changes. All pass the separate numerical criteria, including 11 non-progress flags. Do not reinterpret this as strict historical replay success. No further H1 fits for current submission preparation.
