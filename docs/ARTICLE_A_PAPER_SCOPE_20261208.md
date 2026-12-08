# Article A — publication scope and author handoff (8 December 2026)

> **Current revised text:** [main](../submission/prsb_current/article_a_pollinator_reassembly/MANUSCRIPT_POLLINATOR_FOCUSED_20261208.md) (blob 820050668514d3f87e4da229d96f0986e6df88f0); [SI](../submission/prsb_current/article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261208.md) (blob 509ddf38fd725e14b029aaffbb303284a41cddc3). [Revision handoff](ARTICLE_A_REPRODUCIBILITY_REVISION_HANDOFF_20261208.md). The following original package is retained as provenance; do not pair its Word/PDF with the revised Markdown.


**Purpose:** make island the single-publication workspace for Article A, without altering the scientific lock or journal choice. The 8 December reproducibility revision is the current author-review reading route; the exact 7 December package below is its immutable parent. It is not an author-approved final manuscript or a submission instruction.

## Verified 7 December parent (historical)

- Main: [focused manuscript](../submission/prsb_current/article_a_pollinator_reassembly/MANUSCRIPT_POLLINATOR_FOCUSED_20261207.md), blob `5d2957055c76ed9520497b13097eff81d7577786`.
- SI: [focused supplement](../submission/prsb_current/article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261207.md), blob `7eb9044cdfcfcd2a47703ff4f306d46eafb51e5b`.
- [PR382](https://github.com/zuizui0223/island/pull/382), now merged, and verified [run 47774068840](https://github.com/zuizui0223/island/actions/runs/47774068840), head `1a1b0c4f65381daab024869f87a93c99a4b2ff08`. [Package](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16038533940), [independent readback](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16038849260), [page QA](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16039616528). Reported verification: 60 manifest files; 16 retained parent CSVs; 17+33 pages; 4,853 body and 182 abstract words; 35 references; six main/ten SI figure PDFs; zero automated page flags. This handoff read the committed manuscripts and prior receipts and confirmed the run succeeded; it did not independently download or rerender the package.
- Earlier verified PR377 package (run 47579752353, artifact 15957901264) and the separate 7 December text-only revision remain alternative/provenance sources. Do not mix versions of text, figures or supplement.
- Science remains `config/chapter1_submission_current.json` (blob `8d284752eddcc01dfa2a979797d08388f98bef82`); editorial target remains PRSB under `config/chapter1_editorial_target.json`. No new result selection.

## Results-to-paper decisions

The main text already presents the four complementary tests. Keep all estimated and unsupported results; the central positive result is recurrence of SC associations plus additional floral organization, not a universal causal syndrome.

| Evidence | Decision for Article A |
|---|---|
| H1: SC positive in 4/4 broad All and WCVP-compatible All strata | Lead with recurrent compatibility, not universal autonomous reproduction. The 28 individual tests are nominal and post-result; matched-carrier family recurrence comparison is unsupported (0/6 estimable). |
| H2: conditional accessibility and tropical architecture | Retain the positive primary contrasts (north-high and tropical All) with tropical ordinary Direct-only q=.1267, High-only joint contrast failure, native support limits and genus/reference sensitivities. The +4.018 pp covariance difference is +4.057 between genera and −0.039 within; not the +10.989 pp joint-prevalence difference or a mediation coefficient. |
| H3a/b: GloPL | Retain two geographic gradients and exact-species functional correspondence. Autonomy beta −.44492 (p=4.85e−8), SC −.11885 (p=.1502); these are not a direct difference test. Retain unsupported moderation and joint support failure (32 global/8 tropical matched species). |
| H4: matched bee richness | Retain as retrospective partial correspondence with prior published upstream richness gradient. North richness–shallow/open coefficient −.047819 (Holm=.041489), SC-adjusted −.044626 (Holm=.048682); tropical/direct regional and same-roster marginal distance–depth unsupported. No measured service, causal loss, or Bombus specificity. |

Baker's law, selfing syndrome and pollination syndromes should remain distinct interpretations. Recorded island assemblages do not identify historical selection, and contemporary limitation may itself depend on present traits. Do not equate general floral accessibility with the atomic tube endpoint.

## December 8 mechanism checkpoint — not part of the paper

Read [PR385](https://github.com/zuizui0223/island/pull/385) at `5f07873a2374a3b7edc26d0f4c519d7730d689bb`:

- [Independent-function gate](https://github.com/zuizui0223/island/blob/5f07873a2374a3b7edc26d0f4c519d7730d689bb/research/last_pollination_function_20261208/FINAL_GATE_RESULT.md): Page within-context noncrop upper bound 31 plants/12 studies; Rodger after conservative dependence exclusions only 13 autonomy-absent taxa (12 with exact normalized-value agreement), below the fixed 15-per-state minimum. No outcome fit for those candidate contrasts.
- [Three-treatment adjudication](https://github.com/zuizui0223/island/blob/5f07873a2374a3b7edc26d0f4c519d7730d689bb/research/last_pollination_function_20261208/ORIGINAL_STUDY_ADJUDICATION_RESULT.md): one verified incompatible study leaves at most 29 study keys versus floor 30; no fit.
- [Compiled pollen-vector SC diagnostic](https://github.com/zuizui0223/island/blob/5f07873a2374a3b7edc26d0f4c519d7730d689bb/research/last_pollination_function_20261208/COMPILED_VECTOR_SC_RESULT.md): exploratory private local fit, 1,280 islands, all four paired animal-minus-wind slopes negative, all primary Holm4=.81217. Mostly between-genus mode differences and unresolved species-level mode provenance; some sensitivities positive for a wind-over-animal contrast do not rescue the primary. Independent standard parser replay not verified. No claim of equality or causal specificity.

Keep the branch separate and all adverse evidence; its own pre-outcome/rights rules control any continuation. These are not grounds to delay Article A's author review or promote an unverified mechanism. Do not perform new same-source significance searches or rebuild unchanged packages.

## Scope of the repository

Article A owns H1–H4 and specific reproductive-conditioned, source-relative and depth–symmetry isolation comparisons. [7 December allocation](../submission/prsb_current/article_a_pollinator_reassembly/PUBLICATION_REALLOCATION_20261207.md) assigns the general six-pair matched-marginal prediction family and repertoire/rare-profile endpoints to island-B (including negative slots). B's active analysis and manuscript now live in island-B; this repository retains protected own-data custody and exact historical replay provenance only. See [8 December code handoff](ARTICLE_B_CODE_HANDOFF_20261208.md). No new B manuscript or routine B analysis in island. FD external-source-only network work and izu-core mechanism experiments are separate. Retain all historical files and manifests without treating them as current publication routes. Do not transfer protected data, join keys, or permissions.

## Submission-critical work (in order)

1. Author-led scientific and prose review of the focused manuscript/SI and all six main figures, including the H3/H4 crosswalk, evidence ceilings, and explicit acceptance or removal of the retrospective animal-side section. Technical receipts are not author approval.
2. Resolve source-specific redistribution and reviewer access. Cleared derivative 46,274/222,688 cells; reproductive 1,382/48,497; 176,413 pending rights review and one semantic review. The exact H1 WCVP/TDWG inputs are now recovered; the recorded-version H1 replay was attempted and did not pass; document the boundary diagnosis and pursue lawful access review rather than repeat the same run. Review Marshall deposit citation and permission. Obtain prior editorial agreement for restrictions rather than asserting request-only reproducibility.
3. Confirm current journal-specific length/files, final anonymous Word, citation context, reviewer access, genuine author revision and accurate AI-use declaration; confirm companion-work overlap, author metadata and approval.
4. Render and independently verify only after substantive author-approved changes. Submission and any release require actual authorization; no external correspondence, deposit or submission is implied here.

The original author-review gates, frozen selector, results and publication history are unchanged. This handoff adds routing and a concrete decision checklist, not a scientific fit.


## 8 December — separately verifiable broad H1 route

The [partial broad H1 replay guide](ARTICLE_A_BROAD_H1_REPLAY_20261208.md) separates the 56 broad All/Direct slots from the missing WCVP/TDWG inputs. The local script defaults to hash verification only and requires explicit opt-in to replay with authorised exact inputs. It does not certify full H1 replay, data rights or any new result.


## 8 December — exact H1 input recovery and full cross-runtime diagnostic

[Actual replay receipt](ARTICLE_A_H1_RESTORE_AND_REPLAY_20261208.md): all seven input hashes, original model code and all fixed model keys/sample counts match; 111/112 converged, 93/112 within the existing all-field tolerance. The strict original-runtime numerical replay remains open. [Factual manuscript correction docket](ARTICLE_A_H1_DATA_AVAILABILITY_CORRECTIONS_20261208.md) preserves the verified package. Earlier missing-input statements are historical; no permissions or new manuscript approval.


## 8 December — recorded-version replay completed, strict gate not passed

[Numerical diagnosis](ARTICLE_A_H1_RECORDED_VERSION_DIAGNOSIS_20261208.md): exact recorded Python/NumPy/SciPy versions and all seven inputs; 111/112 convergence, 93/112 strict tolerance, zero sign/nominal-decision changes among converged fits. All 19 nonpassing slots reach log(kappa)=12; four fixed controls do not. Stop identical reruns. The author-review candidate must distinguish qualitative stability from strict numeric reproduction; source rights, reviewer access and human approval remain open.


## Completed H1 boundary sensitivity

[Fixed-family result](../research/h1_boundary_sensitivity_20261208/README.md): 112/112 acceptance, no sign or nominal decision changes. 26 active upper faces, 101 solver-success flags and 11 non-progress flags accepted by fixed score/KKT/curvature rules. Retrospective conditional sensitivity only; strict historical replay failed. Stop further H1 fits; prioritize source-specific permissions and author review.
