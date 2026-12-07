# Chapter 1 and fd companion studies — author review note, 1 December 2026

**Author-only planning material. Not manuscript text, not an addition to the anonymous PRSB package.**

## Confirmed separation

Chapter 1 asks how insular reproductive and floral assemblage composition varies geographically and how contemporary pollen limitation relates to the measured traits. Its animal-range and own-flora tests belong to island. Maintain the selected PRSB author-editing Supplementary Information S12.3 (PR #372, head e732278b091150f483ebb575dbfe422ba3752180) and associated archive. The bird, bat, and Bombus checks are retained because they constrain interpretation of H3/H4; they are not a demonstration of actual absence, historical selection, or genus-independent floral–guild matching. Do not migrate them to fd, repeat the same evidence as a second paper, weaken eligibility/correction gates, or remove the adverse results.

fd Paper 1 addresses recorded bee visitor morphology across spatial taxon turnover using EuPPollNet, EuPollTrait and separately sourced Zurich individual measurements. Current working manuscript (fd #92, single-paper decision commit 079e1b42bcd1a0388bb69023923e292e38f4a845): https://github.com/zuizui0223/fd/blob/079e1b42bcd1a0388bb69023923e292e38f4a845/docs/EXTERNAL_BEE_INTEGRATED_MANUSCRIPT_20261201.md . Source-first routing note: https://github.com/zuizui0223/fd/blob/9eddfbdeec93333e739996201db81414f302494c/docs/FD_ISLAND_COMPANION_PAPER_BOUNDARY_20261201.md . This is an unpublished AI-assisted working draft; not an established literature citation, not an independent test of H3/H4. The author subsequently clarified that fd should produce ONE manuscript. External island-network feasibility work is deferred (#85 did not meet the island/mainland support gate), not a second active manuscript. No own-flora S12 mixed analyses enter fd.

## Author-led cross-reference proposal

At the end of the Chapter 1 Discussion paragraph linking H1–H2 and H3–H4, the author may consider the following idea after reading the companion study and verifying the source and citation status:

> A separately sourced analysis of European visitation networks and measured bee morphology found plant-associated morphological alignment across geographic visitor turnover and limited nearest-size coverage of recorded bumblebee morphologies. This provides a plausible context for the functional specificity of visitors, rather than direct evidence that island pollinator loss produced the assemblage patterns examined here.

An optional reciprocal discussion sentence remains in author-only planning notes; the unresolved companion citation was removed from the fd working manuscript so its submission need not wait for Chapter 1. It does not claim the island results demonstrate a consequence of Bombus loss. The cross-reference cannot raise the inference ceiling of H3/H4: fd's nearest-size result is conditional on focal Bombus going unrecorded, the general upper-tail hypothesis failed, rebuilt non-Bombus networks were not supported on the primary sample, and measured morphology did not improve Zurich reproductive prediction. Do not use “bumblebees cannot be replaced,” “independent validation of pollen limitation,” or “island syndrome caused by Bombus absence.” Context, not causal mechanism confirmation.

## Source-overlap caveat

S12.3 also contains the pre-existing EuPPollNet all-bee hypothetical-removal result (76 networks / 11 islands / four blocks). That endpoint differs from the fd species-level ITD and reciprocal matching endpoints, but both may use the same external network database. The source-overlap audit between Zurich and European networks in fd does NOT establish absence of overlap with S12. Therefore the main ecological questions, own-flora inputs and estimands are separate; all input records across both papers are not certified disjoint. Do not describe the existing all-bee removal result as independent support of fd, do not duplicate the same numerical claim across articles, and audit the exact source cohorts before making an absolute non-overlap claim.

## Editorial handling

No numbered citation inserted until actual publication/preprint metadata or journal-permitted treatment of unpublished work is confirmed. No repository link or identifying companion-paper reference automatically enters the anonymous package. Keep this proposal in author-only documentation pending author-led review and both papers' publication status. The locked scientific selector, S12/SI, active PRSB manuscript, tables, data-access gate, AI-use documentation and source permissions remain unchanged. No new model, transfer, journal submission or email.

**Single-fd-paper clarification (1 December 2026):** retain Chapter 1 and S12 unchanged. The existing visitor-morphology manuscript is the only active fd submission plan; no second island-network paper is scheduled. Optional cross-references must not make either manuscript dependent on the other's publication. See fd's [single-manuscript submission plan](https://github.com/zuizui0223/fd/blob/079e1b42bcd1a0388bb69023923e292e38f4a845/docs/FD_SINGLE_MANUSCRIPT_SUBMISSION_PLAN_20261201.md). No change to empirical inputs, selected results or PRSB text.

## Verified external-only counterpart and disposition (1 December 2026)

The source-first registry's legacy-023 through legacy-027 retain own biological inputs or own-cohort ancestry; legacy-022 (H3, GloPL plus geography) is the explicit frozen supporting-evidence exception. Do not route by the name of a historical repository or a final outcome column alone. In particular, legacy-024's 76-network, 11-island, four-block median excess disconnection (+9.36 percentage points) uses the 928 own-trait-complete island cohort at selection, even though the link-removal outcome uses publisher data. It stays in island S12.3.

The corresponding external-only analysis already exists in fd #84. It uses the publisher EuPPollNet v1.3.0 interaction and metadata files and independently retrieved GSHHG 2.3.7 polygon geography, not the own island roster, trait ledger or derived outcome selection. Original code: [external_euppollnet_bee_loss.py](https://github.com/zuizui0223/fd/blob/935286ba2f3a70b33cdb5866eeb13e7749e6e499/scripts/external_euppollnet_bee_loss.py); [corrected evidence note](https://github.com/zuizui0223/fd/blob/ea385ef3330277551b8fbe1d4920d6d3c4d9e0e0/docs/EXTERNAL_EUPPOLLNET_BEE_LOSS_20261128.md). The corrected run 46103625006 (job 140851383813) passed, including four outcome-blind geographic controls. The invalid earlier area classification is not reused.

| External-only geographic class | Network-site-year units | Studies | Network-equal mean excess disconnection |
|---|---:|---:|---:|
| Island | 47 | 4 | +0.046528459833672736 |
| Continent | 125 | 12 | +0.06477987015678763 |

Same-plant × study × year matched units, species, studies and matched island landmasses: all zero. Primary support gate false; primary supported false. The above values are unmatched descriptive proportions, not an island-minus-mainland effect. The original mixed median and external network-equal mean also differ in eligibility, grouping, and null implementation. Do not compare them as a direct replication or sum them as evidence.

Actual [fd artifact 15246627386](https://github.com/zuizui0223/fd/actions/runs/46103625006/artifacts/15246627386) downloaded and checked on 1 December: ZIP SHA256 d527d8a1885db83ab27e2b321a522258de13f1a729b12e9a1c1ac8a6a1da3270; CRC passed; sole member bee_loss.json SHA256 42be914559e948e75a50a47fc0c28ed655c2b0f94580e35523f49ad946fccc19. Network counts, values, source pins and failed support match the verified job log. This is archive verification, not a new biological refit or an exact cross-paper source-disjointness audit.

**Disposition:** no duplicated transfer or new bee-loss run needed. Retain the mixed analysis and its unsupported tests in island; retain the independently selected external analysis in fd's evidence archive, outside the active single visitor-morphology manuscript unless a specific author-reviewed role is justified. External source lineage alone does not imply manuscript relevance. No second fd paper is commissioned. No deletion of legacy evidence, raw-data copy, selector change, new biological fit, change to the PRSB manuscript/SI, journal submission or release authorization.


## Scientific role alignment (1 December 2026)

The README now describes island as the plant-side programme, FD as the visitor-side complementary manuscript, izu-core as a proposed theoretical bridge and Izu fieldwork as proposed empirical integration. The source-first routing contract and GloPL H3 exception remain unchanged. This is a scientific emphasis, not a new data-ownership rule. The one general FD manuscript has advanced to author review in [FD #93](https://github.com/zuizui0223/fd/pull/93), including the measured Zurich and hummingbird benchmark cases. The registered [FD inter-island feasibility census #94](https://github.com/zuizui0223/fd/blob/e40ee15b07be6fd4caa4a15b4b675188f48a5510/docs/FD_ISLAND_EXTENSION_DECISION_20261201.md) failed before outcome estimation: validation contained zero exact same-plant inter-island pairs within study-year; discovery had 35 candidates from one source group. No direct island effect is estimated. The Caribbean finite-network example concerns identifiability, not island floral evolution. See the [paired FD roles note](https://github.com/zuizui0223/fd/blob/673286ffc95e00368923bfec525365f81c87a092/docs/FD_ISLAND_DISSERTATION_ROLES_20261201.md).

Connect the papers in the dissertation synthesis as complementary observations and predictions, not as an empirically confirmed causal chain or independent replication. A possible second plant-side paper is an unresolved author decision requiring a nonduplicated claim/estimand audit. Keep the current PRSB target, H1–H4 selector, S12 mixed-source evidence, all data/analysis files and manuscript text unchanged. No new fit, migration, submission or source-overlap certification.


## Plant-side publication scope review (1 December 2026)

[Evidence and publication-overlap audit](CHAPTER1_PLANT_SIDE_PUBLICATION_SCOPE_REVIEW_20261201.md) compares the current focused PRSB manuscript/SI at c3b67982346d3dffd385665d236ccc6cac82b52c with a hypothetical second plant-side article. Recommendation: retain H1–H4 together and do not split the same syndrome results. The possible distinct question is prediction of joint floral composition conditional on identical marginals, with composition skill separated from geographic transport. S13 already appears in the current focused Results/SI and is not a ready nonoverlapping headline. A second paper would require author-approved claim allocation, prior-art and source review, and additional focused validation before submission. No second paper has been selected; no new biological model, source transfer, changes to the selected manuscript or result locks.
