# Proceedings B focused author-editing candidate

Status: separate AI-assisted author-editing candidate, not approved for submission. Full corrected PRSB manuscript and SI remain immutable as the comparative baseline (render 46442864480, artifact 15390042463). Active journal and frozen scientific selector unchanged.

## Reason for the focused candidate

The purposive review of 18 Proceedings B and six other closely relevant published articles suggests that one biological contrast should lead, rather than many secondary endpoints competing for attention. The proposed question is whether recurrent reproductive filtering implies a single floral phenotype. Established Baker-law and island-colonisation results are not claimed as newly discovered theory. The central empirical finding is recurrent positive self-compatibility associations in four geographic regions, alongside geographically contingent floral composition and complementary pollen-limitation associations. A stronger family-level recurrence difference, historical evolutionary mechanism or causal buffering is not established.

## Concrete changes

- Proposed title: Recurrent self-compatibility and region-dependent floral composition along island isolation gradients.
- Unstructured abstract 165 words (previously 182); main text 4,029 words (previously 4,865).
- Retain the original H1–H4 core numerical paragraphs and explicit qualifications. Additional candidate-mainland and depth-conditioned symmetry findings illustrate trait combinations rather than becoming a second main claim. Matched-profile prediction is a secondary result.
- Thirteen condensed/relocated paragraphs (four Methods, seven Results, two Discussion) retained verbatim in Appendix S15. No deletion of the corresponding adverse, unsupported or insufficient-support results. Complete S1–S14, 34 references, data-access statement, 22 empirical aggregate tables, 103 GBIF DOI roster, six main and eight supplementary figures retained. The focus plan explicitly records every replacement and relocation. No biological fit or new significance screening.
- Four primary visual anchors: Figure 1 (scope and data), Figure 4 (traitwise isolation associations), Figure 5 (reproductive-conditioned associations), Figure 6 (contemporary pollen limitation and exact-species functional associations). Figures 2 and 3 remain in the working package as methodological/conceptual support. Figure numbering and PDF content are not changed; a final four-figure layout would require author selection and renumbering.

## Implementation

Focused sources are under submission/prsb_current/focused/ and EDIT_PLAN.json records exact changes against the original manuscript and SI blob pins. build_chapter1_prsb_working.py --focused independently reconstructs the candidate and compares it with the committed files, verifies first-appearance citation order, checks relocated paragraphs and checks the full original numerical archive before rendering. The comprehensive mode remains available. Render 46546457895 at 75cd08e476500de3f1026ef1266ed735d58b63eb was started; final ZIP/visual checks remain pending at creation of this record.

## Rights audit checkpoint (separate workstream)

PR373 run 46452423198 completed all 32 metadata batches without a failed request (368 historical IDs, including one not returned). Of 86 targeted articles, 46 explicit permissive article-licence statements were verified; 35 unavailable and five missing a unique versioned URI. All required statements were verified for 44 frozen v1 cells (39 reproductive, five colour; 43 High, one Medium), including three reproductive cells with possible third-party notices. These are not newly authorized cells. Both actual aggregate and sealed ZIPs were downloaded and their digests/CRCs checked; the sealed recipient key pin matched. Private decryption and durable backup are not established. See PR373 EPMC_STATEMENT_FULL_METADATA_RESULT_20261201.json. Do not sum with the prior partial audit.

## Author gate

Review the proposed title, abstract, core story and final figure selection; independently validate scientific text and source evidence, including the interpretation of pointwise versus between-region tests, and document substantive AI assistance. Resolve exact data/permission scope and reviewer access with the editorial office. No correspondence, external submission or data release was authorized or carried out.
