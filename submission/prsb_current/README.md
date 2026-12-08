# Proceedings of the Royal Society B — Chapter 1 first-shot

> **8 December reproducibility revision:** [main](article_a_pollinator_reassembly/MANUSCRIPT_POLLINATOR_FOCUSED_20261208.md), [SI](article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261208.md), [author handoff](../../docs/ARTICLE_A_REPRODUCIBILITY_REVISION_HANDOFF_20261208.md). H1 exact-input recovery, strict replay failure and 112-slot conditional sensitivity are included; no primary result or selector changed. [New render/readback run](https://github.com/zuizui0223/island/actions/runs/48014778265). The 7 December package is a verified parent, not the new render. No submission approval.


> **8 December 2026 — current Article A author-review route:** [focused main](article_a_pollinator_reassembly/MANUSCRIPT_POLLINATOR_FOCUSED_20261207.md), [focused SI](article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261207.md), [verified 7 December Word/PDF](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16038533940), [author handoff](../../docs/ARTICLE_A_PAPER_SCOPE_20261208.md). PR382 and PR377 are merged; the text below describes earlier preparation, preserved as provenance. No selector change, human approval or submission.

> **Current working Article A:** use the [separated author-review candidate in PR #377](https://github.com/zuizui0223/island/pull/377), not the older plant-assembly parent that includes Article B results. See the [cross-repository route map](../../docs/CURRENT_RESEARCH_ROUTES.md). The starting material below is provenance; no submission or author approval.

**Selected by the author, 30 November 2026. First-shot journal: PRSB. Not submitted.** The active editorial selector is `config/chapter1_editorial_target.json`. The October 4 scientific lock remains `config/chapter1_submission_current.json`; this decision does not select or refit any scientific result. The GEB package is retained as a fallback candidate, not an automatic submission route.

## Starting material

Use the verified positive-narrative [PR370 review](https://github.com/zuizui0223/island/pull/370), immutable manuscript/SI commit `3c4f03ecaf3fa95d21421a7b5e0b4685f2d5d9e7`, [review ZIP](https://github.com/zuizui0223/island/actions/runs/46272755995/artifacts/15314384434), rather than the older 17 November GEB package. It has 4,840 body words, a 268-word structured abstract, 6 main and 8 supplementary figures, S1–S13 and 22 aggregate CSVs (2,291 rows). This is an **AI-assisted working review source**, not a PRSB submission file. Preserve all original results, source pins, adverse/unsupported evidence, and review histories. No stack of GEB review/analysis PRs needs merging to change the editorial target.

## Editorial direction

Biological question: how are shared reproductive constraints expressed in diverse trait combinations across communities? The strongest supported findings are recurrent self-compatibility, region-dependent floral associations, information in joint profiles, and contemporary pollen-limitation context. Explain their value to non-specialist biologists. Retain the distinction between compatibility and autonomous reproduction; distinguish current assemblage associations from evolutionary transitions and causal mechanisms. Do not claim a demonstrated difference in cross-region recurrence between entire trait families, universal convergence, or historical pollinator replacement.

See [author adaptation brief](AUTHOR_ADAPTATION_BRIEF.md), [data-access gate and inquiry](DATA_ACCESS_GATE.md), and [AI-use and author verification gate](AI_USE_AND_AUTHOR_VERIFICATION.md).

## Journal requirements verified on 30 November 2026

Royal Society general author guidelines: https://www.royalsociety.org/journals/authors/author-guidelines/

- Initial submission needs Word for Proceedings B length assessment. Abstract at most 200 words, no references or unexplained abbreviations; 3–10 keywords. Use clear sections, British English, Vancouver numbered references.
- Double-anonymised review; published review history is mandatory. Keep identifying metadata separate and verify all review links. https://www.royalsociety.org/journals/ethics-policies/editorial-standards/
- The journal-specific current length calculation and file rules still need confirmation on the actual Proceedings B author information page; the general guidance and historical 2023 length change do not by themselves certify a current cap. Do not label the existing Word package journal-ready. Media summary (maximum 100 words) is requested at final-file stage.
- Data sharing and restrictions: https://www.royalsociety.org/journals/ethics-policies/data-sharing-mining/ . Contact the editorial office before submission where restrictions apply; a request-only statement is not sufficient.
- AI policy updated 25 November 2026: https://www.royalsociety.org/journals/ethics-policies/artificial-intelligence/ . Substantive AI writing, data handling, code and analysis require accurate disclosure and author verification. AI cannot substitute for researchers' intellectual tasks; primarily AI-generated text is not considered. Require genuine author-led revision and independent validation, not cosmetic rewriting or a declaration claiming review that did not happen.
- Subscribe to Open was confirmed for 2026 (no APC for covered journals in that year); do not assume 2027 terms: https://www.royalsociety.org/journals/authors/subscribe-to-open-for-authors/ .

## Next steps

1. Author-led adaptation of the verified source: short unstructured abstract, broad biological rationale, numbered references with source-by-source citation checks, concise contribution-driven discussion. Keep Methods/Results and the evidence boundary intact.
2. Verify study inputs, executable code, data dictionary and outputs, and assemble a proportionate AI-use record. Human authors must evaluate the scientific arguments and actual manuscript, not merely approve an automated draft.
3. Seek prior editorial guidance on third-party restrictions and the proposed lawful reviewer-access path. Complete the provider-specific rights assessment and document the missing WCVP replay inputs.
4. Build a PRSB-specific anonymous Word/PDF review package, separate author-only declarations, and verify current journal-specific length and files; complete final human proof and author approvals.
5. Only after all gates close, authorize submission and any external data/software release.

No external correspondence, deposit, approval or submission is implied by changing the journal target.

## Technical author-editing copy (30 November 2026)

[Numbered working manuscript](MANUSCRIPT_NUMBERED_WORKING.md) and [reference-order audit](REFERENCE_ORDER_AUDIT.json): 182-word proposed abstract, 29 cited references in first-appearance order, 22 mapped citation groups. The sole uncited original entry (Abe 2006) is retained in the audit. Compared against the exact source, the Introduction through Conclusion is identical apart from mapped citation replacements. Bibliographic details, complete Vancouver presentation, SI numbering, actual dataset/software citations and author-led scientific and prose review remain pending. This copy is AI-assisted preparation, not a submission-ready manuscript.

## Reference metadata audit — completed source identity check

[Reference metadata and DOI audit](REFERENCE_METADATA_VERIFIED_20261130.json): 29 cited entries and the sole uncited Abe 2006 entry identified against publisher, repository or PubMed records. The working manuscript now has 29 unique DOI-bearing references, using up to ten authors before et al. Re-fetched PR370 source comparison confirms unchanged Introduction–Conclusion except the original 22 mapped citation groups; 182-word abstract and data availability statement preserved. Full bibliographic proof and citation-context review remain author tasks.

[Data citation audit](DATA_CITATION_AUDIT_20261130.md): GloPL, GSHHG, WCVP, GIFT, NHM and Wang data identities and available source pins distinguished from actual GBIF download DOI closure and permissions. The GBIF exact DOI roster, covariate-source citations and permanent code/results archive remain open. Main numbering is not shifted for new data citations until the exact source roster is closed. This is not a final bibliography or submission package.

## Dataset provenance conversion (30 November 2026)

[Main manuscript](MANUSCRIPT_NUMBERED_WORKING.md) now has 34 references in first-appearance order (182-word abstract; 4,865-word body by Markdown count). [Numbered SI](SUPPLEMENTARY_INFORMATION_NUMBERED_WORKING.md) includes S14 and [the complete 103-download GBIF citation table](Table_GBIF_download_citations.csv), matched to the collection and request ledgers. [Conversion audit](DATA_REFERENCE_CONVERSION_20261130.json) records the exact allowed text changes. Climate source is WorldClim 2.1 (10 arc-minute) and elevation. Exact original raster bytes, PCA replay, final GBIF row-level attribution and permissions are not certified. Existing Results and all 22 aggregate result tables are retained; S14 is provenance, not a biological fit. All files remain author-editing working copies.
