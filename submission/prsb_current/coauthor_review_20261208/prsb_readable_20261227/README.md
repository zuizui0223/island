# Article A — readability-focused supervisor review package (2026-12-27)

**Reproductive assurance and floral accessibility as distinct responses to island isolation**

This supersedes the 27 December Markdown-only readability edit for author/supervisor review. It does not supersede the scientific analysis or constitute submitted or accepted material.

## Reviewer-form documents

- 01_Manuscript.docx / PDF: 16 review pages; 6,174 paragraph words including captions and references; abstract 164 words; six keywords.
- 02_Supplementary_information.docx / PDF: 24 review pages (previously 27; original 34), seven thematic sections; original 18 appendix identifiers remain for traceability. 12 embedded supplementary figures, 17 editable tables. Figures S2 (Direct-only slopes also included in S11) and S10 (conceptual schematic) are in REVIEWER_DATA.zip with captions. Original full SI Markdown is preserved byte-for-byte there.
- MAIN_FIGURES: six unchanged PNG and PDF files, corresponding to Fig. 1 global inputs and H1–H4 data flow; Fig. 2 H1; Figs. 3–4 H2; Fig. 5 H3a–b; Fig. 6 H4. All six embedded PNG Git blob hashes match the standalone figures. Original results body unchanged except H4 heading clarifies native bee species richness. Abstract clarifies that tropical percentages are model predictions; conclusion describes H4's measured shallow/open outcome, not the full accessibility composite.
- REVIEWER_DATA.zip: old aggregate tables and code retained, plus archived figures/captions and complete supplementary record. All 54 manifest hashes passed. validate_aggregate.py passed (112 H1 results, 28 H4 slots, 103 GBIF blocks, 173 DOI lineage rows, 24 SI table exports, H3b headline, Fig. 4c paired estimates and author-link scan). Not a raw-data full refit.

## Story and layout checks

H1–H4 are coequal biological questions. Text connects isolation, reproductive assurance, structural accessibility, pollen-addition evidence and native bee richness; no causal chain is inferred. The primary data construction and weighting details remain. Figure 1's H4 box precedes H3 horizontally to avoid crossing input arrows; labels explicitly identify hypotheses and figure numbers. Supplementary headings follow shared data, database, H1, H2, H3, H4 and interpretation/access. The original numbering is intentionally preserved, including the two figures and five tables relocated to the companion archive. Layout was rendered with bundled LibreOffice and all page thumbnails reviewed, including the six main figure artwork at expanded size; the near-empty SI figure-opening page was corrected and the previous 27-page PDF rendered again. No new model fit or change to frozen estimates.

## Rebuild and author action

The two scripts in SOURCE are the editing and layout steps; they use the old DOCX templates and source from submission/prsb_current/coauthor_review_20261208/prsb_polished_20261225 at c00652ef59b671beb7eeb6e8dac1c66a3619965f. To replay, stage the previous Word files, prior full SI Markdown and REVIEWER_DATA.zip in PRSB_BASE_DIR, and stage the *pre-build* review Markdown from SOURCE/story_readability_20261227 at c00652ef59b671beb7eeb6e8dac1c66a3619965f alongside build_story.py. Run build_story.py and finalize_layout.py in that staging directory, then render both DOCX files. The source files here reflect the resulting edits.

Title page/cover-letter templates are author-only; author details, consent, AI disclosure and scientific review remain outstanding. The public repository reveals the author account; use anonymous journal uploads or an independently approved reviewer-access mechanism, not this URL for double-anonymous review. The full trait ledger remains subject to source rights and the aggregate archive does not establish all raw-data refits. No submission or correspondence has occurred.

## Supplementary prose refinement (27 December)

The SI has been further refined from 9,052 to 7,355 whitespace-delimited Markdown words (including tables). The Word paragraph count by words declined from 7,535 to 5,873. Internal path listings, editorial revision history and duplicated caveats were streamlined; the primary acquisition sequence, evidence tiers, scoring formula, model specifications, effect sizes and substantive sensitivity outcomes remain. All 17 native tables and 12 embedded images were verified unchanged; all 18 appendix identifiers remain. The final 24-page PDF was rendered and inspected page by page in montage, with table lead-in pagination corrected. The full original supplementary record and aggregate ZIP remain byte-identical. No primary manuscript, main figure, data, or model has changed. To reproduce this second edit, stage the previous SI Word/Markdown under a directory containing REVIEWER_FILES/02_Supplementary_information.docx and SUPPLEMENTARY_INFORMATION.md (parent commit 7c69d22fcd17466a9e5e9fd5824b9b18b2947f7d), then run SOURCE/refine_si.py <staging-directory> <output-directory> and render the resulting DOCX. Author review and data-access gates remain open.
