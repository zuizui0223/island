# Article A — supervisor review package (27 December 2026)

**Reproductive assurance and floral accessibility as distinct responses to island isolation**

This package supersedes prior readability revisions for author/supervisor review. It does not constitute submitted or accepted material. No new model fits or biological analyses were performed.

## Deliverables

- REVIEWER_FILES/01_Manuscript.docx and PDF: 15 review pages, 5,566 paragraph words including captions and references (previously 6,174), abstract 164 words, six keywords, all 42 references unchanged. H1–H4 remain equal components of a common ecological story. Technical replay, extra model results and support checks are consolidated in the matching SI sections.
- REVIEWER_FILES/02_Supplementary_information.docx and PDF: 24 review pages. S1–S2 shared data and database; S3 H1; S4 H2; S5 H3; S6 H4; S7 interpretation, access and figure gallery. The mainland reproductive comparison is in H1; joint morphology–GloPL support, prospective support and moderation are in H3. The figure gallery now follows this research sequence. All 17 editable tables and 12 embedded supplementary figure images are unchanged. Original table/figure exhibit identifiers remain stable because they appear in the archived file names and artwork; SI section numbers and references were revised. SOURCE/SI_SECTION_CROSSWALK.md and the companion ZIP map the former appendices to the final sections.
- REVIEWER_FILES/MAIN_FIGURES: six unchanged standalone PNG/PDF figures and identical embedded figure media. Figure captions and manuscript cross-references were updated; no plot estimates were changed.
- REVIEWER_FILES/REVIEWER_DATA.zip: the original 54 manifest entries remain byte-identical; a crosswalk was added and manifest regenerated (55 verified entries). Full original supplementary text, archived Figures S2/S10, all 24 table exports and aggregate rendering inputs retained. validate_aggregate.py passed (112 H1 fits, 28 H4 panels, 103 GBIF blocks, 173 DOI rows, H3b and Figure 4c checks). This is not a raw-data full refit.

## Checks and rebuild

Both final DOCX files were rendered to PDF with bundled LibreOffice and all 39 pages reviewed in page montages. The abstract, 42 references, all six main figure images and all 12 SI images were verified unchanged. All 17 native SI tables were compared cell-for-cell; main figures and scientific archives retain their original bytes. The main and SI source Markdown are generated from the delivered Word text; the figure captions have their own source file. The new source script final_story.py is a scoped update over the parent commit 565bd36d54e284bd3d15faf270822ef94eded145. Stage its main DOCX under <main_dir>/REVIEWER_FILES/01_Manuscript.docx and its SI DOCX under <si_dir>/02_Supplementary_information.docx, then run final_story.py <main_dir> <si_dir> <output_dir> and render the two resulting files. Earlier scripts and full records remain for provenance.

## Author review

Title page and cover-letter templates remain author-only. Author details, consent, AI disclosure and scientific review remain outstanding. The public repository reveals the author account; use anonymous journal uploads or an independently approved reviewer-access mechanism, not the repository URL for double-anonymous review. The full trait ledger remains subject to source rights; the aggregate archive does not establish all raw-data refits. No submission or journal correspondence has occurred. Final journal figure allocation and author-dependent publication requirements remain to be confirmed.
