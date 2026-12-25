# Article A — final author-review manuscript, 24 December 2026

**Title:** One reproductive constraint, two routes to reproduction across the world's islands

Supersedes the 22 December layout/manuscript/figure/SI render without changing the model selection, H1–H4 hypotheses, estimates, or inferential families. This is the final author-review candidate, not authorization to submit.

- [Main manuscript Word](01_Manuscript.docx) and [PDF](01_Manuscript.pdf); [source](MANUSCRIPT.md).
- [SI Word](02_Supplementary_information.docx) and [PDF](02_Supplementary_information.pdf); [source](SUPPLEMENTARY_INFORMATION.md).
- [Five vector main figures](MAIN_FIGURES) and [captions](CAPTIONS.md). Fig. 2 adds model coefficients and finite-publication P values; plots use unchanged archived adjusted observed means, predictions and intervals. Figs. 1, 3, 4, 5 are preserved from the previous version.
- [Data availability](DATA_AVAILABILITY_DRAFT.md), [source recovery and data release](../PUBLIC_DATA_AND_REPLAY_STATUS_20261224.md), [author checklist](AUTHOR_CHECKLIST.md).

## Editorial revisions
Discussion emphasizes the two functional responses, consolidates redundant caution into scope and limitations, and preserves the actual limitations and nonsignificant results. Tropical architecture illustrates floral reassembly; H4 links northern shallow/open prevalence with native bee richness rather than claiming functional replacement. Main Markdown whitespace count (including references and captions) 6785 → 6452; abstract 189 whitespace tokens, six keywords. Word/PDF layout: 16 pages, including five standalone figure pages; SI: 44 pages. These are author-review pages, not certified journal typeset equivalents.

## H3b inferential lock
Original-input replay reproduced all six coefficients, standard errors and counts. The prior replay receipt gives asymptotic normal-reference P values; the manuscript consistently uses finite-publication t inference, df = publications − 1.
- Reproductive assurance: beta −0.2983005682, SE 0.1035211859, 455 species / 409 publications, P = 0.0041663181 (reported 0.00417).
- Floral accessibility: beta −0.2956595901, SE 0.1289649600, 143 species / 143 publications, P = 0.0233429162 (reported 0.02334).
- All six Table S6a finite-t P values independently recomputed: 0.00417, 0.00410, 0.29068, 0.02334, 0.02082, 0.04239 in table order. Distinct species cohorts; no equivalence test.

## Build and verification
The previous Word package serves as the formatting and image template. [Patch script](patch_docx.py) and [paragraph/caption patch manifest](patches.json) change only targeted paragraphs, Fig. 2, the SI inference note and review date. To reproduce locally, copy the two 22 December Word files into an `old/` subfolder of this directory (work on a copy), run `python render_display.py`, then `python patch_docx.py` and export with LibreOffice. The input JSON, maps and CSV are identical to preflight. Original other main figures, 14 SI images and 24 SI tables remain unchanged. Generated documents were reopened, rendered, checked in page overview and changed-page detail; no blank PDF pages. No author identity or permission assumed.

## Remaining submission gates
46,274 cells in public subset; 176,414 outside it (176,413 await source-specific rights review, one awaits semantic review). The recovered full database is not publicly redistributed. Formal typeset length, editor-acceptable data access, permanent code DOI, author scientific validation, AI disclosure and author metadata remain to be cleared. Do not submit coauthor-review files unchanged.


**25 December update:** [reordered and condensed final coauthor-review package](../prsb_final_20261225/README.md).
