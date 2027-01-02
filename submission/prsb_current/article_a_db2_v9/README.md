# Article A — frozen DB2.0 V9 author-review revision

The manuscript, six figures and supplementary information are based on the exact recovered V9 owner checkpoint (2027-01-01); this is not a new database release. V10–V24 remain legacy. The full V9 H1–H4 refit, new tropical paired-depth analysis and public rendering aggregates are in `results/`. The raw owner database and island-species inputs are not published by this revision.

- `MANUSCRIPT.md`: primary English manuscript; six figures, plus bibliography.
- `SUPPLEMENTARY_INFORMATION.md`: eight model-result and composition tables, recovery and version-sensitivity notes.
- `render_figures.py`, `make_si.py`, `build_documents.py`: regenerate the figures and Word/PDF from the versioned aggregates.
- `rebuild_private.py`: owner-side reconstruction of per-island analytical inputs and paired-depth/plot aggregates; expects the recovered directory structure and original island_v2 code. Private input locations recorded in the recovery manifest.
- `summarize_v9_white.py`, `results/white_colour_v9.json`: exact-hash owner-side regional white-flower composition summary, including three eligibility thresholds and both evidence scopes.
- `results/regional_contrasts_v9.json`: original V9 common-unit North–South contrast receipt (PR #393), not a new fit.
- `results/world_outline.json`: simplified geographic context from https://github.com/johan/world.geo.json (country outlines, Natural Earth-derived); analytical island locations are shown only as 10° grid counts.

The GitHub Actions workflow Article A V9 review package regenerates the public figure PDFs/PNGs, manuscript and SI DOCX/PDF, and archives them as a downloadable review package. For local rendering install numpy, scipy, matplotlib, python-docx, pandoc and LibreOffice, then run `python render_figures.py; python make_si.py; python build_documents.py` in this directory.

The retrospective V9 choice and material sensitivity of later expansions are documented in SI S1 and S5. The review draft does not assert a causal pollinator mechanism or a universal H2 hemisphere interaction; source-specific rights, author information, data access and author review of AI-assisted drafting remain pending before submission.

Regional pollination-context revision: seven additional literature references connect tropical butterfly, bird and other pollination opportunities with southern fly-rich/generalised systems and recorded colour composition. All six original figures and V9 focal regressions remain unchanged.

Editorial review: streamlined narrative, explicit regional latitude definitions, caption layout, and automatically checked citations, frozen aggregate hashes, Word/PDF figure/table counts and anonymous metadata. The CI receipt is REVIEW_VALIDATION.json. AUTHOR_REVIEW_CHECKLIST.md and the recovery manifest are packaged separately as author-only materials; neither should be sent as anonymous reviewer files. The exact underlying models and aggregate result files remain unchanged.

Story-first revision: main figures foreground recurrent breeding systems, depth divergence, tropical reassembly, experimental limitation and bee richness; extra response curves are supplementary figures S1–S2 and expanded method details remain in SI. The six principal figures and two supplementary figures are rendered directly from the frozen aggregate results; there are no new model fits. Fig. 5 uses labelled binned cell counts and model coefficient intervals, not individual observations.
