# Article A / PR382 author-side submission gate — 6 December 2026

**Decision:** freeze the alternative scientific package at the verified head `9bc6cdfd9b37b3ba88eeade1bbc14d07d44ded46`. Preserve PR377 and the active selectors. No new model fit, data redistribution, review-access grant, submission or correspondence. This author-side note sits outside the manuscript build paths; do not rerender unchanged text just to attach it.

## 1. Exact verified working files

[Alternative render and independent artifact readback](https://github.com/zuizui0223/island/actions/runs/47634366155) SUCCESS, render and readback jobs both successful. Artifact [15980324772](https://github.com/zuizui0223/island/actions/runs/47634366155/artifacts/15980324772), outer SHA256 `69373f981aa4d6f3739b1518ddf083d140ee1ef4aac4a04f866eebce161df34c`, inner SHA256 `ef4b6459321e73ed9487dbd01bccb2255ce255216cb510a9d8b96058668902e2`. Both ZIP CRCs, all 62 manifest entries, all 18 parent CSVs (17 empirical, 505 rows; one 103-DOI provenance roster), all 16 original standalone PDFs, 28 H4 slots and six prefilter slots, two Word anonymous creator fields and source Markdown/SVG/JSON checked. New Figure 6 exact replay in CI. 5,040 main-body words, 182-word abstract, 38 references, 17 + 36 pages, six main and eleven SI figures; zero automated layout flags. Earlier exact package 15981047763 also verified; no reason to rebuild. No full-page visual or human scientific proof.

## 2. Journal preflight (official sources checked 6 Dec)

- Royal Society author guidelines: https://www.royalsociety.org/journals/authors/author-guidelines/ . Initial Proceedings B submission needs Word, anonymous title page, abstract <=200 words, 3–10 keywords, English British spelling, numbered references. Abstract and count pass the recorded package check. Final submission figure requirements include separate accepted files and readable labels; Word/PDF review output is not proof of compliant final production graphics.
- Journal-specific length calculation remains unresolved: general guide delegates limits to the journal. The journal's direct author-information pages could not be read. The historical 2022 editorial indexed at https://pmc.ncbi.nlm.nih.gov/articles/PMC9811630/ is not used as a current numerical rule; obtain current rule from office. Do not claim length pass from 5,040 body words alone.
- Data policy https://www.royalsociety.org/journals/ethics-policies/data-sharing-mining/ requires sufficient accessible material for verification at review and public reuse on publication. Where restrictions apply, obtain advance editorial guidance, permission evidence and source contacts. A request-only statement and aggregate tables are not a substitute. Supplementary material is published under CC BY; do not place restricted source records there.
- AI policy gate remains open; actual author-led substantive revision, data/analysis verification, transparent scope disclosure and contribution decisions are required. The existing `submission/prsb_current/AI_USE_AND_AUTHOR_VERIFICATION.md` is a template, not a signed declaration.
- Marshall et al. Nature article https://doi.org/10.1038/s41586-026-11325-6 lists dataset citation #123 and DOI 10.5281/zenodo.23222636 for checklists, predictors, shapefiles and code. This confirms source identity/title from the publisher, but the Zenodo landing page/API and DataCite record could not be inspected here. Exact deposit version, creators and reuse terms remain open. Do not treat the article licence as a data licence.

## 3. Access / reconstruction map: use current H labels, keep frozen filenames

| Component | Frozen source and available aggregate | Gap before review |
|---|---|---|
| H1 | `docs/REPLAY_H1_FINAL_TRAITWISE_T_20261004.md`, `config/chapter1_h1_final_traitwise_t_20261004.yml`, final traitwise results and Table S2 | Exact original WCVP and TDWG mapping inputs unavailable; do not silently substitute. Lawful flora/trait evidence access. |
| H2 | `src/island_v2/chapter1_v14_h2_decomposition.py`, corrected All/Direct model results, finite-cluster tables S3a/b | Exact score input lineage, raw patterns S4, complete-score sensitivity, reviewer access. |
| H3a (old H3) | Corrected GloPL effect rows, measurement cells, finite-publication Table S5, offshore audit | Confirm source citation/reuse, exact original files and access. |
| H3b (old H4) | `config/chapter1_v14_h4_exact_h2_score_bridge.yml`, exact corrected family and atomic files; Table S6a filename retains old H4 | Some historical matched-input artifacts unavailable; distinguish corrected accessible records from missing old inputs. Exact species matching and provenance. |
| New H4 | `H4_MATCHED_LINK_PANELS.json`, source PR380 at 3a1fafb2, Figure 6 renderer | Deposit version/licence; protected plant inputs, complete 242 endpoint panels and mechanism support receipts, editor-approved access. 28 + 6 JSON slots cannot refit all H4. |
| S8–S11, S13–S15 | Existing aggregate tables, source receipts and model scripts | Remaining semantic dictionaries, exact original inputs and legal provenance. No Article B inputs needed for this submission. |

Companion `ARTICLE_A_POLLINATOR_CORE_DICTIONARY_20261206.json`: all 90 column occurrences across six exact core table schemas matched to the frozen manifest, including link/scale and old/new H labels; 65 key occurrences across nine observed H4 JSON object types mapped and checked against actual JSON. This is a partial semantic dictionary, not all seventeen empirical tables or raw-input documentation. Field interpretations remain subject to author proof.

## 4. Prioritize rights, not more fits

Complete ledger 222,688 cells; cleared derivative 46,274 (20.78%); 176,413 require source-specific decisions and 1 semantic review. Reproduction only 1,382/48,497 cleared (2.85%). The restricted status of every pending cell is not established. Original H1 Direct informative-state rows 12,401; exact state crosswalk 10,654 (7,852 species), 1,747 unmatched; 1,278 matched records in authorized v1 axis cells, 9,376 in review-required axis cells. Crosswalk does not establish identical original source lineage or legal clearance.

Use existing `rights_review/CORE_RIGHTS_SCOPE.md` and `TARGETED_PERMISSION_REQUESTS_UNSENT.md` rather than restarting source searches. Priority: FloraWeb/BiolFlor (3,869 exact-state overlaps), Pladias (1,102), article-specific Europe PMC (1,092). Counts overlap, not additional released cells. Europe PMC PR373 obtained verified metadata/statement evidence but zero newly authorized cells. Source-specific permission and attribution required. Go Botany is relevant to whole-axis cleistogamy rights, not direct H1 core trait records. No scope attachments or protected rows sent.

## 5. Updated unsent editor inquiry (author decision required)

Subject: Pre-submission guidance on third-party trait data and reproducibility

Dear Proceedings B Editorial Office,

We are preparing a research article comparing reproductive and floral trait composition along continental isolation gradients across 4,379 recorded island floras. It also uses published pollen-addition experiments and a matched-island comparison with a published native bee richness dataset.

The frozen trait compilation contains 222,688 resolved species-by-trait-axis cells. Our current derivative contains 46,274 cells authorized for redistribution, including 1,382 of 48,497 reproductive-assurance cells. Of the remaining cells, 176,413 require source-specific rights assessment and one requires semantic review. The derivative cannot reproduce the full analysis.

Our working review package contains versioned analysis code, 17 retained empirical aggregate tables (505 rows), the occurrence-download citation roster, anonymous animal-side aggregate results, figure sources and verification records. These outputs verify reported values but are not sufficient by themselves to refit all models. Some exact historical inputs for a regional-native compatibility sensitivity remain unavailable, which we would disclose.

We are assessing original provider terms and permissions, and preparing source-attributed input documentation. Where redistribution is restricted, would the journal consider an editor-approved lawful reviewer-access route or provider-mediated reconstruction, with openly available permitted code and results? What documentation and access arrangements would be required before submission, including treatment of the missing historical inputs? Could you also confirm the current research-article length calculation and how figures, captions and references are counted?

We intend to document the scope of substantive AI assistance and the authors' actual scientific verification and revision in accordance with the Society's current policy. We would welcome guidance on the required documentation.

Thank you for your advice.

[Corresponding author, affiliation, approval and contact details to be supplied by the authors.]

**UNSENT; no attachments authorized.** Do not send until corresponding author identity, scope, coauthor approval and editor enquiry wording are confirmed. Provider drafts are already prepared. No changes to scientific or editorial selectors.

## Author action gate

Author-led proof of main/SI (especially Fig 4–6, denominator and failed-test wording), source permission decisions, verified review access and editorial response are needed. Complete remaining dictionaries and reproducibility route without moving protected data into Git. No further automatic polishing, repeated builds or same-source mechanism searches before those decisions.

Pinned sources: PR382 head `9bc6cdfd9b37b3ba88eeade1bbc14d07d44ded46`, PR377 original, `DATA_ACCESS_GATE.md`, `AI_USE_AND_AUTHOR_VERIFICATION.md`, separated `SUBMISSION_PREFLIGHT_20261206.md`, `ARTICLE_A_REVIEW_ACCESS_PREFLIGHT_20261206.md`, `CORE_RIGHTS_SCOPE.md`, `TARGETED_PERMISSION_REQUESTS_UNSENT.md`. 
