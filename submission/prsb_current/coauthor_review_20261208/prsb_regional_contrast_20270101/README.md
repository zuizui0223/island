# Article A — regional architecture revision (2027-01-01)

**Reproductive assurance increases with island isolation while floral architecture diverges across regions**

Author/supervisor review candidate, based on the 27 December 2026 package at commit 03b4f58953946bfb4ac8bda5536a4cb359670649. Original reference models, six main figures, 17 SI tables, 12 original SI figures, bibliography and reviewer-data archive remain unchanged. The new supplementary comparison is conducted on frozen DB2.0 v9, v11 and v12 checkpoints; the reference trait database and original GloPL cohort remain the primary evidence because the DB2 replay does not refit all original specialised models on identical cohorts.

- SOURCE/MANUSCRIPT.md and SOURCE/SUPPLEMENTARY_INFORMATION.md: revised title, abstract (167 words), introduction, methods, results, discussion, conclusion, S4.6 and S6.4.
- REVIEWER_FILES: updated manuscripts and SI in DOCX/PDF; six original main figures retained and new supplementary Figure S13/CSV provided separately.
- Figure S13 illustrates northern-midlatitude and northern-high-latitude versus southern-extratropical slope differences on original log-distance units, for the binary depth contrast and reproductive-adjusted composite accessibility.
- All regional contrasts, two evidence scopes, 3 versions, exact pointwise intervals, nominal and four-comparison Holm p values are in regional_contrasts.csv. Positive depth contrasts recur, but uncertainty increases in v12; composite differences are not established. The original common-denominator tube-depth sensitivity remains in S3.4.
- New comparative work is owner-side (not a new GitHub Actions raw-data refit). The previously successful Actions receipts for v9, v11 and v12 are https://github.com/zuizui0223/island/actions/runs/53075617408, https://github.com/zuizui0223/island/actions/runs/53096589092 and https://github.com/zuizui0223/island/actions/runs/53100909879. They replay anonymous aggregate model inputs; they do not independently reconstruct the private trait ledger. No raw ledger, exact species identities or coordinates are added by this revision.

## Rebuild / audit

contrast.py reads the privately retained run19, run21 and run22 owner-side state and receipt directories plus original code and fixed roster from run15/repo (see script for paths); install the original modelling dependencies. It reconstructs endpoint-specific cohorts, validates island counts/cluster counts, checks disjoint northern/southern spatial-block identifiers, converts the slopes and computes Welch-type contrasts. The published aggregate CSV omits individual locations and taxa. verify_contrasts.py verifies the aggregate contrasts and Holm adjustment without restricted data. revise.py documents the scoped edits and plot renderer; it expects the original Word and Markdown files from the parent package and contrast.json.

The six main figures and prior reviewer archive are linked to the exact parent package rather than regenerated with DB2 values. Current title-page metadata and author disclosure remain for author completion; the old parent author-only title page is not part of this candidate. This is NOT a submitted or final typeset PRSB package. The parent Word/PDF review layout retains separate figure pages and is not the journal production-page count. Verify final PRSB requirements and author consent, data access and AI-use requirements before submission.

