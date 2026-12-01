# Portable check of the focused PRSB author-editing package

Download the immutable focused author-editing archive:
https://github.com/zuizui0223/island/actions/runs/46546457895/artifacts/15438234651

Keep this verification kit separate from the anonymous working files. It is author-side QA, not a new reviewer-access or public-release authorization. The verifier uses Python 3 standard-library modules only (no GitHub credentials, network or scientific packages). It accepts either the downloaded outer ZIP or the exact inner ZIP and writes no source data.

Run:
    python verify_focused_archive.py path/to/Chapter1_PRSB_FOCUSED_AUTHOR_EDITING_ONLY.zip --out verification.json

It rejects archives other than the pinned version. It checks both archive integrity and manifest membership, 54 manifest files, 22 empirical CSVs / 2,291 rows, 14 figure PDFs, and the separate 103-download GBIF DOI table. It recomputes H1 nominal support counts, H2 eight-test BH adjustments, paired-depth contrasts, repertoire arithmetic, and S13 recurrence / prediction / support summaries; verifies selected H3/H4 aggregate estimates and cohort counts. The output states what is not checked. Do not interpret an aggregate verification pass as independent empirical reproduction or clearance to submit.

The author decision sheet identifies remaining scientific, author, AI-use and source-rights decisions. The scientific values, figures and manuscript in the existing focused archive are unchanged. No correspondence or publication deposit is part of this kit.
