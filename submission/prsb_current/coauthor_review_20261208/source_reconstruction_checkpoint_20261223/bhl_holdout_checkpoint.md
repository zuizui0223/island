# Independent BHL title replay results

Run 51256337901; artifact 17630117774. WFO 2025-06 archive verified MD5, SHA-256 and CC0 metadata; 898,321 unambiguous names, 104,718 ambiguous/unresolved names excluded. Nine non-key rows had invalid UTF-8; no identity-key rows excluded. Both 512-page sets retrieved fully; all development OCR hashes matched previous run. Holdout 512 pages from 306 BHL title IDs disjoint from development's 153 IDs.

| Cohort | Method | Eligible | Exact | Partial | Disjoint | Absent | exact or partial |
|---|---|---:|---:|---:|---:|---:|---:|
| Development | baseline | 479 | 29 | 38 | 1 | 411 | 14.0% |
| Development | WFO | 479 | 34 | 61 | 1 | 383 | 19.8% |
| Holdout | baseline | 495 | 7 | 10 | 0 | 478 | 3.4% |
| Holdout | WFO | 495 | 11 | 14 | 0 | 470 | 5.1% |

The improvement is real on this public-reference benchmark but absolute recovery is low, concentrated in color. No BHL symmetry/form reference keys matched in either set, no tube measurements extracted. Resolved-axis agreement is not source-level manual annotation accuracy. Do not treat candidates as a complete canonical ledger; the old full private archive remains unavailable, H1–H4 unchanged. Priority: source-specific public direct trait datasets and historical treatment attribution rather than extrapolating the current BHL extractor to all pages or asserting full reproducibility.
