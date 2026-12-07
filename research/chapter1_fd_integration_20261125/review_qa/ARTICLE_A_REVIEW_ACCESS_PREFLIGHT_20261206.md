# Article A archive and lawful replay access preflight — 2026-12-06

**Author-side technical receipt, not a manuscript modification or clearance.** This supersedes the pending rebuild in the 6 December preflight. The scientific selector and the Marshall decision remain frozen. Do not send these author-only notes or provider-scope files as anonymous review attachments.

## 1. Latest exact package

Run [47579752353](https://github.com/zuizui0223/island/actions/runs/47579752353) SUCCESS at 6d6c3b0f7dd4b722058decfae673bb280a71c964; [artifact 15957901264](https://github.com/zuizui0223/island/actions/runs/47579752353/artifacts/15957901264). Outer SHA256 aacd3d4b3cea4ef861a0cca1d00ce3c49653adf240135dd446138c7087d26ac4, inner 38dbfb3406a4968596fc6b5e70f4c1ec9dbe4383d21ea2f017cde40354185ca9. Local actual-byte CRC and all 54 manifest member hashes/lengths pass. Three referenced review notes now present exclusively under AUTHOR_ONLY, no removed members. Compared with 15953937945: all 16 standalone figure PDFs, 18 CSVs and main/SI Markdown unchanged; both Word files identical after decompression (25/29 parts), Anonymous core creator and last-modified-by. The regenerated DOCX/PDF containers differ in bytes. CI reports 17+30 pages, zero automated flags; no new visual proof or human scientific/prose approval.

New portable verifier `verify_article_a_review_archive.py` executed locally on the exact outer ZIP (script SHA256 3e159a876d16770f8068f12f693007f9c43e59ddf00fbc0f5f29ee37db46d4df; generated schema receipt SHA256 2966308d5fb5eba29cfd83e2df4d9bbc43d28aefee8f0235f68987452efa157b). It verifies ZIP membership, CRC, six active core aggregate SHA256s against `submission/chapter1_current/supplement/SUPPLEMENT_TABLES_MANIFEST.json`, 17 empirical CSVs/505 rows, provenance roster of 103 DOIs, the 16 figure files and author-only note placement, and emits exact column headers, row counts and hashes for all 18 CSVs. This is a schema inventory, not a complete semantic dictionary, fit or rights certificate.

```sh
gh run download 47579752353 -R zuizui0223/island -n prsb-article-a-separated-author-editing-only -D review
python research/chapter1_fd_integration_20261125/review_qa/verify_article_a_review_archive.py review/Chapter1_PRSB_ARTICLE_A_SEPARATED_AUTHOR_EDITING_ONLY.zip --out article_a_schema.json
```

## 2. Expiring originals — current backup readback

Current GitHub artifact metadata checked against the existing `preservation/SOURCE_PRESERVATION_MANIFEST.json`. Four current-lineage archives (133,635,331 bytes total) and the separate alpha1 developmental archive are already stored in the existing authorized owner-only Drive preservation folder. Direct folder listing and file metadata show all archive files and split parts present, shared=false and owner-only permission; no changes to sharing. Drive-reported SHA256s and sizes match pinned originals for the three whole current-lineage ZIPs and alpha1. The progressive ZIP is split in two parts (67,108,864 + 38,631,772 bytes); both Drive SHA256s and byte lengths agree with the actual fetched split manifest and previous verified backup receipt. The prior offline restore receipt confirms concatenated SHA256, CRC and idempotent restore. No new full download/concatenation of protected ZIPs in this check; current check is provider metadata plus hash-verified small receipts. No raw data, storage identifiers or private key copied into Git.

| Original | Actions expiry JST | Private backup state |
|---|---|---|
| 10042377593 scientific species-axis ledger | 2026-12-07 14:40 | SHA256 and size match |
| 10058653212 original progressive input | 2026-12-07 22:31 | both part hashes match verified restore manifest |
| 10154261753 source rights provenance | 2026-12-09 22:24 | SHA256 and size match |
| 10186293306 cell rights gate | 2026-12-10 14:31 | SHA256 and size match |
| 10288721725 alpha1 development, not active H1-H4 | 2026-12-11 10:41 | SHA256 and size match |

Five historical runs still return zero listed artifacts: 32710232989 (original web evidence), 32559322028 (TDWG mapping), 37093097826 (WCVP ranges), 35093274622 and 35094588521 (old H4 matched inputs). This does not establish deletion from all possible storage. The previously verified private preservation records explicitly leave them unrecovered. No replacement WCVP version or unverified historical lineage may be substituted.

## 3. Reviewer-access dependency map

| Component | Existing reproducibility surface | What still needs to happen |
|---|---|---|
| H1 final 112 fits | `docs/REPLAY_H1_FINAL_TRAITWISE_T_20261004.md`, `results/h1_final_traitwise_t_20261004/manifest.json`, `config/chapter1_h1_final_traitwise_t_20261004.yml`; flora and All/Direct audits in protected progressive archive; corrected geography and config Git-pinned | Exact original WCVP range and TDWG mapping hashes are documented, both artifacts unlisted. Complete exact H1 replay cannot be certified. Broad replay inputs preserved, not refitted in this audit. |
| H2 | corrected `results/geography_20260924/{all,direct}/h2_decomposition_models.csv`, finite-cluster audit tables and complete-three-component sensitivity; original progressive parent | Source-specific trait rights, input/column definitions, reviewer access and final exact replay verification; don't silently substitute open-only trait subset. |
| H3 | `h3_corrected_effect_rows.csv.gz`, `h3_corrected_measurement_cells.csv.gz`, final finite-publication audit and offshore sensitivity; committed scientific lock includes hashes | Confirm GloPL source attribution/access, definitions, complete replay and code/environment package. |
| H4 | corrected exact/atomic results and corrected matched effect-row paths in `config/chapter1_submission_current.json`; old matched-parent artifact runs still unlisted | Distinguish corrected available surfaces from unavailable historical inputs; no guarantee of exact old-parent replay; lawful matched-trait provenance and review access. |
| S8–S11 and other SI | current 17 aggregate CSVs, figure source JSON, prior run receipts and SI descriptions; original raw-pattern families in corrected results, some additional SI tables only in SI text | Complete code/input mapping and semantic column dictionary; anonymized access route agreed with editor. Do not release Article B-specific or private source-scope data. |

The scientific selector is `config/chapter1_submission_current.json` (Git blob 8d284752eddcc01dfa2a979797d08388f98bef82). Final H1 replay documented environment Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1; exact frozen dependency reproduction for all extensions is not verified here. Original H1 config CRLF reconstruction is separately documented; don't loosen hash gates.

**Decision:** review bundle technical repair and known primary-source backup check passed. The next submission-critical action is the author-approved editorial enquiry and source-specific permissions, not further manuscript builds or same-source fits. Only 46,274/222,688 resolved cells are currently authorized for redistribution, 1,382/48,497 reproductive cells. All reviewer-access, rights, original WCVP/TDWG recovery or disclosure, permanent archive, human scientific/prose review and submission approval gates remain open. No access granted, message sent, raw release or manuscript edits.
