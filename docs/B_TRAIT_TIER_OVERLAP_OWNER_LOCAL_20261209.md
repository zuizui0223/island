# Article B original-input restoration: owner-local custody only

The exact tier-overlap runner stopped at the original source artifact download: HTTP 404 ([run 48266012245](https://github.com/zuizui0223/island/actions/runs/48266012245)). The original progressive archive expired on 7 December JST per the 6 December preservation receipt. The two existing owner-only Drive backup parts and split manifest were confirmed on 9 December by direct file metadata. Both part sizes and SHA256 values agree with the authenticated manifest; total 105,740,636 bytes. No raw backup was downloaded into this conversation or transferred into a public repository or Actions. Actual combined bytes must still be checked by the owner-local launcher. No new biological fit.

In an already-authorized local source checkout, checkout custody branch `custody/b-trait-evidence-tier-overlap-20261209`. Download the two original backup parts and manifest into a private directory outside Git. Use the pinned historical checkout `82ea5608a70d9b76ff9619f66dc5cbaaa4f2573b` with the same sparse paths as the custody workflow. Obtain the public `island-B/evidence/HISTORICAL_PACKAGE_MEMBERSHIP_AGGREGATE_20261207.json` (Git blob `5fe281bdc05b183c894c8919d690c306a849f00f`). Install the same pinned dependencies as the custody workflow. Execute:

```sh
python scripts/run_b_trait_evidence_tier_overlap_offline_20261209.py \
  --parts-manifest /private/backup/10058653212-chapter1-progressive-analysis-34232450884.zip.parts.json \
  --historical /private/historical-checkout \
  --chain-receipt /private/HISTORICAL_PACKAGE_MEMBERSHIP_AGGREGATE_20261207.json \
  --output /private/aggregate_tier_overlap.json
```

Only the aggregate output can be reviewed for transfer to B. This alternative verifies the original ZIP, CRC and five required input hashes and reauthenticates the previous workflow-head receipt and 13 original input-pair blobs without querying old API endpoints. It preserves the prior candidate gates; no original selected lineage or rights are certified. Do not run the expired-artifact workflow again or re-upload restricted bytes. Synthetic CI tests only the restoration path; an actual owner-local execution and aggregate receipt are still required.
