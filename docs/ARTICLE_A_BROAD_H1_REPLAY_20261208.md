# Article A: partial H1 replay with frozen broad inputs (8 December 2026)

The final H1 has 112 fitted slots: 28 each in broad All, broad Direct, WCVP All and WCVP Direct. The existing full CLI requires WCVP range and TDWG mapping inputs even when only the broad scopes are needed. At the time this route was implemented those inputs were unrecovered. They have since been recovered exactly; see [actual full-input recovery and cross-runtime diagnostic](ARTICLE_A_H1_RESTORE_AND_REPLAY_20261208.md). The broad-only route remains useful as an independently executable component.

## Bounded, hash-gated route

The new `scripts/submission/replay_h1_broad.py` is a **local-only verifier and optional numerical replay**. It calls the unchanged `chapter1_h1_traitwise.run_scope`, with the same all-observed stratum, traits, regions, covariates and final nominal finite-cluster inference. It neither changes the original 112-fit replay nor selects new results.

From the repository root, after restoring the exact original progressive archive to a lawful private local workspace, use:

```sh
python scripts/submission/replay_h1_broad.py \
  --flora /private/restore/fixed/canonical/input/chapter1_status_flora.csv.gz \
  --all-audit /private/restore/snapshot/chapter1_trait_state_audit_all.csv.gz \
  --direct-audit /private/restore/snapshot/chapter1_trait_state_audit_direct.csv.gz
```

This command **only verifies hashes** against the original H1 manifest, including the corrected geography and frozen config. It verifies both reference CSV hashes against the unchanged scientific selector. It reports missing inputs and mismatches, exits nonzero if either gate fails, and neither reads trait values into a model nor downloads anything. Config CRLF reconstruction is admitted only if its bytes match the original SHA256 exactly; no working file is rewritten. The paths are examples, not evidence of actual files at these locations.

If lawful access and an independent replay are explicitly approved, repeat the command with `--fit --output /private/new-broad-replay` in the pinned Python 3.12.14 / NumPy 2.3.5 / SciPy 1.18.1 environment. The output directory must be new and outside the repository. It verifies the exact 28-key roster per scope, all successful statuses, discrete sample counts, interpretation and finite numerical fields against the frozen outputs with declared rtol 1e-5 and atol 1e-7. A tolerance pass is not byte-identical re-estimation. No output is written until both scopes pass. The receipt explicitly states WCVP not replayed and rights not certified; no species or island input rows are exported. Do not commit private outputs.

## What this does and does not resolve

- **56 of 112 slots** have a separate executable route without WCVP or TDWG. Broad All is the primary scope, broad Direct the evidence sensitivity.
- The 56 WCVP slots require the exact original range and map, now recovered in owner-only storage. The historical hashes remain documented in [manifest](../results/h1_final_traitwise_t_20261004/manifest.json). The strict numerical replay in the original environment and lawful reviewer access remain open; see the full recovery receipt.
- The original archive and its source permissions, actual access and private numerical replay are **not** certified by adding this route. Tests exercise synthetic hash/roster failures and committed aggregate reference comparisons, not real biological refits. Full H2–H4 replay, provider decisions and lawful anonymous reviewer access remain open.

See the [full historical replay](REPLAY_H1_FINAL_TRAITWISE_T_20261004.md), [current paper handoff](ARTICLE_A_PAPER_SCOPE_20261208.md) and original access/rights receipts. No source transfer, permission, external correspondence, new biological fit or submission.
