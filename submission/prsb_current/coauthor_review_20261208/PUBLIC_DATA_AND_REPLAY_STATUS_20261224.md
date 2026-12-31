# Article A — public data and verified analytical replay (2026-12-24)

## Release status
- The already deposited rights-filtered derivative is recorded at DOI [10.5281/zenodo.22704973](https://doi.org/10.5281/zenodo.22704973), 46,274 resolved species-by-axis cells.
- The full historical trait ledger was recovered from the owner-only backup: 222,688 resolved of 318,885 possible cells. Four original archive checksums and CRCs passed, as did the locked axis hash; direct-audit rows: 133,421.
- The arithmetic remainder is 176,414 cells (222,688 − 46,274). It is outside the cleared derivative, not a finding that every cell is legally non-redistributable: source-wise terms/permissions are unresolved or restrictive. The original SI distinguishes 176,413 cells awaiting source-specific rights review plus one cell awaiting semantic review (176,414 in total); both categories are outside the cleared derivative.
- Do not publish the full backup, direct audit rows, restricted source snapshots, or row-level derivatives that expose restricted values unless their specific redistribution basis is established. Public availability to read or use for research is not the same as an open redistribution license. A DOI for the full ledger or new software/results deposit has not been minted here.

## What readers can verify now
1. [Source register and identifiers](prsb_preflight_20261222/source_register.tsv), [173 DOI tokens](prsb_preflight_20261222/trait_source_doi_index.tsv), [103 GBIF downloads](prsb_preflight_20261222/Table_GBIF_download_citations.csv) and [input validation](prsb_preflight_20261222/verify_reconstruction.py).
2. [Public-source flora recovery](source_reconstruction_full_flora_refit_20261224/README.md): all 103 archives retrieved; 1,038,643/1,039,757 historical reference pairs recovered (99.8929%) in the primary replay. Eight-block reference-assisted matching recovers the remaining 1,114 keys; 100% reference coverage is not independent or byte-identical reconstruction. Gaps in trait coding remain.
3. [Original H3b numerical replay](private_backup_replay_20261224/README.md), [aggregate receipt](private_backup_replay_20261224/receipt.json), [replay code](private_backup_replay_20261224/replay.py). On original parent effect rows with the original minimum-two scoring rule, all six frozen estimates, standard errors, p values, and counts agreed to the prescribed numerical tolerance.

| Original H3b primary score | Matched species | Estimate | Two-sided p |
|---|---:|---:|---:|
| Reproductive assurance | 455 | −0.2983005682 | 0.0039573542 |
| Floral accessibility | 143 | −0.2956595901 | 0.0218734919 |

The supplemental-only reproductive association is weaker and not significant (−0.0995258662, p=0.2896187423). These are associations, not evidence that the two routes are causal or identical in magnitude. The owner-only replay establishes analytical identity for H3b, not clean-room upstream reconstruction, nor full strict H1 replay. Previously verified Fig. 4/5 display fits remain unchanged. [Public-source checks](source_reconstruction_six_component_20261224/README.md) remain sensitivity analyses, not substitutes for the frozen main estimands.

## Publication route
- Preserve the original ledger and hashes; retain the existing open derivative and original source citations. This public GitHub record adds code and aggregate receipts without exposing restricted rows.
- Continue cell-lineage rights review for the remaining material; add newly cleared cells to a versioned derivative only once their redistribution basis is documented. Distinguish factual author-generated classifications from copied source material and verify the actual source terms, rather than imposing an automatic permission requirement on every public source.
- Provide the versioned source retrieval/coding and statistical pipeline, dependency lock and aggregate outputs in a permanent code/results deposit; no claim that the derivative alone refits every model.
- For any residual unavailable inputs, arrange an editorially accepted lawful reviewer-access route before submission. See the [Royal Society data sharing policy](https://www.royalsociety.org/journals/ethics-policies/data-sharing-mining/). Owner-only Drive access is not public or reviewer access. No private URLs, archives or credentials are included here.
- [Updated availability draft](prsb_preflight_20261222/DATA_AVAILABILITY_DRAFT.md). This is an availability-status update, not a change to scientific analysis selection. Existing Word/PDF files are unchanged and must be regenerated after author review of the final availability statement.
