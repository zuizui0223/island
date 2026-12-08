# Article A — model-input minimization and permission decision packet (8 December 2026)

**Decision:** technically feasible model-ready H1 reviewer input, but not authorized for sharing. Keep the exact 8 December manuscript/Word/PDF, scientific selector, original inputs and all results unchanged. No new fit, public release, reviewer grant, or email.

## 1. Original-byte check and model-ready input

The seven recovered H1 input hashes, five frozen reference CSV hashes and three original source Git blobs passed. The actual original functions `build_broad_counts`, `_prepare`, `_standardize` and WCVP native-compatibility construction generated every fixed panel; all 112 panel keys, island and trial counts, spatial-cluster counts, WCVP roster counters matched. Ran locally with the recovered recorded-version runtime (Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 2.2.3); no solver/model fit.

For each panel the candidate stores exact float arrays y (positive-state species count), n (informative species count), design (intercept, standardized log area, climate PC1–4 and log isolation), and locally recoded spatial clusters (lexical order of cluster sums retained). The 112 compressed NPZ files total 4,186,992 bytes. Readback with allow_pickle=False confirmed exact equality to every original model-input array and equality of all cluster memberships. No species names, island IDs, original block IDs, raw environmental covariate values or source rows are written. These are model-ready inputs, not a mathematically proven minimal representation or independent audit of upstream occurrence/trait assembly. Strict historical fit reproduction remains failed, even though this input roundtrip passed.

Exact executed script: [build_h1_review_input_candidate.py](build_h1_review_input_candidate.py), Git blob a1c058179c13ce2ea29baa071b0412c791fc679f; aggregate local receipt SHA256 fca7474d4e7327049e98e970b091a2c25c263045cd375362026bca98afe31954. All arrays and the panel-level manifest were kept in the owner-only local workspace, not committed or uploaded. Regenerate from the existing owner-only backups when needed, using the script and recorded runtime. This local candidate is not durable private Drive storage. Do not run on protected data in public CI.

## 2. Disclosure screen — not anonymous

| Scope | Model input rows | Single informative species | At most five | At most five and all same state |
|---|---:|---:|---:|---:|
| Broad All | 26,481 | 3,204 | 7,412 | 5,167 |
| WCVP All | 14,141 | 1,504 | 3,902 | 2,660 |
| Broad Direct | 25,702 | 3,305 | 7,612 | 5,154 |
| WCVP Direct | 13,589 | 1,669 | 4,138 | 2,746 |
| Total | 79,913 | 9,682 | 23,064 | 15,727 |

Counts are island × model slots, not distinct islands or species. Every design row is unique within its panel. Removing explicit IDs is not anonymization: public geographic covariates, assemblage lists, ranks and multiple panels could allow linkage. No external linkage or successful re-identification experiment performed. For overlapping islands within the same evidence scope, WCVP is a subset of Broad. All 27,730 comparable island-model rows obey the subset count constraints; 22,639 positive-denominator Broad-minus-WCVP differences include 2,595 single-species differences (7,382 with at most five species, 4,436 with at most five all the same state). These are arithmetic risk screens assuming linkage, not proofs of actual identification. A small-cell threshold alone cannot guarantee privacy or source-rights compliance. Do not suppress/round rows and then claim exact reproducibility.

## 3. Prioritized source-specific decision scope

Rechecked the actual original rights archive 10186293306 and source archive 10154261753 (SHA256 pins and full CRC passed), and separate scientific-ledger archive 10042377593 (SHA256 and CRC passed). 176,413 pending rights-review cells, 46,274 authorized, 1 semantic review, 63,174 pending cells with exactly one blocker. No status promotion. The following overlap-aware conditional ceilings assume that every blocked lineage within each listed family is fully authorized and that existing other constraints are already satisfied. They are not actual permissions, H1 sample sizes, or additive family incidence counts.

| Hypothetical cleared families | Additional v1 cells | Additional reproductive cells | Total authorized if all assumptions met |
|---|---:|---:|---:|
| FloraWeb/BiolFlor only | 1,842 | 1,433 | 48,116 |
| Pladias only | 3,585 | 188 | 49,859 |
| Both | 7,220 | 2,699 | 53,494 |
| Both + every relevant Europe PMC article-specific blocker | 8,460 | 3,813 | 54,734 |

Both together could raise the reproductive-axis ceiling from 1,382 to 4,081 of 48,497; even the third hypothetical resolution only reaches 5,195. The remaining cells need separate decisions. The v1 crosswalk is not exact historical H1 lineage authorization. Do not treat a database or portal as a single licence owner. In the frozen direct reproductive ledger the six Pladias lineage IDs resolve as: feature 145, 1,607 records (1,413 mating system, 194 self-incompatibility); feature 242, 49 cleistogamy; features 319, 323, 9, 7, zero direct reproductive records. The numbers refer to our mapped trait rows, not necessarily the current official feature names/versions or original records. Request historical feature identity, citations and underlying provider decision.

Exact executed [permission_scenarios.py](permission_scenarios.py), Git blob 4d4558574eed78bf650630fa1b523962c0dc61b5. [Combined aggregate receipt](AGGREGATE_RECEIPT.json). No private species rows or per-provider attachments included.

## 4. Explicit access decision to obtain from editor and providers

- **A — shareable results and code:** current already-cleared derivative, verified public aggregate output and original code subject to their specific licenses, citation/DOI, and actual anonymous editorial route. No claim that this alone refits the paper.
- **B — minimized model inputs:** request explicit provider authorization for the model-ready derived counts and editorial approval for controlled reviewer access; explain small-cell and linkage risks. If permitted, grant only scoped access in an approved environment with identity/role checks, time limitation and reviewed egress. These controls are a proposal, not an already deployed or authorized service.
- **C — upstream audit:** source-level licensed species traits, occurrence-to-island reconstruction and original source lineages may still require authorized provider-mediated access, additional provenance, or a separate agreed procedure. B cannot verify all upstream coding/selection or H2–H4 extensions. No H1-only package can certify the entire paper. Source-specific licence conditions may preclude even controlled access; ask before any transfer. Do not offer data on author request as the entire solution.

Official recheck 8 December: [Royal Society data sharing](https://www.royalsociety.org/journals/ethics-policies/data-sharing-mining/) requires accessible code and supporting inputs, prior editor agreement on restrictions, and does not accept request-only availability as a default. [Pladias rules](https://www.pladias.cz/en/homepage/rules), updated 14 April 2022, distinguish research use from third-party transfer, require provider decisions and upstream citations, and substantial-use consultation. [UFZ BiolFlor access page](https://www.ufz.de/index.php?de=38567&m=0) confirms registration after migration and access contact, not redistribution permission. [General Royal Society author guidance](https://www.royalsociety.org/journals/authors/author-guidelines/) confirms Word for Proceedings B and delegates length to journal-specific instructions; current journal-specific limit still not verified. [Marshall et al.](https://www.nature.com/articles/s41586-026-11325-6) cites data/code DOI 10.5281/zenodo.23222636; Zenodo and DataCite endpoints still inaccessible during recheck, exact deposit licence unresolved.

**Next external action:** corresponding author confirms identity, institution, collaborators, exact request scope and permission to send the existing updated [editor enquiry](../../submission/prsb_current/DATA_ACCESS_GATE.md) and two provider enquiries. No attachments initially; no raw or candidate data transfers. Obtain actual permission and editor response before marking any legal/review-access gate passed. Do not rerender unchanged paper or rerun H1.
