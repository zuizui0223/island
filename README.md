# Island — Article A: DB2.0 V9 frozen writing baseline

**2 January 2027 — active writing route:** [Article A DB2.0 V9](submission/prsb_current/article_a_db2_v9/README.md). The author has fixed V9 for manuscript development, using the 4,379-flora union. [Version lock](config/article_a_db2_v9_lock.json) and replayed aggregate results are authoritative for the V9 focal endpoints. [V10–V24 legacy archive](legacy/db2-v10-v24/README.md) retains all exploratory work. The older manuscript packages and scientific baseline below remain historical/editorial parents, not regenerated V9 products. No new acquisition is planned for this paper.

**Article B code transfer (8 December):** [Island-B](https://github.com/zuizui0223/island-B) is the separate manuscript/analysis home. The general six-pair prediction scripts and three dedicated workflows are no longer active here; [exact handoff and custody boundary](docs/ARTICLE_B_CODE_HANDOFF_20261208.md).

**29 December 2026 — Article B radiation analysis relocated:** [v144–v149 active analysis in island-B](https://github.com/zuizui0223/island-B/tree/analysis/b-own-db-radiation-v149/analysis/b_own_db_radiation_v149) (migration commit `36d10c05f0752e914c32a450c9a5441c2c5869ba`). All future B development belongs in island-B. Island is exclusively Article A and canonical source-data custody; historical B runs and branches are provenance, not active research routes. Restricted source records remain under their existing access controls; no raw data or permission is transferred.

## Reproductive assurance, floral reassembly and pollination constraints across the world's islands

**One paper, one repository.** This repository is the research and reproducibility home of Article A: a global study of reproductive traits, floral assemblage composition and contemporary pollen-supply constraints along island isolation gradients. It is not a general floral-diversity or plant–pollinator network project.

> **Current author-review route (8 December 2026):** the 8 December reproducibility revision of the focused Article A manuscript (verified 7 December parent merged through [PR #382](https://github.com/zuizui0223/island/pull/382)). This is the working route for author review, not final approval of the manuscript or a change to the frozen scientific or editorial selectors.
>
> **Active journal first-shot (30 November 2026): Proceedings of the Royal Society B: Biological Sciences (PRSB)**. Not submitted; author review, lawful source/reviewer access and journal-specific checks remain open.

## Read the paper

> **Coauthor discussion first:** [8 December clean reading draft](submission/prsb_current/coauthor_review_20261208/README.md) — [main](submission/prsb_current/coauthor_review_20261208/MANUSCRIPT.md) and [supplement](submission/prsb_current/coauthor_review_20261208/SUPPLEMENTARY_INFORMATION.md). Numerical results are unchanged; the separately delivered Word/PDF discussion package is not an approved submission or public deposit. The verified reproducibility revision below is its numerical parent.

| Material | Entry point |
|---|---|
| Current manuscript | [Article A — focused main](submission/prsb_current/article_a_pollinator_reassembly/MANUSCRIPT_POLLINATOR_FOCUSED_20261208.md) |
| Supplementary information | [Article A — focused SI](submission/prsb_current/article_a_pollinator_reassembly/SUPPLEMENTARY_INFORMATION_POLLINATOR_FOCUSED_20261208.md) |
| Previous verified Word/PDF package (7 December parent) | [7 December run 47774068840, artifact 16038533940](https://github.com/zuizui0223/island/actions/runs/47774068840/artifacts/16038533940) (17 main + 33 SI pages; six main and ten supplementary figure PDFs; 35 references; independent package readback passed) |
| Current verified Word/PDF author-review package | [8 December revision](https://github.com/zuizui0223/island/actions/runs/48014778265/artifacts/16146434074) (17 main + 34 SI pages; 65 manifest files; [independent readback](https://github.com/zuizui0223/island/actions/runs/48014778265/artifacts/16147700479)) |
| Evidence and final work | [Article A author handoff](docs/ARTICLE_A_PAPER_SCOPE_20261208.md) |
| Scientific reproduction | [Evidence map](submission/chapter1_current/H1_H4_EVIDENCE_MAP.md), [paper pipeline](docs/PAPER_PIPELINE.md), [scientific selector](config/chapter1_submission_current.json) |

The 8 December text is the working author-review candidate, not a released paper. The 7 December archive is exact historical provenance, not a render of the revised text. See the [revision and remaining author decisions](docs/ARTICLE_A_REPRODUCIBILITY_REVISION_HANDOFF_20261208.md). The 6 December verified separated package and all earlier variants remain available as provenance; the 7 December text-only revision of that earlier variant is not the focused package.

## Research question and findings

Does isolation favour recurrent reproductive capacity while floral composition responds in different ways, and are these assemblage patterns consistent with contemporary reproductive constraints?

| Manuscript hypothesis | Current evidence and limits |
|---|---|
| H1 — Reproductive and floral composition | Self-compatibility is positively associated with isolation in all four regional broad All analyses and WCVP-compatible All sensitivity. The seven-trait analysis uses 28 nominal, two-sided unadjusted tests per scope; other traits vary. No universal composite score or formal regional slope contrast is claimed. |
| H2 — Floral reassembly beyond measured reproductive traits | Adjusted accessibility is FDR-supported in northern high latitudes (q = 0.00243) and tropical All (q = 0.01913), not ordinary tropical Direct-only (q = 0.1267). Tropical radial–deep joint composition and genus accounting reveal additional structure, with evidence-grade and support limitations. Conditioning does not identify mediation. |
| H3a — Pollen limitation | GloPL full gradient beta = +0.09191 (p = 0.01594); offshore-only beta = +0.22031 (p = 0.02459). Separate standardisations; supplemental-only sensitivity unsupported. This is contemporary pollen limitation, not pollinator abundance loss. |
| H3b — Contemporary functional correspondence | Exact-species reproductive-assurance and accessibility scores associate with lower pollen limitation (beta = −0.29830 and −0.29566). Autonomous selfing is supported; SC alone is not. Trait-by-isolation moderation was unsupported. H3a/b share GloPL. |
| H4 — Matched animal-side context | Retrospective Marshall bee richness correspondence: northern shallow/open depth associated with lower native bee richness, including after SC adjustment. Tropical association, direct regional contrast, marginal northern isolation–depth slope and specific channel mechanisms unsupported. Genus accounting is descriptive; richness is not effective service. |

The manuscript's H3a/H3b correspond to frozen H3/H4 respectively. Its animal-side H4 is an editorial integration of completed developmental analyses, not a new confirmatory H4 in the frozen selector.

## Data and reproducibility

- Corrected analysis universe: **8,264 island units**; broad H1 union: **4,379 islands**.
- Trait ledger: **106,295 species**, **222,688 / 318,885 resolved species-axis cells (69.83%)** across colour, structural complexity and reproductive assurance.
- GloPL: **2,969 experiments / 1,248 sites / 919 publications**.
- GSHHG 2.3.7 source-matched coastline geography; 1,113 spurious island zero distances repaired; 996 true continental GloPL zero sites retained. This is a retrospective measurement correction.
- [Database construction](docs/DATABASE_BUILD.md), [database release boundary](DATABASE_RELEASE.md), [final H1](results/h1_final_traitwise_t_20261004/), [corrected H2–H4](results/geography_20260924/), [H1 replay](docs/REPLAY_H1_FINAL_TRAITWISE_T_20261004.md), [geography replay](scripts/geography_correction/README.md).

> **8 December H1 recovery and numerical diagnosis:** all seven frozen input hashes and the three recorded numerical package versions match. Both private runs converged for 111/112 models (93/112 within all-field tolerance), with unchanged sign and nominal decisions among converged fits. All 19 nonpassing slots hit the concentration upper bound; the four fixed controls did not. [Recorded-version replay and boundary diagnosis](docs/ARTICLE_A_H1_RECORDED_VERSION_DIAGNOSIS_20261208.md). Strict numerical reproduction did not pass; no rights changed.

[Model-ready reviewer input and rights preflight](research/article_a_review_access_20261208/README.md): all 112 H1 input arrays matched; no new fit or sharing. Small-count and cross-panel disclosure risks preclude automatic public release. Both priority provider families could conditionally unlock 7,220 cells; none newly authorized.

Only 46,274 of 222,688 resolved cells are cleared for redistribution in the current derivative (1,382 of 48,497 reproductive cells). The derivative cannot replace the full frozen analysis input. See the [data access gate](submission/prsb_current/DATA_ACCESS_GATE.md) and [submission preflight](submission/prsb_current/article_a_separated/SUBMISSION_PREFLIGHT_20261206.md). The package readback verifies aggregate integrity, not full original-input replay or legal access.

## Repository scope

| Path | Purpose |
|---|---|
| `submission/prsb_current/article_a_pollinator_reassembly/` | Current Article A author-review source, figures and evidence boundaries |
| `submission/chapter1_current/` | Immutable scientific baseline, including [MANUSCRIPT.md](submission/chapter1_current/MANUSCRIPT.md) |
| `config/`, `data/`, `analysis/`, `results/` | Frozen selectors, own-flora data custody, analysis and evidence |
| `src/`, `scripts/`, `tests/`, `.github/` | Reproducible computation, validation, historical replay and data maintenance |
| `research/`, `legacy/`, `docs/` | Provenance, scoped evidence checks and archived analyses; not alternative active manuscripts |

Publication ownership is distinct from data custody. [island-B](https://github.com/zuizui0223/island-B) owns rare-profile geometry/repertoire and the general matched-marginal joint-profile prediction family transferred on 7 December. The A-specific tropical isolation/depth–symmetry and source-relative architecture analyses stay here. [FD](https://github.com/zuizui0223/fd) owns its independently sourced visitor-network manuscript; [izu-core](https://github.com/zuizui0223/izu-core) is separate mechanistic work. Shared observations are not independent replication. Canonical own-flora source custody and restricted source-access infrastructure remain here under the [source-first policy](docs/source_first_research_ownership_20261128.md); B-specific analysis code, aggregate outputs and future development belong in island-B. The source custodian may supply authorized read-only inputs without making island an active B research repository. No restricted rows or access rights are transferred.

New work belongs here only if necessary for Article A or its shared-data integrity/replay obligations. Keep unrelated manuscript development in its designated repository, retain failed tests and historical sources, and do not promote results or alter frozen inputs by default. The 8 December independent-function exploration [PR #385](https://github.com/zuizui0223/island/pull/385) remains a separate draft, not a prerequisite to author review.

## Submission and history

[Author handoff and open gates](docs/ARTICLE_A_PAPER_SCOPE_20261208.md) · [PRSB author preparation](submission/prsb_current/README.md) · [editorial selector](config/chapter1_editorial_target.json) · [A/B allocation](submission/prsb_current/article_a_pollinator_reassembly/PUBLICATION_REALLOCATION_20261207.md) · [historical routes](docs/CURRENT_RESEARCH_ROUTES.md).

### Superseded v14 surface (provenance)

The v13/v14 result locks, older Q1 and EL/GEB editorial packages, prior separated and pollinator-reassembly variants are audit/replay sources, not current manuscript instructions. The historical alpha1 database retains its 8,265-unit acquisition contract. See [history index](docs/CHAPTER1_HISTORY.md), `legacy/chapter1-pre-v13/`, and the [previous root README](https://github.com/zuizui0223/island/blob/fb3875bafa9f85db79d81d2131962b5e1989e29c/README.md). Historical workflows remain manual-only where already required. No files, branches, frozen results, selectors or permissions were deleted or changed by this navigation update.


**8 December — completed boundary sensitivity:** [112-slot active-face audit](research/h1_boundary_sensitivity_20261208/README.md) retained all coefficient signs and nominal decisions; 112/112 satisfy fixed score/KKT/curvature criteria (101 solver success flags, 11 non-progress flags). Strict frozen numeric replay remains failed. No change to frozen scientific results or rights.
