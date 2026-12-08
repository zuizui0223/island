# Island — Chapter 1 corrected submission baseline

> **Current author-review routes (5 December 2026):** [Article A separated PRSB candidate, Article B, protected B analysis, and FD/AG external manuscript](docs/CURRENT_RESEARCH_ROUTES.md). The frozen scientific selector and active PRSB journal choice below remain unchanged; review the linked PRs rather than assuming main contains the latest manuscript.

> **Active journal first-shot (30 November 2026): Proceedings of the Royal Society B: Biological Sciences (PRSB)**. See [PRSB author workspace](submission/prsb_current/README.md) and [active editorial selector](config/chapter1_editorial_target.json). PRSB conversion and author/data-policy gates remain pending; not submitted. The verified GEB review (PR #370) and older EL/GEB editorial files are retained as provenance/fallback candidates, not active submission instructions. The scientific H1–H4 selector and frozen results remain unchanged.

> **Current scientific surface: corrected geography + traitwise H1, no composite score (4 October 2026).**
> Use `config/chapter1_submission_current.json` as the machine-readable selector.
> The uncorrected v14 and v13 surfaces are preserved only as provenance.

## Start here

1. [H1–H4 publication evidence map](submission/chapter1_current/H1_H4_EVIDENCE_MAP.md) — claim, estimand, regional pattern, source and inferential ceiling
2. [PRSB author preparation and pinned verified review source](submission/prsb_current/README.md) — [frozen scientific manuscript (provenance)](submission/chapter1_current/MANUSCRIPT.md)
3. [Current submission contract](config/chapter1_submission_current.json)
4. [Corrected geography audit and historical September replay](docs/chapter1_corrected_submission_20260924.md)
5. [Final H1 + WCVP results](results/h1_final_traitwise_t_20261004/)
6. [Corrected H2–H4 result tables](results/geography_20260924/)
7. [H1 traitwise replay instructions](docs/REPLAY_H1_FINAL_TRAITWISE_T_20261004.md)
8. [Compact paper pipeline](docs/PAPER_PIPELINE.md)
9. [Historical / superseded surface index](docs/CHAPTER1_HISTORY.md)

## Research boundary with FD (source-first, 28 November 2026)

All research dependent directly or transitively on the project GBIF flora, integrated traits or own-data cohort selection belongs to island, including floral FD, joint architecture, animal-channel models and GIFT mainland comparisons. FD hosts verified external-source-only studies. GloPL H3 remains independent supporting evidence in Chapter 1. See [source-first policy](docs/source_first_research_ownership_20261128.md) and [integrated evidence review](research/fd_own_db/current/functional_reassembly_20261128/INTEGRATION_REVIEW.md). This supersedes island #355 / fd #76. Frozen science and prior GEB review unchanged.

## Scientific role in the dissertation

Island is the plant-side research programme: how insular plant assemblages vary in reproductive systems, floral traits and their combinations along geographic gradients. The current Chapter 1 analysis combines project GBIF flora/traits with GloPL supporting ecological context. Animal-channel analyses dependent on the project flora remain here under the source-first rule, including the existing S12 mixed-input evidence and limitations.

The complementary [FD repository](https://github.com/zuizui0223/fd) focuses on external-source plant–visitor networks and visitor morphology: whether plant-associated traits recur across spatial visitor-species turnover, and how morphology is associated with particular plant partners. FD has one general manuscript in author review, not a second island comparison paper. Its Bombus results are record-conditional morphology associations, not evidence of actual pollinator disappearance, reproductive substitution or a causal explanation of island floral change. The Caribbean finite-network example is a methodological limitation, and the registered same-plant inter-island feasibility census did not meet support.

The dissertation connects these complementary perspectives through Chapter 2's theoretical question about responses to altered visitor channels and Chapter 3's proposed Izu field tests of floral traits, actual visitation, matching and reproductive outcomes. This is a synthesis and research hypothesis, not a causal chain already demonstrated by the separate papers. The standalone manuscripts need not cite each other before publication.

The source-first rule, GloPL H3 supporting-evidence exception, existing mixed-source archive and H1–H4/S12 evidence remain unchanged. External-only floral analyses may belong to FD; own-flora-dependent animal analyses belong to island. Shared external observations are not independent replication merely because the endpoints differ. The current PRSB Chapter 1 baseline remains selected. A possible division into distinct plant-side publications is an author decision after overlap review, not a new publication instruction.

## Current baseline

- analysis universe: **8,264 island units**;
- broad H1 union: **4,379 islands**;
- plant species: **106,295**;
- resolved trait cells: **222,688 / 318,885 = 69.83%**;
- GloPL: **2,969 experiments / 1,248 sites / 919 publications**;
- geographic exposure: minimum source-matched GSHHG 2.3.7 coastline separation on a mean-radius sphere;
- **1,113** spurious island zero distances repaired;
- **996** true continental GloPL zero-distance sites retained.

The geography repair is a post-hoc measurement correction selected as the primary exposure baseline. It is not a new prospective confirmation.

## Current H1–H4 result spine

### H1 — Final seven-trait finite-cluster analysis

All 112 fits converged. Primary All evidence supports 17 of 28 individual associations at nominal two-sided P < 0.05, the same set of significant traits as the original poster's normal approximation. Self-compatibility increases with isolation in all four regions (P = 0.00569, 0.00671, 0.01812 and 0.01123 in northern mid-latitude, northern high-latitude, tropical and southern extratropical floras, respectively). Selfing mating system increases in the first three regions. Autonomous selfing increases in northern high latitudes and the tropics. Generalized form increases in northern mid-latitudes, the tropics and southern extratropics; actinomorphy increases in northern high latitudes and the tropics. Shallow/open tubes increase in northern high latitudes but decrease in southern extratropics. Plain colour increases in southern extratropics.

In WCVP All, 10 of 28 individual associations meet the same nominal threshold. Increasing self-compatibility remains supported in all four regions. Northern-high autonomous selfing, actinomorphy and shallow/open tubes remain positive and supported; tropical actinomorphy remains supported. Plain colour increases in both tropical and southern extratropical WCVP floras. Several broad-flora associations, including the southern shallow/open-tube decrease, no longer meet the threshold. This can reflect changed composition, precision and coverage, rather than proving an introduced-species mechanism. Direct-only yields 15/28 supported associations in broad flora and 11/28 in WCVP flora. Complete coefficients, intervals and unadjusted p values are reported in results/h1_final_traitwise_t_20261004/traitwise_results.csv.

### H2 — Conditional decomposition
Reproductive assurance is separated from additional floral responses. With finite-cluster t references and the same frozen BH family, selfing-adjusted accessibility is FDR-supported in northern high latitudes (q = **0.00243**) and tropical all-analysis (q = **0.01913**). Tropical Direct-only accessibility remains positive but is **not** FDR-supported (q = **0.1267**). Colour and colour × architecture responses remain region dependent.

### H3 — Supporting ecological context
Experimental pollen limitation increases with corrected geographic isolation in both the full continental-plus-offshore analysis (`beta=0.09191`, `SE=0.03806`, finite-publication two-sided `p=0.01594`) and a post-hoc offshore-only analysis (`beta=0.22031`, `p=0.02459`). This supports an association with contemporary pollen-supply constraints, **not a measured decline in pollinator abundance**. The two distance coefficients use different within-sample standardizations and are not magnitude-comparable. Measurement-definition sensitivities, including an unsupported supplemental-only subset, remain in Supplementary Table S5 rather than the main figure. The updated Figure 6 SVG/PDF is generated from both frozen H3 gradients.

### H4 — Functional compatibility
Exact-species post-hoc functional triangulation links both H2 trait families to lower current pollen limitation:

- reproductive assurance: `beta=-0.29830`, finite-publication `p=0.00417`;
- generalized accessibility: `beta=-0.29566`, finite-publication `p=0.02334`.

H4 remains an association, not causal mediation.

## Database

The trait database denominator remains **106,295 species × 3 raw axes = 318,885 species-axis cells**:

1. flower colour;
2. floral structural complexity;
3. reproductive assurance.

Trait construction and provenance are documented in [docs/DATABASE_BUILD.md](docs/DATABASE_BUILD.md).

The historical alpha1 database bundle retains its original **8,265-unit** contract for exact replay. That historical acquisition universe is not the corrected Chapter 1 analysis universe.

## Active repository map

```text
README.md
config/chapter1_submission_current.json
submission/chapter1_current/
  H1_H4_EVIDENCE_MAP.md
  MANUSCRIPT.md
  FIGURE_CAPTIONS.md
  COVER_LETTER_DRAFT.md
  PACKAGE_MANIFEST.md
  SUBMISSION_CHECKLIST.md
docs/chapter1_corrected_submission_20260924.md
docs/PAPER_PIPELINE.md
docs/DATABASE_BUILD.md
results/geography_20260924/
scripts/geography_correction/
src/island_v2/
tests/
legacy/
```

## Superseded v14 surface (provenance)

The reproduced v14 surface is retained for audit and historical replay only:

- `config/chapter1_v14_canonical_result_lock.json`;
- `docs/chapter1_manuscript_full_v14_reordered_hypotheses_20260918.md`;
- `docs/chapter1_submission_freeze_v14_20260918.md`;
- `.github/workflows/run-chapter1-v14-reordered-hypotheses.yml`.

It must not be used as the current submission result surface.

Superseded v8–v14 publication/promotion/render workflows are retained as **manual-only historical replay**; `tests/test_chapter1_historical_workflows_manual_only.py` prevents automatic push/PR/schedule triggers from being reintroduced.

## Frozen v13 parent paper surface

v13 remains immutable parent provenance beneath v14. Pre-v13 publication branches are archived under `legacy/chapter1-pre-v13/`.

The historical v13 manuscript (`docs/chapter1_manuscript_full_v13_global_pollination_constraint_20260917.md`), result lock (`config/chapter1_v13_unified_island_syndrome_result_lock.json`) and figure synchronization (`docs/chapter1_v13_submission_figure_sync_20260917.md`) remain inspectable provenance, not current submission instructions. The active H1–H4 evidence includes reproductive assurance and floral accessibility as distinct response dimensions.

## Claim ceiling

The current submission may claim **self-compatibility increasing with isolation in all four regional traitwise analyses** (also in WCVP regional-native-compatible sensitivity), other **region-dependent floral responses**, conditional decomposition, an independent experimental pollen-limitation gradient, and **post-hoc** functional compatibility. The selected H1 uses **no pooled global syndrome score or formal between-region slope test**; its 28 individual tests are nominal two-sided and unadjusted.

It must not claim:

- historical causal mediation from pollen limitation to trait evolution;
- global pollinator abundance or visitation decline;
- a universal named pollinator mechanism;
- universal four-region support or uniform positive change in every H1 trait;
- tropical Direct-only H2 accessibility as FDR-supported after correction;
- within-lineage evolution rather than assemblage composition;
- corrected geography as prospective confirmation.


## Research ownership (2026-11-25)

Analyses using the project's own GBIF occurrence flora, integrated trait ledger or derived aggregates (including mixed-source models) are owned by this repository. Standalone external-database-only studies belong to [fd](https://github.com/zuizui0223/fd). See [source ownership](docs/fd_data_ownership_20261125.md), [verified archive of former fd research](research/fd_own_db/README.md) and [current syndrome research workspace](research/fd_own_db/current/plant_syndrome/README.md). These historical research files do not modify the active PRSB editorial target or scientific selector or constitute new scientific claims.
