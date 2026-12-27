# First manuscript for supervisor review — 27 December 2026

**Status:** Internal first draft for scientific feedback, not a submission-ready manuscript. No analytical estimates or populations were changed.

## Narrative and claim-evidence checks

Title: Reproductive assurance and floral accessibility as distinct responses to island isolation. H1, H2, H3 and H4 are four coequal research questions, not a primary hypothesis and three supporting tests. The evidence remains heterogeneous in scope and strength; no causal pathway or general regional contrast is inferred.

- **H1 / Figure 2:** All-evidence self-compatibility coefficients are positive in every region; their nominal two-sided P values are 0.005685, 0.006709, 0.018117 and 0.011233 (Table S2). WCVP-compatible floras also retain all four positive nominal associations. This is a recurring compositional association, not realised selfing or family-wise evidence.
- **H2 / Figures 3–4:** Region-specific adjusted accessibility (All q = 0.00243 north high latitudes; 0.01913 tropics); complete-three-component Direct sensitivity q = 0.03759 in both. The ordinary Direct tropical q = 0.1267 is retained. Tropical paired depth–symmetry slope 0.02762 (Holm p = 0.0002206); the cross-region contrast is sensitive to joint reweighting and High-only evidence did not reproduce the focal relationship. Distinguishes statistical conditioning from causal pathways.
- **H3 / Figure 5:** 2,969 records, 1,408 cells, 919 publications; primary distance beta = 0.09191, p = 0.01594. Both score estimates come from the exact H2 Direct predictors (assurance -0.29830, p = 0.00417; accessibility -0.29566, p = 0.02334), separate species cohorts. No equivalence claim. Supplemental-only assurance and H3a sensitivities are not supported. Positive-distance sites are not verified islands.
- **H4 / Figure 6:** Northern shallow/open endpoint conditional on isolation, then SC (beta -0.047819 / -0.044626, Holm p = 0.041489 / 0.048682). Tropical association and direct regional contrast unsupported. Post-hoc context rather than mediation, effective service or an explanation of all regional responses.

Numerics checked against the anonymous aggregate package (Table S2, S3, S4_complete, S5, S6a, S8a and S14; H4 matched-link panels). The standalone aggregate validation passed. This is a claim/figure audit, not a new raw-data refit.

## Graphics and journal audit

Current official Royal Society author guidelines: https://royalsociety.org/journals/authors/author-guidelines/ ; supplied Proceedings B submission checklist; editorial length change: https://pmc.ncbi.nlm.nih.gov/articles/PMC9811630/ .
- Word document, anonymised core metadata, six numbered/cited figures with captions; 6 keywords; abstract <200 words. The manuscript word count including references and captions is 6,181, excluding the later title page. It leaves headroom within the 10,000-word figure-inclusive length estimate; 16 review-layout pages are not the same as published pages.
- Main separate PNGs: Fig. 1 450 dpi; Figs. 2–6 400 dpi. At the existing embedded width, effective resolution is >400 dpi. Fig. 1 serif labels enlarged to at least 7.8 pt at 175 mm; figure source remains reproducible. Other figures retained frozen predictions, observed bin means (not individually plotted raw records), intervals and distinct line types. Panel letters in Figures 2–3 were moved inside the axes to avoid vertical-label overlap. All complete source figures retained; final rights/credit confirmation remains with authors.
- Figures 1–6 trace design, H1, H2, H2 paired architecture, H3a/b, H4. SI retains the original quantitative sensitivity details and archived aggregate files.

## Before actual journal submission

1. The supervisor and authors should verify and revise the scientific argument and all AI-assisted text themselves. Current Royal Society AI policy (https://royalsociety.org/journals/ethics-policies/artificial-intelligence/) allows disclosed, author-verified drafting assistance and reproducible code-assisted figures, but not primarily GenAI-generated submitted text. Draft AI disclosure included; final tool/model records and necessary prompts, outputs and verification steps must be supplied, as applicable.
2. Complete title page (names, affiliations, CRediT, funding, conflicts, acknowledgments), ORCID and reviewer choices; do not invent or place identifying details in anonymous review files.
3. Resolve data accessibility: the 46,274-cell open derivative cannot refit the entire frozen dataset. The aggregate reviewer package is not a full raw-data replication archive. Complete source-specific rights and anonymous lawful reviewer access, exact accessions, software dependencies and durable data/code deposition before submission; consult the editorial office if necessary. Strict full H1 replay remains incomplete.
4. Final author check of bibliography and source conditions (not all 173 DOI lineage entries have been independently re-verified for bibliographic/access details in this audit).

## Figure 4c revision

Matched before/after slopes and pointwise 95% spatial-cluster confidence intervals for SC (188 islands) and autonomy (106 islands) exported directly from the frozen FLORAL_AXIS_H2_RESULT.json, all_recorded / pair_carriers. No new model fitting; other non-reproductive covariates and island masks retained. Figure 4c displays slopes in percentage points per tenfold increase in (1 + distance). New aggregate CSV and renderer validated.

## Six-figure narrative audit

All six PNGs embedded in the previous Word document were checked visually and matched the GitHub figure blob hashes. Figure 1 remains the data-linked hypothesis map; Figure 2 remains the H1 baseline; Figure 3 now displays only the focal assurance-adjusted accessibility curves (the reproductive score curves and coefficient estimates remain archived and in Figure S12/Table S3); Figure 4 retains the matched before/after comparison; Figure 5 makes the pollen-addition response and the two score axes explicit; Figure 6 uses the adjusted CI ribbon, with the unadjusted-for-SC fit as a dashed reference. No predictions or inferential tests were changed. The revised main text emphasizes the biological findings, retains evidence-grade and regional qualifications where necessary, and uses the SI for detailed checks. Reviewer data/code remain aggregate replay, not a full raw input refit.

## Four-pillar final revision (2026-12-25)

Editorial comparison: Zhao et al. 2024 (10.1098/rspb.2023.2245) links island attributes to functional assembly; Li et al. 2024 (10.1098/rspb.2024.0844) uses a global island comparison; Schenck et al. 2025 (10.1098/rspb.2024.3055) compares trait associations among basins; Izquierdo et al. 2025 (10.1098/rspb.2025.1807) links pollinator environments with floral geography; Simón-Porcar et al. 2026 (10.1098/rspb.2025.2997) tests pollinator-mediated floral selection experimentally; Gaiser et al. 2026 (10.1098/rspb.2026.2028) integrates multiple trait dimensions and a data-flow figure. The manuscript takes their emphasis on an integrated question and claim-led figures, without copying text or visual designs or implying equivalent causal evidence. Royal Society author guidelines (https://www.royalsociety.org/journals/authors/author-guidelines/) and title guidance (https://royalsociety.org/blog/2025/01/title-abstract-and-keywords-a-practical-guide-to-maximizing-the-visibility-and-impact-of-your-papers/) checked: short informative title, abstract ≤200 words and Word version for Proceedings B.

The title and abstract, four introduction questions, Methods/Results and four Discussion sections, conclusion, Figure 1’s four equal data-linked endpoints, Figure 2–6 headings, captions and SI index now follow H1–H4 as four pillars. All model predictions, binned observed summaries, uncertainty and numerical SI results retained. Figure 1 places H4 before H3 purely to preserve the non-crossing data paths; the main text follows H1–H4. Figure S9 specifies Direct H4 tube counts. No re-estimation or new model selection. The title page/author information, source-specific data access and author verification of AI-assisted work remain submission tasks.

### Answer-led editorial revision
Title restored without subordinating H1–H4. The abstract reports regional H1 prediction changes (+2.7 to +7.3 percentage points) and tropical paired H2 endpoint predictions (59.8→74.9% deep; 88.6→82.7% shallow/open); ranges correspond to each model’s central 90% distance support. Added four historical and contemporary references, renumbered main and SI citations, and retained all nominal-test and post-hoc design details in the results. No model refitting.


### 27 December: Methods and literature positioning
Expanded the island-targeted evidence acquisition and source-locked LLM route, H1 trait definitions and eligibility, H2 weighted concordance and equal-island models (H3b 0–1 transform), and H3 experimental weighting. Explicit comparisons with Grossenbacher, Razanajatovo, Zell, Trethowan, GloPL studies and Marshall distinguish the current assemblage-level estimands. Figure 1 and Figure S9 clarify the score construction and evidence flow. Condensed repetitive caveats while retaining statistical support, data-access limits and author review requirements. No original model estimates, masks, figure 2–6 plots or sensitivity results changed.
