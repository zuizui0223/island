# Article A | figure benchmark and functional-story prototype, 22 December 2026

Scope: targeted comparison of published, methodologically or biologically close studies; no inference or frozen result changed. Candidate Figure 2 is in addition to the current submission figures, not a replacement until author review and full figure/caption integration.

## Published figure audit (not an acceptance-rate study)

| Paper | Analytic similarity | Observed figure choice | Decision for A |
|---|---|---|---|
| Bennett et al. 2020, Nature Communications, [10.1038/s41467-020-17751-y](https://doi.org/10.1038/s41467-020-17751-y), Fig. 1 | Same GloPL source and log response ratio, different model | Map plus modeled pollen-limitation means and intervals by land use and pollinator dependence; zero is meaningful | Pair geographic gradient with model response, not a catalogue of coefficients |
| Global meta-analysis shows that threatened flowering plants have higher pollination deficits, 2025, Nature Communications, [10.1038/s41467-025-61032-5](https://doi.org/10.1038/s41467-025-61032-5), Figs 1–2 | Updated GloPL, floral structure, breeding traits | Map and phylogeny for coverage; group-level PL contrasts and sample sizes for inference | Show the response and sample composition together; keep detailed phylogenetic/measurement comparisons in SI |
| Zell et al. 2025, New Phytologist, [10.1111/nph.20234](https://doi.org/10.1111/nph.20234), Figs 2, 4 | Global island colonization, breeding system and floral symmetry; GLMM | Model-based island-presence probabilities for SC/SI and trait combinations; separate variance-component summary | Express H1 as prevalence/percentage-point predictions on real distance scale; treat reproductive system and floral traits as distinct axes |
| Razanajatovo et al. 2019, Global Ecology and Biogeography, [10.1111/geb.12854](https://doi.org/10.1111/geb.12854), Figs 1–3 | Global island occurrence, continuous selfing indices, multinomial models | Observations plus probability curves in matched small multiples, then posterior coefficients separately | Show observations plus modeled response when support is available, retain full coefficient matrix in SI |
| Grossenbacher et al. 2017, New Phytologist, [10.1111/nph.14534](https://doi.org/10.1111/nph.14534), family/genus SC comparisons | Island vs mainland distribution and SC | Direct percentage contrast across families/genera | Use prevalence and percentage-point differences rather than log odds alone |
| Hiraiwa & Ushimaru 2017, Proceedings B, [10.1098/rspb.2016.2218](https://doi.org/10.1098/rspb.2016.2218), Figs 3–4 | Island pollinator composition and floral morphology; local field data, not global macro inference | Observations plus fitted selection/visitation responses; functional niche surface in corolla/proboscis length | H4 should show bee richness vs shallow/open prevalence, with conditioning and observed support; no mechanistic surface without actual morphology/visitation data |
| Delavaux et al. 2024, Nature, [10.1038/s41586-024-07110-y](https://doi.org/10.1038/s41586-024-07110-y), Fig. 4 and Extended Data 1–2 | Global islands, mutualism and geographic gradient | Predicted island/mainland richness ratios and latitudinal gradients; raw point/curve context in extended data | Use legible biological ratios and geographically aligned comparisons |
| Marshall et al. 2026, Nature, [10.1038/s41586-026-11325-6](https://doi.org/10.1038/s41586-026-11325-6), Fig. 2 | Exact published bee richness source for H4 | Species richness response to island geography, including isolation, expressed in ecological units | Do not make the source study's known richness–isolation relationship A's principal finding; foreground plant-side association |
| Hetherington-Rauth & Johnson 2020, Am Nat, [10.1086/709018](https://doi.org/10.1086/709018), opening illustration | Island floral phenotype, different paired comparison | An actual island and a conspicuously large-flowered island species introduce the biological tension | Use original, accurately labelled phenotype examples or non-species schematics if available; do not decorate results with arbitrary flower images |

## Figure sequence
1. Fig. 1: make the conceptual contrast readable: the same reproductive constraint; two non-exclusive responses. Compact coverage map with clearly separated eligible and analytic geography. Schematic—not a causal path model.
2. Fig. 2 (candidate attached): make H3 first substantive evidence. Panel a shows actual isolation distances (km, log1p axis) and the geometric pollen-addition response ratio. Panel b shows two separate model-estimated trait-score contrasts relative to score 0 on the same dimensionless scale.
3. Fig. 3: replace the current seven-trait coefficient heatmap as the focal display with actual island-level shares and fitted SC prevalence curves, one small multiple per region with common axes. Next row: assurance and conditional accessibility score vs distance. The seven-trait coefficient matrix belongs in SI. Requires final island-level inputs and exact spatial-cluster design; cannot infer absolute predictions from slopes alone.
4. Fig. 4: show two radial-prevalence trajectories for deep and shallow/open tubes within the paired tropical roster, same axes and meaningful percentage units. Retain conditioning checks in SI. Requires paired island-level counts, not just contrast coefficients.
5. Fig. 5: matched-island bee richness vs shallow/open flower prevalence, north and tropics as paired small multiples; final SC-adjusted estimate shown with same support. A nonsignificant regional contrast must not be turned into a categorical regional distinction. Upstream source relationship and mediation-like accounting go to SI. Requires matched anonymous observations and full model design.

## Candidate Fig. 2 data and reproduction

Pinned parent: a15c99b208b6b639f16f8cfd06a7fc695fedb3f6.
Run:
```sh
python plot_functional_story.py \
 --cells results/geography_20260924/h3_corrected_measurement_cells.csv.gz \
 --h3a submission/chapter1_current/supplement/Table_S5_H3_pollen_limitation.csv \
 --h3b submission/chapter1_current/supplement/Table_S6a_H4_scores.csv \
 --out output
```
Paths relative to repository root; use the current directory or full path to script.
Model design exactly replays src/island_v2/chapter1_h5_glopl_global_distance.py: publication-balanced WLS, fixed geographic context and measurement factors, CR1 publication-cluster covariance. Verified slope 0.0919104359669953 and SE 0.03806314152539199 against frozen 0.09191043596699681 and 0.0380631415253924, 1,408 cells, 919 publications. Marginal prediction standardizes nuisance covariates to the weighted observed distribution, then exponentiates predicted mean log ratio. Open circles are publication-weighted, nuisance-adjusted observed means in five distance bins: zero distance (1,132 cells) and four positive-distance quartiles (69 each); not raw observational means or independent bins. No individual records redistributed. Model ribbons use pointwise finite-publication t intervals on log scale transformed to ratio.

Panel b is an algebraic transformation of frozen estimates exp(beta * delta_score) and coefficient interval endpoints; both contrasts relative to score zero. It does NOT recover each model's absolute intercept, does NOT demonstrate score endpoints are observed, does NOT compare equal effects, and does NOT identify a treatment effect. Samples of 455 and 143 species differ. Avoid overinterpreting similar rounded numbers. Actual score points/density should be added only after the exact matched score roster is restored.

Suggested caption addition (retain current inferential qualifications): Panel a uses all sites and reproduces the primary positive isolation association; the independently standardized post hoc offshore-only association is also positive (276 cells, 153 publications; beta 0.22031, SE 0.09704, p 0.02459), but coefficients are not directly comparable. Supplementation-only and other sensitivity results remain in Table S5. Panel b is a post-hoc functional triangulation conditional on distance, region, and measurement structure, not a demonstration of historic selection or buffering of the isolation slope.

Status: rendered candidate inspected after fixing caption overlap; no edits to manuscript, frozen model, or current submission package. Remaining: rebuild response-scale H1/H2/H4 using exact archived island observations and model matrices; validate and re-render whole submission.
