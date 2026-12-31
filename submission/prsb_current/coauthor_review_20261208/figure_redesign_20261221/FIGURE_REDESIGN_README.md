# Article A: data-led figure redesign, 21 December 2026

Read MANUSCRIPT.md and SUPPLEMENTARY_INFORMATION.md in the enclosing coauthor-review directory with this new figure set. The five new main figures supersede the prior six for this author-review version only. Results are ordered H3, H1, H2, H4, with hypothesis definitions and all fits unchanged.

- Figure 1: actual corrected 8,264-unit geographic universe and 1,248 GloPL site coordinates, with clearly separated 4,379-island H1 union; conceptual illustrations are not observed morphologies.
- Figure 2: primary H3 contrasts and exact-species score estimates from archived aggregates; separate samples and local standardisations are explicitly labelled.
- Figure 3: signed 28-cell H1 primary estimate matrix and H2 primary assurance/accessibility plot. Full inference in S11/S12 and tables.
- Figure 4: opposite depth-specific tropical symmetry responses with selected fixed-mask adjustments; complete slots and genus accounting in S8/S13.
- Figure 5: matched bee-richness and flower-depth estimates only; old accounting and null isolation slopes remain in S14. No region interaction or mediation claimed.

At 175 mm width the five new main figures have at least 8.5 pt labels (8.26 pt at 170 mm); export PNG at 600 dpi for final submission and retain vector PDF where applicable. The maps' point layers are rasterised at 600 dpi. Supplementary figures S11–S14 preserve the previous full main plots. The supporting results and 24 tables are unchanged. Figure S12 crops the old internal figure title, not the data. This is an internal coauthor-review package, not a final submission or data-release approval.

Rebuild from the archived aggregate CSV/JSON files and verified corrected-geography/site tables using:

```
python redesign_figures.py --aggregates AGGREGATE_RESULTS --geography corrected_geography_covariates.csv --sites glopl_corrected_site_distances.csv --basemap mainland_tdwg.geojson --out MAIN_FIGURES
```

The geography/site/TDWG source inputs are not duplicated in this directory. Source hashes and exact PDF blob hashes are recorded in FIGURE_REDESIGN_RECEIPT_20261221.json. No new model fitting or selection was performed.
