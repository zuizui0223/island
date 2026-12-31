# Southern insect recording and autonomous selfing

## Question and design

Are islands with no identified bee or hoverfly species missing insect records generally? Do they retain a steeper isolation gradient of autonomous selfing within self-compatible lineages when background insect records and plant trait coverage are accounted for?

The v8 focal families are seven bee families and Syrphidae. We queried GBIF Insecta (key 216) using each of the same 188 geometries, presence and geospatial filters and 2000–2025 window. The family facet gives an independent extraction of focal counts from the same occurrence database. Other records are the sum over all returned families except those eight. Insects lacking family assignment do not contribute. The year facet counts years with any insect records. The two facets are marginal. The number of years does not measure the number of surveys or visits to particular plants. Records can cluster in space, time and source. This proxy conflates collecting effort and ecological richness.

We tabulate 0, 1–9, 10–99 and at least 100 other records. A secondary screen requires at least 10 other records, five non-target families and three years with any insect record. These are exploratory thresholds, with no claim that any number proves adequate sampling. A species-level zero and a family-level zero are evaluated separately. No island is labelled biologically devoid of visitors.

## Reading the models

Use SOUTHERN.md and REGIONAL.md for plant selection, phylogenetic null and scaling. Exclude documented introductions. All models adjust for area and four climate PCs. The unit of excess is percentage points per common SD of log isolation beyond the expected slope under 9,999 permutations within self-compatible WP clades. Binary interactions are slope differences (1 minus 0). Continuous interactions describe changes per within-panel SD. Each moderator enters with its main effect and interaction with isolation. Nominal two-sided permutation P values are exploratory. Spatial block P values quantify a different source of uncertainty.

- noID_base uses the previous 117 islands with no species-level records. noID_effort estimates a slope interaction with log(1 + other records), adjusting also for autonomy-score missing fraction and negative log number scored. noID_threshold and noID_repeated instead use 10 other records and the composite screen. noID_limited and noID_other10 are independent refits, with covariate coefficients allowed to differ. Use the interaction for the direct conditional comparison.
- all_absence is the adjusted difference for no species record versus positive species records. all_family uses the absence of any focal-family record. Other panels vary the background threshold or polygon fidelity. The term absence refers to records only.
- standardized panels compute the exact probability that drawing 10, 50 or 100 observations without replacement from the island's family-assigned insect records would yield zero focal records. They adjust for log(1 + family-assigned records) and both plant coverage moderators. They measure relative representation in this archive. Taxonomic reporting biases can persist.
- Panels below 25 islands, rank-deficient designs and binary comparisons with fewer than five islands on one side are not fitted. effort_panels.csv retains their support. All sensitivity panels overlap.

## Reproduction

Follow SOUTHERN.md to generate geo.json, the GBIF focal cache and the protected archive layout. From this directory run the following. The second request uses the same GBIF occurrence API with family and year facets. Rerun the first command if interrupted. A changed live snapshot may yield different counts.

    python effort.py 188
    python effort_join.py
    python effort_report.py
    OPENBLAS_NUM_THREADS=1 python effort_models.py /path/to/unpacked/archive
    python check_effort.py

The public workflow reruns the recording analysis from unordered anonymous insect counts, compares the resulting bins and checks the plant-model tables against v8. Raw island links, flora and API cache stay private. Live retrieval is exploratory and lacks a GBIF download DOI. The v8 caveats for the original species facets still apply.

## Interpretation

Across all 188 islands the new GBIF family totals matched the earlier focal counts exactly. This checks counts, not species identities. The median number of other family-assigned insect records was 146 where focal species were identified and 2 elsewhere. Background volume alone ranked the island with a focal ID higher in 88% of cross-group pairs (half credit for ties). This describes recording patterns and does not quantify biological absence.

Of the 117 islands with no focal species ID, 45 had zero other family-assigned records, 35 had 1–9, 29 had 10–99 and 8 had 100 or more. With fewer than ten, the estimated excess was +6.80 points (80 islands, phylogenetic P = 0.0950). With ten or more it was −3.90 (37 islands, P = 0.3363). The direct adjusted slope contrast for greater recording was −4.06 (P = 0.3433). These estimates are compatible with substantial uncertainty. Within 188 islands, adjusting for non-target records and both trait-coverage measures, the no-ID versus ID slope contrast was −1.04 points (P = 0.6782). Direct evidence gave −0.99 (P = 0.7069). The 10-record standardization yielded an opposite-direction nominal P of 0.0336, which did not persist at 50 or 100 records. The fixed100 panels hold the islands constant.

The 45 islands with no Insecta records had an excess of +9.36 (P = 0.0987). Restricting the analysis to the 143 islands with any insect records reduced the original +4.01 to +1.85 (P = 0.2026). Among the 72 islands with other insect records but no focal species ID, the excess was +1.53 (P = 0.5615). At least ten background records left 98 islands across both ID groups (+0.96, P = 0.4514). These changes in roster need not arise from survey bias alone. On the same 51 islands the standardized non-detection interactions had P = 0.5681, 0.7388 and 0.8273 for 10, 50 and 100 records.
Within the 117 no-ID islands the direct adjusted slope difference for no insect records versus some was +5.14 (P = 0.2709). Across all 188 it was +4.68 (P = 0.2931). Neither contrast establishes a difference.
