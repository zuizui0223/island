# Southern islands · matched visitor portfolios

## Interpretation

The data do not resolve preferential enrichment of autonomous selfing in bee-associated plants where bee records are scarce relative to hoverfly records. Among 470 eligible southern SC species, 69 had a normalized name match to Web of Life. Only eight had exclusively identified bee visitors, seven with a single visitor label. Exclusivity cannot establish dependence. Among plants with at least three classified visitor labels, 43 islands (19 spatial blocks) supported a within-island comparison of 14 plants with at least half of classified visitor links assigned to bees and 22 below half, with bee links in both groups. The adjusted excess difference was −0.50 percentage points per SD of relative bee scarcity (P = 0.8771). The adjusted isolation interaction was −2.01 (P = 0.6078). Its single-species deletion range crossed zero (−3.62 to +3.65). Direct evidence gave −2.28 (P = 0.5761). Requiring a recorded hoverfly link in the comparison group yielded −0.89 (42 islands, P = 0.7920). The guild-conditioned null had only three variable strata contributing to the 43-island contrast. The test has limited resolution.

## Definitions

Use Web of Life https://www.web-of-life.es/download/everything/ (wol.zip, SHA-256 locked in guilds.py), positive plant–pollinator edges only. Match names after lowercasing, trimming and replacing underscores with spaces. Regional transfer and synonym gaps remain unresolved. Visitor labels include morphotaxa. Fractions count network links, without weighting interaction strengths. The denominator consists of classified bee and other focal insect links under the order list in guilds.py. The exclusive comparison excludes any unresolved or other link on the bee-only side. Mixed plants have a bee and at least one other classified insect. The majority3 comparison requires three distinct classified visitor labels. Variants change this minimum to two or five, require a hoverfly in the lower group, exclude unresolved links, average networks equally or additionally require two informative networks. Thresholds are exploratory.

Same 188 GBIF geometries and family-level query as EFFORT.md. The sorted pairs of target and other insect totals match the prior receipt. The balance is log((Syrphidae + 0.5)/(seven bee families + 0.5)) using GBIF records. At least one focal record is required for balance. This index reflects relative recording, not abundance, pollination success or documented local interactions. Unrecorded insects are not treated as absent. The bee_count sensitivity uses negative log(1 + bee records), controlling log(1 + hoverfly records) on islands with ten other records.

Each island contributes the difference in scored autonomous or delayed selfing fractions between two groups of self-compatible plants after excluding documented introductions. Models include climate PCs, log area and corrected isolation in common regional SD units. Ratio panels additionally include standardized balance, log1p total focal and other insect records. The traits panel adds island-wide missing autonomy fraction and negative log number scored among eligible SC plants. interaction_adjusted adds isolation interactions with balance and both coverage variables. A positive balance interaction is predicted by stronger isolation-associated enrichment in the bee-heavy group under relative bee scarcity. Sensitivities require five focal records or both visitor groups. Minimum support is 20 islands, eight blocks and three species per group. See guild_support.csv for all panels including skipped ones.

The SC null permutes autonomy in worldwide WP depth-20 clades of SC species. The guild null additionally preserves comparison group membership. Each of 9,999 permutations assigns each species a common state across all islands. Two-sided nominal P values compare absolute departures from expected slopes. Single-species deletions remove islands left without both groups and retain the reference means. Spatial CR1 tests are separate. All analyses are exploratory.

## Replay

Use README.md and EFFORT.md to prepare the protected archive, tree, geo.json and effort cache. Place wol.zip here. No original network or flora rows are redistributed. The live GBIF response may change over time.

    OPENBLAS_NUM_THREADS=1 python pair.py /path/to/unpacked/archive
    python check_guild.py

The public workflow checks aggregate outputs and the insect totals. The linked plant analysis runs locally.
