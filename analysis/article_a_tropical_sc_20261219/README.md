# Article A · Tropical isolation conditional on compatibility

Exploratory extension for author review. The frozen manuscript and selectors are unchanged.

## Findings

Across 957 tropical islands after removing documented introductions, autonomous or delayed selfing capacity increased by 5.77 percentage points per SD of log isolation. Preserving compatibility and lineage in the null produced a 4.94-point expectation (excess 0.83, two-sided permutation P = 0.5835). Among self-compatible species alone, the slope was 2.19 points versus 1.97 expected (471 species, 900 islands, excess 0.21, P = 0.9293). Removing 992 introduced occurrences changed this excess by 0.055 points (paired P = 0.7801). Direct evidence yielded an excess of 0.58 (894 islands, P = 0.7936). There is little evidence of additional enrichment within compatible lineages.

Autonomy was resolved for just 485 of 2,471 tree-matched tropical SC species before origin filtering. Of 10,512 jointly scored SC occurrences, 6,180 remained unresolved without regional support. Neither incomplete scoring nor undocumented introductions can be excluded. Forty-four tropical species scored SI also had positive autonomy labels. The direct ledger retains these combinations. Source group summaries in flags.csv do not establish agreement within the same experiment or population. The SI signal should remain a data audit finding. Excluding all such combinations left an excess of 0.42 points (929 islands, P = 0.8114).

## Analysis

Each island has equal weight. OLS adjusts for log area and four climate PCs. Distances are corrected and standardized within each panel. No symmetry requirement. A positive score includes delayed selfing. The outcome is the island fraction of scored species, not observed field selfing or a temporal change.

- sample.csv reports broad samples. known includes SC and SI, SC_coverage tests availability of autonomy scores among all scored SC species. exclude_flagged drops SI with positive autonomy. Direct denotes the archive evidence classification.
- conditional.csv compares filtered with broad on identical islands and with the same reference pool. change is filtered minus broad. noIntro removes documented introductions by occurrence. range retains explicit natives and unresolved occurrences consistent with WCVP regional nativity. native uses only explicit natives. minimum is the filtered denominator threshold. Panels below 30 islands are omitted.
- Within each compatibility state and WP clade, permute the species label across the reference pool 9,999 times, retaining all occurrences of each species together. The clade is defined by the deepest ancestor within the indicated branch length from a tip. Primary reference uses worldwide scored species at depth 20. Depths 10 and 40 and a tropical reference test sensitivity. Expected slopes use exact stratum means. perm_p tests absolute departures from expectation. spatial_p uses separate CR1 spatial block inference on the excess. se is its standard error. All slopes in percentage points. Tests are exploratory and unadjusted. active_clades counts contributing strata and max_abs_species_pp is the largest absolute single-species term in the excess. Species counts in change rows refer to nonzero matrix entries.
- This conditional null preserves compatibility composition. It differs from shuffling across compatibility states or using only species with resolved symmetry.

## Reproduce

Run from this directory with Python 3, NumPy, pandas, SciPy and PyYAML. Unpack the authorized island_chapter1_H1_H4_full_local_archive_20261111.zip to an external directory containing work, config and results. The tree reader checks the exact WP file digest.

    git clone https://github.com/jinyizju/V.PhyloMaker2.git trees
    git -C trees checkout 7af3fb5152f691af2e4ec9d5e2e467d1b50505e9
    OPENBLAS_NUM_THREADS=1 python conditional.py /path/to/unpacked/archive
    python check.py

GitHub Actions runs syntax and aggregate consistency checks only. The private archive and tree are excluded.
