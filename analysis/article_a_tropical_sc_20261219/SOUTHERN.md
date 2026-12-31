# Southern extratropical islands · pollinator records and trait coverage

## Scope

Exploratory follow-up to REGIONAL.md. The response is the fraction of scored self-compatible species capable of autonomous or delayed selfing. Exclude documented introduced occurrences. Use area, four climate PCs, the three-region common SD of log isolation, worldwide SC reference, WP depth 20 and 9,999 species-coherent permutations. Treat each island equally. The 188-island baseline is checked against the prior results. The direct evidence panel overlaps the main sample.

## Sources and effort

The Marshall checklist bridge found only six candidate southern islands at 90% reciprocal overlap before further exclusions (see research/hawkmoth_bridge/MARSHALL_BEE_FLORA_OVERLAP_20261204.md). We instead used GBIF occurrence search on 19 December 2026. The historical study window chosen here is 2000–2025 inclusive. The union of Andrenidae, Megachilidae, Halictidae, Colletidae, Apidae, Melittidae, Stenotritidae and Syrphidae indexes recorded potential bee and hoverfly visitors. Presence records without GBIF geospatial flags enter species-key facets. Counts refer to records, not individuals. Taxon keys and filters are in gbif.py. This live API retrieval has no download DOI. Source https://api.gbif.org/v1/occurrence/search . A formal source download and dataset attribution audit remain necessary for publication.

All 188 GSHHG polygons were matched by geometry digest. Large outlines were simplified to at most 110 vertices for the API. IoU is intersection area divided by union area in geographic coordinates. geometry90 and geometry95 exclude low overlap. No correction for coordinate uncertainty, duplicates, insect origin or within-island survey heterogeneity. These data do not measure visits, effective pollen delivery or all visitor guilds. A zero species facet is uninformative about absence. Bombus climate compatibility is an auxiliary proxy only.

## Model guide

- D is log isolation divided by the common SD after centering. All moderators are centered and scaled within each fitted panel. Every interaction includes its main effects. D_low uses negative log observed richness, D_effort uses log identified records. Effort is an imperfect proxy. Inspect VIF for their dependence. D_missing uses the fraction of tree-matched SC species lacking autonomy scores. D_few uses negative log scored SC count. Low scored counts may reflect small floras. Neither quantity captures missing SC status.
- recorded requires at least one identified occurrence. min5_rare and min10_rare use negative expected richness for 5 or 10 records sampled without replacement and include both trait moderators. Positive interactions indicate steeper excess on poorer islands. record_selection compares zero versus positive identification, without coding missing richness as zero. The selection contrast does not identify pollinator scarcity.
- perm_p compares absolute excess with the phylogenetic null. spatial_p uses separate spatial block CR1 uncertainty. All are exploratory and nominal. D alone in an interaction model is evaluated at mean moderator values. The data are cross-sectional.
- bounds.csv and sensitivity.csv give attainable extrema under arbitrary binary completion of missing autonomy among SC species for the baseline and named coefficients. Recompute island denominators and global clade means with all SC species. Apply the fixed regression design to obtain each species weight and subtract its clade mean weight. Assign each missing species once according to the sign of its net weight, reversing signs for the lower bound. These are worst-case bounds, not confidence intervals. The moderator design remains fixed to observed coverage.

## Reproduction

Use the environment in README.md plus shapely 2.2.0, pyshp 3.2.0 and requests. Use an isolated directory for protected intermediate files. Download https://github.com/GenericMappingTools/gshhg-gmt/releases/download/2.3.7/gshhg-shp-2.3.7.zip (SHA256 8dbbe7e071e77e9e75f2d639239099ebca8d5c16d6a07df8169729d49f15cf41) and extract GSHHS_h_L1.* here.

    python panel.py /path/to/unpacked/archive
    python polygons.py
    python gbif.py 188
    python summarize.py
    OPENBLAS_NUM_THREADS=1 python southern.py /path/to/unpacked/archive
    python check_southern.py

Rerun gbif.py to resume missing responses. Live GBIF counts can change. The workflow runs the last check on saved aggregates, including independent rarefaction from unordered anonymous frequency spectra. It does not access the protected flora. Do not commit private tables, query cache, tree or island polygons.

## Results and limits

All 188 queries returned. Of 20,885 occurrences, 18,234 had species keys on 71 islands. Of the other 117 islands, 116 had no occurrences and one had no usable species keys. No zero was interpreted as ecological absence. Query responses were obtained through the workspace proxy with certificate verification disabled after certificate errors. Re-fetch and verify before publication. The GSHHG and WP files matched prior SHA-256 locks.

On the 71 islands the isolation by low richness interaction was +0.92 points per common isolation SD per moderator SD (phylogenetic P = 0.7479). The interaction VIF was 11.47. Using expected richness at five records on 36 islands or ten on 31 gave −1.05 and −1.51 points (P = 0.2868 and 0.2112). Both the roster and metric change. On those same rosters, log richness adjusted for record count also gave negative interactions. At five records the separate spatial P was 0.0422 in the opposite direction to the scarcity hypothesis. The direct-evidence subset gave P = 0.4405 under phylogenetic permutation at five records.

Across 188 islands the excess was +4.01 points (P = 0.0243). After fitting scoring fraction and denominator interactions, the slope at mean moderators was +3.56 (P = 0.0723). Interactions with high missing fraction and small scored denominator were −1.64 (P = 0.3450) and +2.86 (P = 0.2717). The latter gave spatial P = 0.0053. The no-identification versus identification interaction changed from +2.03 to −0.40 after accounting for these moderators (P = 0.3035 and 0.6757). The 3,275 scored SC occurrences represent 37.1% of 8,838 on the 188 islands. Completing all unknown states gives worst-case baseline bounds of −16.65 to +26.21. The data establish neither a scarcity mechanism nor an artifact attributable to missing scores. Selective coverage remains an important uncertainty.
