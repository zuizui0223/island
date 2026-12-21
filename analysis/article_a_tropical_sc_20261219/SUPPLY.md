# Mainland supply and island flower depth

## Main finding

Among 50 of the 56 northern islands with a rich candidate mainland pool, larger long-mouthpart deficits did not reliably predict more shallow flowers. The primary endpoint is island species composition. Neither ancestral origin, actual loss of pollination service, a change in the mainland flora, nor evolutionary shortening within species was measured.

| Source window and roster | Islands | Islands with deficit | Adjusted slope | Clade expectation | Excess [block 95% interval] | Spatially studentized permutation P |
|---|---:|---:|---:|---:|---:|---:|
| 500 km, original subset |50|32|−0.534|−0.724|+0.190 [−0.962, 1.342]|.7876|
| 1,000 km, original subset |50|37|−0.285|−0.658|+0.373 [−0.542, 1.288]|.4946|
| 500 km, expanded |104|61|−0.076|−0.174|+0.099 [−0.700, 0.897]|.7921|
| 1,000 km, expanded |106|69|+0.071|−0.144|+0.216 [−0.547, 0.978]|.5569|

Percentage points per roster SD of signed loss. At 500 km the primary 713 plant species gave a mean island shallow share of 31.18%. Mean matched loss was 0.77 expected long species (SD 1.19). The adjusted observed slope had block P=.647. A small positive excess relative to a negative expectation does not imply an absolute increase. Controlling also for loss of shorter species gave +0.170 (P=.8075). The source long species absent from island records averaged 52.8% without effort matching. Using that absence fraction while adjusting for shorter species absence gave +0.593 (P=.5734). VIF 8.83 limits this last contrast.

## Secondary test separating gains and losses

Allow a change of slope at zero by entering positive deficit and positive gain separately, keeping all islands. On the deficit side the 500 km original subset gave observed +0.354, expected −0.399 and excess +0.753 [−0.279, 1.785], studentized P=.1537. Single block deletions gave +0.337 to +1.023. The overlapping-window kernel alone gave nominal P=.0233, the combined statistic P=.0728 and the expanded block test P=.2279. This post hoc pattern is exploratory. It does not establish a threshold.

## Selection and measurement

Use the fixed TRIO.md three-family records for Apidae, Syrphidae and Sphingidae. Restrict both sides to 2010–2021 present points with known uncertainty at most 1 km. The original 56 require two or more length-scored species per group. The expanded panel requires one per group and at least five total. Both are restricted to northern midlatitudes. These nested panels each have 14 spatial blocks. No independent replication is implied.

Use GSHHG 2.3.7 high-resolution L1 mainland siblings 0, 1, 2, 3, 6 (Eurasia, Africa, North America, South America, Australia). Take the nearest mainland exterior vertex on a sphere to each island's representative point, then restrict records to that same mainland within the stated radius of the vertex. The window is a geographic proxy. No inferred dispersal route. Apply family-specific upper quartiles from TRIO.md (11.9, 5.525, 44.925 mm) and exact names, excluding ambiguous keys on each side. A rich source has at least one long species per group, five long species in total and 50 length-matched records. In practice primary sources had 6–8 long species. These filters preceded the outcome fits. No low-supply interaction was tested.

Match record counts independently by island and group to the smaller of the two available counts. For each long species calculate the hypergeometric probability of at least one detection in that draw. Sum probabilities over species and groups. Loss equals mainland minus island expected richness and retains negative values. This is a proxy for loss of available long-reaching taxa. Occurrence archives do not establish floral contact or detectability. Some draws are small. The median across islands of the smallest group draw is 10 in the original subset and 3 in the expanded 500 km panel.

## Inference

Equal island weights. Shallow versus intermediate/deep, excluding open or ambiguous states and documented introductions. Adjust for matched mainland long richness, mainland record count, total matched draw, island records and richness, group shares and Simpson diversity, visitor trait coverage, plant count and scoring gap, area, isolation and climate PCs. The mainland term conditions the loss slope on starting richness. Omitting this term (unconditional) gave −0.135 excess (P=.6581). Fraction and length use mean group differences in long species share and mean log length with corresponding source baselines. Group models enter all three group losses and baselines jointly. See NORTH56.md for shared-species WP permutations and spatial CR1. All 9,999 permutations preserve plant incidences and recompute the spatial t statistic. Raw_block_p tests the observed share slope. Student_p tests departure from the clade null. Anchor_p replaces block studentization by HC3 with a circular-window overlap kernel on anchor chord distances. Combined_p adds both variance components only for scaling the permutation statistic. These are diagnostics, not independent tests. Results are uncorrected across overlapping panels.

## Replay

Use the archives, coast layer and local intermediates described in MOTH.md and TRIO.md. No geometry is transmitted. Run from this directory with Python 3.11+.

    python coast_records.py moth fly apidae
    python source_panel.py
    OPENBLAS_NUM_THREADS=1 python supply_fit.py /path/to/unpacked/archive
    python check_supply.py

Keep private intermediates local. CI checks aggregate support and arithmetic only.
