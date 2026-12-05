# Measured hawkmoth proboscis bridge: exploratory result (2026-12-02)

The user supplied the original Dryad version archive (Couch et al. 2026, doi:10.5061/dryad.m37pvmdg3). We did not redistribute it. The Afromoths v1.23 archive (De Prins, De Prins & Heughebaert, doi:10.15468/s1kwuw, CC BY 4.0) was retrieved in run 46818294835, artifact 15573764272. Artifact SHA-256 e97a80099d068c32464bc25502766aaa07d44e3af694874b2a1084ce5acb9677; both ZIP CRCs and original source hashes verified locally. No own-flora or source rows uploaded.

Reproduction: python scripts/afrotropical_hawkmoth_measured_bridge.py <original Dryad ZIP> <inner afromoths.zip> <output JSON>. Input archive SHA-256 Dryad 7177ac1352ae19a00673f7d1c1c842b833bb12010ba23fee27fe8f36c10da14c, Afromoths 93fd95b319b5bfb9270654739ec99d8f3ae98e925712a7d292b9b67e00bb046f. Original executed script SHA-256 8b39ad02c57516dfe3a23e1e1a13e9b8272c0fa6af809ff594be1b1133b9419f; local full aggregate JSON SHA-256 74f38f6c6fb21da5a7dbee5e6b7c23c15809b61962bc3c2f7bba45d1f41f6d04. Last-bit floating differences can vary with unordered set iteration. Original CSVs not redistributed. This is an external-only preflight for a potential own-flora bridge, not an independently claimed island paper.

## Results

Original 338 taxa, 232 measured proboscides (172 adult feeding, 60 nonfeeding). Parent replay: 518 accepted Sphingidae species and 3,462 positive distributions. Exact accepted binomial joins: 83 matched feeding-state species, 53 measured, 35 measured feeders; 14 ambiguous and 241 unmatched original tip names. Unique accepted synonym sensitivity unchanged.

| Code | Recorded species | Measured feeders | Arithmetic mean proboscis mm | Shared measured feeders (regional) | Regional donor measured feeders | Informative genera | Raw shared log ratio | Genus-conditioned log ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CV | 10 | 7 | 50.8357 | 6 | 16 | 2 | -0.0133542 | 0.0048013 |
| KM | 37 | 13 | 58.9192 | 11 | 27 | 3 | 0.3738792 | 0.0069832 |
| MG | 75 | 14 | 46.0607 | 12 | 27 | 2 | 0.1947695 | -0.0034330 |
| MU | 14 | 7 | 50.1286 | 7 | 27 | 1 | 0.2920661 | -0.0051165 |
| RE | 18 | 8 | 46.5250 | 8 | 27 | 1 | 0.2098020 | -0.0044769 |
| SC | 14 | 5 | 41.9000 | 5 | 27 | 1 | 0.0968341 | -0.0071631 |
| ST | 19 | 10 | 61.9700 | 10 | 24 | 3 | 0.4295809 | 0.0169966 |

Country/archipelago support rules chosen for this exploratory pilot: >=5 shared measured feeding species, >=10 donor measured feeding species, >=2 informative genera (within genus varying length and incomplete subset); >=4 eligible units. Exactly CV, KM, MG, ST eligible for pooled comparison. All seven descriptive raw log ratios retained; six positive. Regional candidate donors East Africa KE TZ MZ SO, western SN MR GM GW GN, Gulf GA CM CG; stepping alternative includes other islands in three target source pools, not inferred historical donors. All-continent candidate pool excludes GQ; see code for exact codes. No outcome-based donor switching.

Regional candidate source comparison: equal-unit raw log ratio 0.2462188691861854 (geometric mean +27.918%), same support genus-conditioned log ratio 0.006337037444429045 (+0.6357%). Between-genus component on log scale 0.23988183174175637. 9,999 coherent species-label permutations within genera (seed 20261202): exploratory two-sided p=0.676; 4 active genus blocks; null quantiles [-0.0196924, -0.00010894, 0.0202735]. Leave-one-unit-out adjusted log ratios 0.002784 to 0.009594. Stepping-stone sensitivity has identical eligible units and result (not independent evidence). All-continent candidate: raw 0.3271718318438258 (+38.7040%), adjusted 0.005456366055794752 (+0.5471%), p=0.665. This is a fixed-roster composition contrast, not an island-distance gradient, causal selection, or statistical proof of an effect at genus level.

## Interpretation and limits

A longer-proboscis recorded assemblage can arise from different genus representation, with little residual within-genus length contrast on the measured shared roster. This is compatible with but does not establish selective arrival/persistence of long-reach lineages. Only 35 measured feeding species and four eligible country/archipelago units; neither absence nor native status certified. Some locality/country labels are inconsistent (e.g. Glorioso Islands under SC; Mayotte under KM). No claim of individual-island exposure, migration ability, flower visitation, pollination effectiveness, adaptation, or a mechanism explaining the tropical radial-deep floral pattern. Taxonomic conditioning is not a phylogenetic model; genus turnover can itself carry function. No raw positive contrast significance test was conducted. Preserve these limitations; do not promote to frozen Article A results. Next: certify locality crosswalks and coverage, use existing phylogeny only with adequate support, then link to the exact same-island plant contrast with independently observed visitors and compare rival niche expansion. No merge or manuscript changes.
