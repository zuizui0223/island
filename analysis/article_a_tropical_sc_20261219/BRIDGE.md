# Article A | Tube depth, observed visitors and pollen supplementation

Global exploratory comparison, including mainland records. The clearest pattern is high pollen limitation in deep flowers. The measured visitor groups do not explain that contrast. These data cannot establish mediation or an island-specific mechanism.

## Three links

Direct trait ledger. Shallow versus intermediate and deep flowers combined. Removing open, absent and ambiguous shallow/open records gives identical primary results (tube_only). Intervals and P values below are nominal. The last column adjusts only these three links.

| Response and predictor | Plants | Estimate [95% CI] | P | Holm P |
|---|---:|---:|---:|---:|
| Visitor diversity difference within 28 networks, shallow minus others |229| +0.0258 [−0.0316, 0.0833] |.364|.729|
| Pollen limitation difference, shallow minus others |63|−0.624 [−1.188, −0.059]|.0317|.0952|
| Pollen limitation per unit of visitor diversity, any depth including unknown |82|−0.138 [−0.712, 0.436]|.634|.729|

Group richness also showed no clear increase (−0.159 groups, 272 plants, 31 networks, P=.336). At three visitor labels per plant the expected richness difference was −0.009 (200 plants, P=.846).

## Where the pollen limitation difference occurs

GloPL Sup contains 2,053 supplementation effects across 685 species. We averaged log response ratios within plant × publication × coordinate × method, then equally across methods, locations and publications for each species. Higher values indicate more benefit from pollen addition. Mean effects were 0.123 (12 shallow), 0.469 (38 intermediate) and 1.560 (13 deep). The all-source ledger adds two species.

Across the three depth pairs, shallow minus deep was −1.437 [−2.500, −0.373] (Holm P=.0352), intermediate minus deep −1.091 (.0686), shallow minus intermediate −0.345 (.131). These follow-up tests are exploratory. No correction covers all sensitivity models. Removing one family or publication at a time retained the shallow–deep sign. Requiring source means to reproduce the uncorrected log ratio within 1e−5 gave −1.574 (23 species). Method adjustment using study cells weakened the extreme contrast (−1.106, P=.108). Only five species in two publications supported within-study comparisons. Adjusting for autonomous selfing left 17 species (P=.074). The WP depth-20 strata did not support a strict within-clade test. Tree-based GLS retained just 18 species for the extremes and 47 for the broader contrast (broader P=.366).

## Matching and inference

Web of Life positive interactions were deduplicated within plant and network by visitor label. Of 44,327 links, 38,785 were assigned to nine taxonomic proxies (bees, other hymenopterans, hoverflies, other flies, butterflies, moths, beetles, birds and other selected insects). Pair diversity is the probability that two distinct labels drawn without replacement belong to different groups. It requires at least two classified labels. This measures recorded visitor composition. Visitation frequency, pollen delivery, effective pollination and detection completeness remain unknown.

Names were matched exactly after formatting normalization. Plant-level visitor metrics average eligible networks. Of 92 species shared with Sup, six matched within 10 km and none within 1 km using reported coordinates. Network DOI metadata were missing, so zero DOI matches are uninformative. Of 22 species with depth, 19 had pair diversity, including three shallow species. None of those 19 matched within 10 km. In this subset the shallow PL difference was +0.174 (P=.398) and the diversity slope controlling for shallow status was +0.309 (P=.557). Site mismatch and sparse overlap preclude a local mediation test.

OLS fixed effects use only strata with predictor variation. The widest available single-cluster CR1 interval across plant, family, network or study is reported with its corresponding t test. This heuristic does not jointly handle crossed dependence. Sparse clusters and nonrandom trait coverage limit inference.

## Replay

Use README.md archive and WP tree setup. Place [GloPL.csv](https://raw.githubusercontent.com/idiv-biodiversity/pollen-limitation-data-descriptor/abbe193770981b2c61713e75a0f01e004bdded8e/Output/GloPL.csv) and [wol.zip](https://www.web-of-life.es/download/everything/) in the analysis directory. bridge.py checks file digests. A changed live archive will require the matching snapshot. Raw inputs are excluded.

    python bridge_fit.py /path/to/unpacked/archive
    python bridge_sensitivity.py /path/to/unpacked/archive
    python check_bridge.py

See bridge_models.csv for coefficients, bridge_depth.csv for means, bridge_overlap.csv for geographic support and bridge_sensitivity.csv for deletions and phylogenetic checks. CI checks aggregate consistency only.
