# H4 — Can visitor substitution preserve pollen delivery to the same plant?

## Conclusion

The new matched Japanese reanalysis identifies a **depth-dependent decoupling of recorded visit frequency and actual pollen receipt**, not demonstrated replacement of specific effective visitors. In the complete same-species × season cells (88 cells, 416 flowers, 10 plants, 8 sites: 5 Izu islands and 3 Honshu mainland sites), the island-minus-mainland contrast in normalized pollen receipt becomes more negative per 10 mm greater species mean flower depth (−.603, nominal p=.0369), while the visit-frequency contrast does not ( +.162, p=.560). Directly test the difference between the two standardized endpoint slopes on the identical cells: −1.127 [−1.943,−.310], p=.01379. Raw log1p mean pollen counts standardized on the same cells give −.636 [−1.255,−.017], p=.04547. The effect direction of both direct contrasts persists deleting any one site or one plant. This is a small, geographically bounded observational test, not independent confirmation of the source paper, positive proof of visitor substitution or a single-visit efficiency measurement.

## A. Public paired functional outcome test

Hiraiwa & Ushimaru 2024, Functional Ecology doi:10.1111/1365-2435.14527; Figshare doi:10.6084/m9.figshare.25025000.v1 (files 44120978, 44120981, 44120984, 44120987, 44120990; MD5 checks in hiraiwa_rewire.py). All raw source CSVs and R code were downloaded and verified; not redistributed here. 40 site-season communities and 572 pollen rows. Join pollen site-season to the original community data on season, TM_z and FG_Pla_z (two independently supplied numeric metrics); exact one-to-one site name crosswalk across all 8 locations (chiba=tateyama, ibaraki=hitachinaka, ishihama=hitachi, nii=niijima). Island is dist>0 in original metadata. Average flower observations within site×plant×season; equal weight per cell, not per flower. Compare within exact original plant name × season with both mainland and island records. Mean depth per plant from all cells, centered across plant means and scaled per 10 mm, so the depth interaction concerns between-plant variation in the island response, not within-plant change. Original pollen_z and visit_z are supplied metrics. log_pollen is log(1+mean raw deposited grains), not log of individual grains and not a reproductive fitness endpoint.

| Panel / endpoint | island × depth per 10 mm | 95% interval | p |
|---|---:|---|---:|
| All matched, pollen_z (119 cells, 551 flowers) | −.432 | [−1.011,.147] | .1212 |
| All matched, log_pollen | −.739 | [−1.410,−.069] | .0350 |
| Complete common cells, pollen_z | −.603 | [−1.158,−.049] | .0369 |
| Complete, log_pollen | −.879 | [−1.499,−.259] | .0122 |
| Complete, visit_z | +.162 | [−.464,.788] | .5600 |
| Complete, TM_sp (negatively signed mismatch index) | −1.885 | [−3.775,.006] | .0505 |
| Complete, FG_Pla_sp (functional generality) | −.290 | [−1.371,.791] | .5458 |
| Complete pollen_z, control visit_z | −.615 | [−1.158,−.072] | .0316 |
| Complete pollen_z, control visit/matching/generality | −.626 | [−1.299,.048] | .0640 |
| Complete, paired standardized pollen_z minus visit_z | −1.127 | [−1.943,−.310] | .0138 |
| Complete, paired standardized log_pollen minus visit_z | −.636 | [−1.255,−.017] | .0455 |

Fixed plant×season intercepts, site and plant clustered score sum (CR1 finite cluster counts, double counts intersection; t min(site,plant)−1=7 df). Difference of standardized outcomes uses their pooled cell SDs in the identical complete support, so this is a direct joint contrast, not comparison between p values, not pollen-per-visit and not causal mediation. All 10 plants have matched cells; deletion ranges for paired pollen_z−visit_z depth slope: site −1.228 to −1.014, plant −1.288 to −.321. Full normalized pollen sample not nominally significant; complete-case selection and source normalization matter. Eight sites only, mainland 3; no multiplicity correction across exploratory outcomes and no equivalence test for visit frequencies. Between-site environmental differences may remain. In the within-site plus plant×season FE sensitivity, functional diversity (FDQ) × depth vs species richness × depth associations are imprecise; no independent attribution to functional diversity here. Joint morphology/frequency/generality adjustment does not establish mitigation or mediation. Source publication itself investigates functional diversity loss and trait matching; this reanalysis contributes direct paired frequency-versus-pollen contrast in the identical species and seasons.

## B. Broad public network screening — why actual visitor turnover cannot yet be linked to that outcome

EuPPollNet v1.3.0 (doi:10.5281/zenodo.15183272; commit 806744c52d1ef7b64b756ad9ea68f20a7de2da9f) 623,476 records and Web of Life weighted networks (prior archived snapshot, check member hashes). Public coordinates classified by exact GSHHG high-resolution L1 mainland polygons (first six as previous analysis), then exact island polygons; 1,108 mainland, 198 island and 8 unclassified unique coordinates, no sea-coordinate snapping. Classification derived locally; rewire_sites.csv is public-coordinate provenance, not the protected island flora. Match accepted exact binomial plant name, same sampling method, same database, nearest mainland site within 500 or 1000 km; within-study first screen and broad four-main-order metadata screen. Pool EU study×coordinate×method across networks/years, retain at least 20 encounters/weight units, ≥2 visitor labels, ≥80% species-resolved visitor weight; require ≥20 resolved encounters for equal-record comparison. WOL weighted interactions are not treated as standardized count data, and yielded no qualifying pairs in either radius. Study-level DOI duplicate filter against EU. No actual origin of plants inferred.

| Screen | Pairs before equal record sampling | Plant species | After sampling |
|---|---:|---:|---:|
| Same-study broad EU, 500 km | 0 | 0 | 0 |
| Broad EU, 500 km | 0 | 0 | 0 |
| Broad EU, 1000 km | 9 | 2 | 9 |
| Relaxed orders EU, 500 km | 5 | 3 | 5 |
| Relaxed orders EU, 1000 km | 61 | 20 | 59 (19 species, 7 island study labels) |
| Global WOL, 500/1000 km | 0 | 0 | 0 |

At fixed 20 identified visitor counts each side, 500 hypergeometric draws, equal weight per plant: relaxed EU 1000 km mean island visit share by partners not drawn mainland .651 vs .153 pooled common-frequency multinomial null; turnover (1 − shared / min richness) .686 vs .229. This describes recorded portfolio differences beyond a simple common pooled frequency reference; same method is not same study/season/effort, local environmental and recording differences can cause turnover. It is not a temporal replacement test. Nested broad screen covers only two plants and one study on each side. No population inference or arbitrary p-value from duplicated site pairs.

Exploratory focal reach at 10/20 mm uses binary potential capability from the 500 prior public trait posterior draws (integer reach categories, exact public labels; rewire_reach.npz; no protected island data), only if ≥80% of focal record weight resolved on both sides. Excluded nonfeeding/uncertain hawkmoth genera remain unresolved. Non-focal visitors are not assumed short; this estimates **three-family potential reach share**, not total flower accessibility or pollen receipt. Conditional on a reaching visitor sampled mainland, relaxed EU 1000 km 10-mm sample 53 pairs/16 plants/7 island studies: mean loss of mainland reach contributions by unshared visitor labels .115, novel island reach contribution .015, net reach share change −.110. At 20 mm 33 pairs/7 species/4 island studies: loss .196, novel .001, net −.195. Fixed thresholds are only scenarios, not actual individual flower depths. No claim of full functional replacement or cross-matching this dataset to the Japanese pollen data.

## C. Implications for H4

An observationally distinctive prediction is that visit frequency can be maintained while pollen receipt decreases selectively for deeper flowers. The matched Japanese contrast supports such a divergence; visitor-specific effectiveness and measured compensation are not separable with these public summaries. Avoid claiming a global mechanism or proving which short-mouthpart visitors replace which long-mouthpart visitors. The direct functional test uses published actual stigma pollen counts, not the prior global candidate occupancy proxies. Dryad 2017 visit-matrix file (doi:10.5061/dryad.pm29d, file 45693) metadata found, but complete workbook could not be retrieved during local acquisition; no previews imputed. Actions executes the public-data analyses from pinned original inputs and derived public geographic/reach keys; no private island data or original source rows distributed in artifacts.
