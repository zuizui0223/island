# Pair-atlas phi interval inventory — 6 December 2026

Source: [original anonymous aggregate](https://github.com/zuizui0223/island/blob/ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194/research/fd_own_db/current/plant_syndrome/results/20261125_plant_syndrome_q2/pair_atlas_verified_job_log_summary.json), blob d6730e04db0020889ed3847d622eac58a7bfbeba; [original implementation](https://github.com/zuizui0223/island/blob/ecb9ec4444d81cbad2f5e0ef421bdd8aa94a2194/research/fd_own_db/current/plant_syndrome/scripts/plant_syndrome_pair_atlas.py). Same-species single-state Direct floral trait pairs; each template defines compatible states on both axes. Phi is the correlation between the two binary compatibility indicators, with nonconstant axes on both sides. Outcome is island minus candidate-mainland phi. No animal observation, measured pollinator specificity, or isolation slope. Source panel gate: >=200 eligible islands, >=30 groups, >=1800 valid bootstrap draws in each grouping. Phi-specific finite subsets can be smaller. This inventory separately reports whether the original panel gate's numerical thresholds are ALSO met by both phi subsets (with nondegenerate flag); this additional flag is an inventory diagnostic, not a newly prespecified significance gate.

All 256 template×panel rows in [PAIR_ATLAS_PHI_ALL_ROWS.csv](PAIR_ATLAS_PHI_ALL_ROWS.csv). [PAIR_ATLAS_PHI_DISJOINT_DONOR_COMPARISON.csv](PAIR_ATLAS_PHI_DISJOINT_DONOR_COMPARISON.csv) retains every 64 scope×trait-pair×template comparison between geographically nearest five and climate-matched ten mainland references with disjoint donor names. The original estimable parent gate and two intervals in the same direction in both donor modes define the descriptive shortlist below. These are not new tests, do not imply equivalence or causal effects, and cannot be counted as independent confirmations. Different donor methods can change eligible carriers. The reported phi support check is especially important for smaller documented-native samples.

| Scope | Pair | Template | Geo phi N | Geo block / source mean | Climate phi N | Climate block / source mean | Both extra phi support |
|---|---|---|---:|---:|---:|---:|---|
| all_recorded | flower_primary_color × floral_form | hawkmoth | 1804 | -0.04003 / -0.02898 | 1801 | -0.05164 / -0.06345 | yes |
| original_native | flower_primary_color × floral_symmetry | specialist_bee | 319 | -0.05497 / -0.07892 | 318 | -0.05395 / -0.09493 | yes |
| all_recorded | flower_primary_color × tube_depth_class | bird | 1045 | 0.09605 / 0.07793 | 1049 | 0.08368 / 0.05920 | yes |
| all_recorded | flower_primary_color × flower_size_class | bird | 1685 | 0.05027 / 0.05001 | 1684 | 0.05315 / 0.04240 | yes |
| all_recorded | flower_primary_color × flower_size_class | bat | 1682 | -0.06869 / -0.06004 | 1681 | -0.06064 / -0.07178 | yes |
| all_recorded | floral_form × floral_symmetry | specialist_bee | 1936 | 0.02469 / 0.02324 | 1939 | 0.03162 / 0.04562 | yes |
| all_recorded | floral_form × floral_symmetry | open_generalist | 2204 | -0.02417 / -0.02077 | 2199 | -0.03475 / -0.01860 | yes |
| original_native | floral_form × floral_symmetry | specialist_bee | 245 | -0.11535 / -0.08519 | 245 | -0.09519 / -0.05899 | yes |
| original_native | floral_form × floral_symmetry | open_generalist | 287 | -0.14523 / -0.08159 | 286 | -0.14960 / -0.08672 | yes |
| all_recorded | floral_form × tube_depth_class | bird | 1710 | 0.07692 / 0.11831 | 1717 | 0.08216 / 0.11553 | yes |
| all_recorded | floral_symmetry × tube_depth_class | specialist_bee | 1900 | 0.04442 / 0.02480 | 1898 | 0.05120 / 0.05927 | yes |
| all_recorded | floral_symmetry × tube_depth_class | open_generalist | 1898 | -0.03751 / -0.06711 | 1896 | -0.03949 / -0.04844 | yes |
| original_native | floral_symmetry × tube_depth_class | specialist_bee | 222 | 0.08901 / 0.07019 | 222 | 0.11078 / 0.10991 | yes |
| original_native | floral_symmetry × tube_depth_class | open_generalist | 223 | -0.05702 / -0.07235 | 223 | -0.05556 / -0.06215 | yes |
| original_native | floral_symmetry × flower_size_class | specialist_bee | 257 | 0.07838 / 0.08698 | 257 | 0.08544 / 0.11019 | yes |
| all_recorded | tube_depth_class × flower_size_class | bird | 1575 | 0.05011 / 0.03090 | 1584 | 0.05041 / 0.05415 | yes |
| all_recorded | tube_depth_class × flower_size_class | open_generalist | 1848 | 0.02324 / 0.02194 | 1847 | 0.02827 / 0.01568 | yes |
| original_native | tube_depth_class × flower_size_class | bird | 180 | 0.16557 / 0.15563 | 184 | 0.13497 / 0.11268 | no |

All-recorded repeats 11, documented-native repeats 7; 11 and 6 also meet the numerical phi-subset support screen. Notably, bird-like depth×size has positive phi in both reference modes in documented-native flora (180/184 phi islands), but falls below the 200-island numerical support screen. Do not present it as a supported primary result. Specialist bee-like form×symmetry changes from positive all-recorded to negative documented-native; this is a scope-sensitive comparison, not a direct matched origin effect. Generalist-like form×symmetry and symmetry×depth are negative in both scopes, and specialist-bee-like symmetry×depth positive in both. These contrasts do not establish selection, pollinator replacement, or a general syndrome. Four-question primary direction tests are not rescued by a favourable exploratory pair. Colour–taxon sensitivity: paired same-direction counts 27/72 spatial-only, 1/72 genus-weight-only, 0/72 joint group/genus-weight; no calibrated multiplicity-controlled test.

Source status and interval directions are separate; all adverse and unavailable entries retained. No model refit.
