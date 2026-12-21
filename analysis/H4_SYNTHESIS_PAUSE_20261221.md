# Article A — H4 synthesis and pause point (2026-12-21)

Status: **analysis paused by author request**. Consolidation only; no refit, new hypothesis test, manuscript change, selector change, or merge. This document separates the frozen Article A evidence spine (October archive) from December exploratory mechanistic follow-ups; it does not promote the latter into the frozen paper.

## Scientific conclusion

Island isolation is associated with recurrent reproductive assurance but contingent floral composition. The original H4 functional bridge supports lower contemporary pollen limitation in plants with reproductive assurance or accessible flowers. Geographic variation in functional pollinator replacement is a biologically plausible explanation for regional floral diversity, but the new global analyses have not identified it as the mechanism. The absence of predictive improvement is a negative result for the specific opportunity/weighting/compatibility models, not evidence that real pollinator substitution is absent.

## Evidence hierarchy

| Layer | Result | Evidentiary role |
|---|---|---|
| Frozen H1 | Self-compatibility increases across all four geographic strata in broad and regional-native-compatible analyses; other floral states differ in direction and sensitivity. | Recurrent reproductive assurance, not universal floral simplification. |
| Frozen H2 | Accessibility-isolation association remains FDR-supported in northern high latitude and tropical broad All after selfing-core adjustment; tropical Direct-only not FDR-supported. | Conditional association; not proof of an independent selective pathway. |
| Frozen H3 | GloPL pollen-addition: 2969 experiments, 919 publications; corrected log-isolation slope +0.09191, p=.01594; offshore-only +.22031, p=.02459; supplemental-only sensitivity unsupported. | Contemporary reproductive pressure, not direct pollinator counts or historical selection. |
| Original H4 (post-hoc) | Exact matched selfing-core score 455 species/409 publications, beta −.29830, p=.00417; generalized accessibility 143 species/143 publications, beta −.29566, p=.02334. | Functional compatibility with reduced pollen limitation; no historical causal mediation. |
| December tropical selfing extension (PR 388) | 957 islands, autonomous/delayed selfing +5.77 pp per SD isolation, conditional null +4.94 pp, excess +.83 pp (p=.5835); SC-only excess +.21 pp (p=.9293, 900 islands). | Compatibility/lineage sorting can explain the pattern within this null; additional enrichment not detected; substantial missing autonomy and origin data. |

## December H4 follow-up chain

| Test | Result |
|---|---|
| Three vs six pollinator source opportunities | Same 73–74 islands by trait; 21 incremental sensitivity fits, none nominal p<.05. No improved regional explanation from adding other bees, hoverflies, hawkmoths. Strict source-local data had no eligible tropical islands. |
| Species-dependent guild opportunity loss | 187 correlated interaction estimates, none nominal p<.05; joint/pooled geographic prediction generally worse. |
| Empirical visit × conspecific pollen-deposition calibration | Page/Nicholson 58 strict contexts / 47 plants / 26 study families; exact source regional model not estimable (zero tropical islands at primary threshold); hybrid mostly guild-average transfer. No supported increment across 72 fitted model families. |
| Selective vs mean opportunity loss | 45 sensitivity panels: no evidence selective loss explains additional regional pattern, all worsen geographic held-block performance. |
| All-animal pollination dependence (Rodger exact species) | 136 islands/232 plants, northern slope −.0394, 95% geographic-block CI [−.0667,−.0121], within-family label null p=.070; tropical interaction unsupported. Breadth on 102 islands/155 plants unsupported. Excluding GloPL-source measurements weakens dependence slope. Total dependence is not substitute-guild function. |
| Cross-guild compensation flow | 18 sensitivity fits, 0 supported rescue terms, 0 improve blocked CV versus geographic baseline. Only 6/18 better than no-compensation loss model. 50% and 100% capacity increase are hypothetical. |
| Morphological matching constrained flow | Public sources: 2279 plant tube lengths, 1907 compiled symmetries, 412 mouthpart lengths, 573 ITDs, 338 body lengths. Network exact match: 407/1094 plant tube lengths, 40/1835 visitor mouthparts, 95 plants with at least one fully specified pair. Median complete-weighted coverage 1.41–2.39%; at ≥50% complete pair coverage only 1 northern island for radial trait and none for others. 18 sensitivity fits; optimistic morphology net-loss RMSE improves vs unrestricted in 11/18, 0 vs baseline. No incremental morphology coefficient nominal p<.05. Radial rho=.5 incremental beta +.860 [−.290,2.011], p=.137, exploratory and not robust at rho=1. |
| Independent public pairing feasibility audit | Page strict-predicate raw 313 rows; only 13 joint morphology/pollen rows, 10 plants, 0 tropical, zero contexts with two complete visitors. Thus no empirical calibration of assumed morphological thresholds from these data. |

The three direct floral traits were plain color, radial symmetry and shallow tube. The mechanistic panel is much smaller than the full flora; all 18/45/72/187 counts are correlated sensitivity/model results, not independent replications. Recorded visitation/guild opportunity, transferred importance, modeled compensation capacity and observed delivery/reproduction are distinct outcomes. Missing traits and occurrence records must not be treated as biological absence. The broader source-pool transfer does not imply local mainland source-site observations. Shape/mouthpart tolerance (1.5× bilateral, 2× radial; mouthpart reach ≥ tube length) is hypothetical, not an experimentally verified mechanical constraint.

## Editorial disposition

- Keep recurrent reproductive assurance and region-dependent floral composition central.
- Retain original H4 lower-pollen-limitation functional bridge with explicit post-hoc status and separate sample sizes.
- H4 pollinator replacement extension is **exploratory, not supported at current coverage**. Condense the sequence in a supplement or a bounded discussion paragraph; report null/coverage failures, not just partial favorable CV comparisons.
- Do not claim that tropical alternative guilds compensate more than northern guilds: the six-vs-three proxy actually descriptively rescued less focal opportunity in the tropics, with no inferential regional contrast. Nor assert that real substitutions are absent, or that pallor necessarily evolved within lineages.
- Pause additional model tuning. If analysis resumes, priority is independent paired tropical mainland source visitation × conspecific pollen delivery with measured floral and visitor morphology, plus selective exclusion/open/total exclusion experiments. Only then test on frozen regional support; no lowering gates solely to obtain a fit.

## Reproducibility pointers

- Parent December article A exploration: [PR 388](https://github.com/zuizui0223/island/pull/388); frozen manuscript unchanged.
- [Selective loss replay](https://github.com/zuizui0223/island/actions/runs/50707308471)
- [Empirical sources](https://github.com/zuizui0223/island/actions/runs/50710468612) and [results](h4_empirical_macro_20261221/RESULTS.md)
- [Cross-guild replacement](h4_crossguild_replacement_20261221/README.md) and [successful Action](https://github.com/zuizui0223/island/actions/runs/50711871581)
- [Morphological replacement](h4_morphological_replacement_20261221/README.md), [source acquisition](https://github.com/zuizui0223/island/actions/runs/50712469755), [successful model replay](https://github.com/zuizui0223/island/actions/runs/50713272844), [pairing audit](h4_morphological_replacement_20261221/PUBLIC_PAIR_AUDIT.md).
- Protected raw flora and network joins were fitted locally; Actions verified public source acquisition, anonymous-moment inference/replay and flow calculation validation, not a complete protected raw-data refit in CI. No private rows committed.

**Recommended wording:** Island isolation is associated with recurrent reproductive assurance, whereas floral responses are geographically contingent. Independent pollen-supplementation evidence indicates a contemporary reproductive constraint, and exact-species comparisons are consistent with lower limitation in plants expressing assurance and accessible flowers. Although regional differences in the substitutability of pollination functions provide a testable mechanism, occurrence-based and empirically calibrated replacement models did not robustly explain the geographic variation in floral responses on current matched support.
