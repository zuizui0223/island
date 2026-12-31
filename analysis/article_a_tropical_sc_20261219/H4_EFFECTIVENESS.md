# H4: empirically calibrated pollination importance and island floral response
2026-12-21. Follow-up to H4_DEPENDENCE_LOSS.md.

## Data acquisition
Page & Nicholson et al. 2021, American Journal of Botany,
doi:10.1002/ajb2.1764. Figshare paired table doi:10.6084/m9.figshare.16160265.v1
(file 30155367, MD5 dc493fa8966cd4fda26f692bdbda1038);
metadata doi:10.6084/m9.figshare.16337136.v1. Actions acquisition
50679182858, artifact 17386963701, SHA256
e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a.
Raw paired table: 623 rows, 102 plants, 69 study IDs (as supplied, study
suffixes retained for pairing). 145 Bombus, 28 butterfly, 21 nectar bird,
252 other bee, 72 hoverfly, 11 hawkmoth and 94 other/unresolved rows.
Conservative taxonomic mapping to the six existing occurrence groups:
bird restricted to Trochilidae/Nectariniidae genera; butterfly/hawkmoth
classified by named taxon even where original group has an apparent
mismatch (Macroglossum/Vanessa); unresolved Apoidea and non-target visitors
retained in denominator of measured shares. All 623 rows have nonnegative
paired numeric values, but only explicit visit/flower rate metrics included
in main and expanded modes. Strict subset: native noncrop plants,
conspecific pollen deposition per visit, rate data, >=2 visitor taxa,
positive rate and weighted denominators, 58 contexts / 47 plants /
26 study families. Native all endpoints sensitivity: 79 contexts / 67
plants / 42 families. All rate data: 94 contexts / 82 plants / 48 families.
Within context (study ID, years, lat/lon, plant, endpoint and visit metric),
normalize v and v*e shares separately. Equal sites within study and studies
within plant. This measures potential pollination importance among
reported taxa, not whole lifetime reproductive success. The metadata
license is unspecified; raw source files retained as Actions artifacts,
not committed. Additional Dryad downloads Ballantyne 2015 (17pp3),
Gallagher/Campbell 2020 (D19X0D), Foldesi 2020 (05qfttf1n) returned
401/403; no data fabricated. First two studies already appear in Page
table; avoid duplicate study inclusion. Földesi measures SVD but is not
an independent paired frequency dataset without further study matching.

## A. Direct analysis: empirical plants only
Same WCVP mainland source plant pool transfer and island clade-centered
outcomes as earlier. Weight each species' lost guild opportunity
L=min(1,S)*(1-J/S) by v-share or v*e-share; source zero observed means
no documented source opportunity, not true absence. Contrast negative
(vivid/zygomorphic/deep) vs positive (plain/radial/shallow) plant states.
No source extrapolation to unmeasured plant species in A. Source-site
matching also evaluated separately. At >=30 GBIF records and >=3 measured
plants per trait state, strict support north/tropical:
plain 0/0, radial 15/0, shallow 13/0. Even all visit-rate data:
plain 16/0, radial 15/0, shallow 15/0. Relaxing to one plant per state
in all-frequency data yields plain 22/4, radial 19/1, shallow 49/2.
Strict geographical local-source support contains zero tropical islands.
No regional comparison reaches the pre-existing minimum 8 per region
and 35 islands overall. Direct test NOT ESTIMABLE; no coefficient reported.

## B. Secondary macro transfer calibration
To retain same island and plant sets as the previous 6-guild analysis,
calibrate visitor taxon counts from the mainland network using empirical
relative visitation/per-taxon importance. For each matched empirical
context, normalize v or v*e across reported taxa to mean 1 and average
within guild, then within study and equally across studies. Multiply
network taxon counts by these guild-specific factors, normalize across
all guilds (including other), and take source-pool trait-state loss contrasts.
This transfers guild-average behavior to unmeasured plant species; not
plant-specific measured frequency/effectiveness. Hybrid replaces network-
calibrated weights with matched plant species empirical context shares when
available (may be measured at other localities, including islands). Median
measured fraction strict hybrid: plain 0%, radial 2.59%, shallow 5.45%.
Strict calibration n=73/74/74 (53 north, 20/21/21 tropical). Other
3 calibration scopes and 10/60 effort thresholds are correlated
sensitivity analyses. Calibration factors for Bombus 1.354/1.450,
butterfly .724/.392, nectar bird 1.102/1.113, other bee 1.078/1.128,
hoverfly .782/.595, hawkmoth 1.342/.172 (visitation/importance relative
per reported taxon under strict; not absolute efficiency). Bird and
hawkmoth calibration based on only 4 and 5 studies, respectively;
uncertainty in factors not fully propagated into spatial regression.
Four models: M0 isolation x region + previous controls; M1 add visitation
weighted loss; M2 add visitation and difference PI-minus-visitation;
M3 add PI weighted loss instead. Same geographic blocks, 2,000-km kernel,
HC3, area/climate/effort/sampling/source covariates and WP clade correction
as previous. Paired regional slope changes; common blocked CV folds.

| Trait | Incremental importance beta [95% CI] | p | PI-weighted regional slope M0 -> M3 | Paired change p | RMSE M0/M1/M3 |
|---|---|---:|---|---:|---|
| Plain | .167 [-3.478,3.811] | .926 | -.760 -> -.743 | .993 | 2.603/3.154/3.176 |
| Radial | .423 [-.347,1.193] | .270 | .045 -> -.045 | .830 | .901/1.012/1.017 |
| Shallow | -.472 [-1.372,.428] | .292 | 2.518 -> 2.602 | .916 | 3.244/3.376/3.382 |

Across 72 fitted model families no nominal p<.05 for incremental or PI
coefficients (144 correlated estimates). Hybrid strict shallow isolation
regional difference increases from 2.518 to 2.722 (paired change p=.818).
No evidence of improved explanation in the transferred calibration; cannot
interpret as refutation of pollinator-mediated selection. A is nonestimable,
B is not genuine plant-specific measurement coverage. Raw-private local
preprocessing and public acquisition distinguished from Actions replay
of compressed anonymous Schur sufficient matrices and local empirical
calibration audit. The original paper's broader H4 pattern should remain
separate from these mechanistic subsets.
