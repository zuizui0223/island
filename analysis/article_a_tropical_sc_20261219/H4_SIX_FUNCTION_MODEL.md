# H4: matched six-vs-three floral test (2026-12-21)
## Evidence and coverage
Acquisition run 50667546516: six partitioned public occurrence jobs completed.
Local integration of the same six artifacts reported 129 failed requests
of 1,416, zero subtraction mismatches; failed requests were not treated
as biological absences. At >=30 matched records, 81 islands globally,
including 53 northern midlatitude and 23 tropical islands, had complete
occurrence panel support. Trait/source matching reduces this further.
Archived private flora/trait inputs are not committed. Network input from
public network rebuild; hashes in the provenance JSON. The archived
2026-11-11 flora, direct audit and WCVP native ranges are used locally.
## Comparison
Strict local-site source test has zero eligible tropical islands for all
three traits (43 candidate islands), so no regional slope comparison
can be estimated there. The feasible source-pool transfer follows previous
source-pool analyses: intersect the same mainland polygons with TDWG level-3
geometry, require >=80% approximate geographic assignment and >=1% source
area per region; use WCVP native-range codes and exact lowercase names
without using island flora. Source network observations may be from other
mainland localities. TDWG geojson hash and other inputs in provenance.
Equal sites within study and equal studies per source plant; >=3 plants
per state. Each trait uses identical source plants/sites and island response
rows across models. Three focal groups = Bombus, butterflies, nectar birds;
six adds other bees, hoverflies and hawkmoths. For each recorded guild, source
opportunity is min(1, source richness); retained opportunity multiplies by
its shared/source richness ratio. Independence among guild opportunities is
a modeling scenario, not observed effective pollination. Loss is the difference
in probability of at least one opportunity at source versus island;
incremental contrast = six-minus-three selective loss (negative floral state
minus positive state). The rescue fraction is additional retained-channel
coverage among focal-three lost opportunities under independence; net loss
can rise when adding groups creates new source opportunities. No claim of
observed extinction, detectability correction, or actual pollen deposition.
Four models each include region x standardized log isolation and area,
climate, effort, sample sizes, study count, source richness and old guild
share. M0 controls only; M1 focal-three contrast; M2 focal-three and incremental
contrast; M3 six contrast instead of three. Outcome is island percentage
points centered by WP phylogenetic clade (20-depth), excluding documented
introduced plants. HC3 sandwich with spatial/source block and 2,000 km
distance kernel; paired covariance for regional slope differences.
Held-out geographic blocks are common to all four models, not completely
independent source pools. Sensitivity: 10/60 records, common focal-three
plant/sites, >=50% of linked visitors covered.
## Main results (>=30 records)
| Trait | N (north/tropical) | M0 regional interaction | M1 | M2 | M3 | M2 incremental beta [95% CI] | Paired M3-M1 slope change [95% CI] | M1/M2/M3 spatial CV RMSE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Plain color | 73 (53/20) | -0.760 | -0.402 | -0.234 | -0.676 | 0.475 [-3.495, 4.444] | -0.273 [-1.502, 0.956] | 2.595/2.805/2.890 |
| Radial symmetry | 74 (53/21) | 0.045 | 0.354 | 0.202 | -0.042 | 0.156 [-0.976, 1.287] | -0.396 [-1.728, 0.937] | 0.858/0.995/1.019 |
| Shallow tube | 74 (53/21) | 2.518 | 1.883 | 1.744 | 2.549 | -0.377 [-1.891, 1.137] | 0.666 [-0.606, 1.937] | 3.261/3.511/3.485 |

M2-M1 paired slope differences are respectively +0.168 (p=.597),
-0.152 (p=.702), -0.139 (p=.656). M3-M1 p=.653/.548/.293.
The baseline regional interaction itself has p=.481/.928/.077.
No fitted sensitivity provides nominal p<.05 for the incremental term (21
fits; minimum p=.445). Common-three and coverage50 shallow comparisons
have only six tropical islands and do not meet the minimum eight. Adding
three groups does not explain regional slope differences on the matched
support; not proof of ecological equivalence or absence of substitution.
In particular, shallow-tube regional contrast is not attenuated under M3.
Outcome supports retaining the full-panel macroecological regional pattern
separately from this much smaller mechanistic support, rather than asserting
a demonstrated six-guild mechanism. Local private-data fit and CI replay
from exported anonymous sufficient statistics are separate steps; workflow
verifies coefficients, paired changes and prediction summaries against
local results, not the raw private-data preprocessing.

## Direct substitution summary
Matched island means (dimensionless scenario opportunity units):
| Trait | North 3 / 6 loss | Tropical 3 / 6 loss | North rescue fraction | Tropical rescue fraction |
|---|---:|---:|---:|---:|
| Plain | .276/.568 | .621/.803 | 29.5% | 3.7% |
| Radial | .304/.556 | .550/.750 | 29.2% | 8.5% |
| Shallow | .300/.553 | .541/.737 | 27.8% | 8.4% |

These descriptive fractions use the ratio of the regional mean rescued loss
to the regional mean three-channel loss, not a mean of island ratios;
no inferential regional contrast for the rescue fractions is supplied.
Under this proxy, added channels cover more *previously lost* focal-three
opportunity in the north, not the tropics. Six-channel net losses rise in
both regions because newly counted source channels also contribute losses.
This is informative about the recorded source/retained opportunity landscape,
not proof of regional differences in effective functional substitution.
