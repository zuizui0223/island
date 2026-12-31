# H4: source plant dependence x guild loss (2026-12-21)
## Estimand and matched support
Follow-up to H4_SIX_FUNCTION_MODEL.md (public acquisition run 50667546516,
matched six/three replay 50669028292). Same native-range source plant-site
sets, direct trait audit, island flora and WP 20-depth clade-centered floral
state proportions (percentage points), excluding documented introductions.
73 islands for plain floral color (53 north, 20 tropical), 74 each for radial
symmetry and shallow tubes (53 north, 21 tropical) at >=30 matched records.
WCVP source native-range assignment is a transfer approximation: source
network sites may be outside actual mainland source polygons; strict
local-site analysis had zero eligible tropical islands in previous work.

For each plant-site, dependency proxy is the proportion of distinct linked
visitor taxa in a given guild, denominator includes all resolved visitors
including groups outside the six. Equal sites within study, equal studies
within plant, and equal plants in each trait state; use the contrast
negative (specialized/vivid/deep/zygomorphic) minus positive state.
This is a visitor-taxon share proxy, not measured visitation frequency,
pollination effectiveness, exclusion effect or true dependency. Sensitivity:
recorded guild exclusive (no other recorded group in plant-site), not proof
of physiological dependence. No new effectiveness data were collected.
Source-gated recorded opportunity loss L=min(1,S)*(1-J/S), where S source
matched richness, J shared matched richness, defined zero if S=0 (no
documented source opportunity). This is not detection-corrected true loss.
Positive interaction coefficient is prediction of positive trait excess when
negative-state plants have greater guild dependence and recorded loss is greater.
For each guild use standardized dependency, loss, and their standardized
product; single-group fits, joint six-group fits, and secondary low-dimensional
pooled model (raw sum of six dependency contrasts times corresponding raw
loss, standardized; main effects sum dependency and mean loss).
All models include baseline region, standardized log isolation, interaction,
area, four climate PCs, effort, trait sample size, two source state sample
sizes, study count, source richness, and share of original three guilds.
HC3 with same prior spatial/block kernel, df=blocks-1. Paired cross-model
regional slope change from joint influence covariance. Common holdout blocks
within each model triplet. Holm correction within single/joint/pooled
families, separately per sensitivity setting (not independent replications).
FWL residualized target sufficient statistics reproduce joint estimates and
robust covariance; local refit from existing archived inputs, CI replay
does not claim to reproduce private raw-data ingestion.

## Results
Primary individual fits (beta, p, same support):
| Guild | Plain | Radial | Shallow |
|---|---|---|---|
| Bombus | +0.028 (.976) | +0.070 (.836) | -0.284 (.635) |
| Butterfly | -0.359 (.394) | +0.033 (.920) | -0.002 (.998) |
| Nectar bird | -0.745 (.712) | +0.210 (.262) | +0.629 (.898) |
| Other bee | +1.193 (.311) | +0.107 (.685) | -1.114 (.132) |
| Hoverfly | +0.344 (.564) | -0.005 (.973) | -0.253 (.675) |
| Hawkmoth | +0.022 (.954) | +0.010 (.925) | -0.549 (.269) |

122 model triplets fitted across trait/proxy/effort/coverage conditions;
187 interaction estimates, none nominal p<.05 (min p=.05687). This includes
correlated sensitivity fits, not 187 independent tests. Joint six-guild
model attenuates shallow regional slope numerically (+2.518 to -0.619),
but paired change -3.137 [-17.639,11.364], p=.661; joint model ill-conditioned
(condition 164), spatial CV RMSE worse (3.244 to 6.067).
For all three traits joint blocked CV worsens; therefore numerical
attenuation is not evidence of explanation.
Secondary pooled model:
| Trait | pooled beta [95% CI] | p | regional slope baseline -> full | paired change p | blocked CV RMSE base -> full |
|---|---|---:|---|---:|---|
| Plain | +0.560 [-6.881,8.001] | .879 | -.760 -> -.533 | .926 | 2.603 -> 3.467 |
| Radial | +0.099 [-1.204,1.402] | .878 | .045 -> -.362 | .507 | .901 -> 1.075 |
| Shallow | -.709 [-3.131,1.714] | .554 | 2.518 -> 2.724 | .854 | 3.244 -> 3.423 |

Primary sensitivity comparisons with common-three or coverage50 for shallow
have only 4 or 6 tropical islands (minimum 8); not fitted. Exclusive
guild proxy gives no clear measured interaction. Report H4 regional pattern
from full macro panel separately: source opportunity losses and taxon-share
weights have not explained regional trait response on limited matched
support. A genuine mechanism test needs more regionally matched
plant-by-guild quantitative visitation/effectiveness or exclusion data;
absence of association here is not absence of pollinator-mediated selection.
