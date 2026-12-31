# H4 empirical visitor-channel substitution
Uses frozen public GBIF facets (run 50627852791; hash in aggregate) and mainland
plant-visitor links from the pinned EuPPollNet and Web of Life snapshots used
for H4_BACKUP. Network preparation includes weighted AND unweighted positive
links, removes recorded duplicate DOIs, restricts EU to broad insect-order
sampling, resolves visitor species and accepted WCVP plant names. Study and
site equal weights. All plants with an observed link to any of the three focal
guilds (Bombus, six butterfly families, three nectar-bird families) eligible;
no requirement for a bee link. Other guilds not assumed absent or ineffective.
Mainland source pool is the existing 1000-km WCVP candidate roster; no realized
island flora used for predictor. Each plant's empirical visitor-guild set is
site-specific; do not combine distinct sites into a fictional community.
For each guild expected source richness S and shared richness J from independent
joint 3-guild sample rarefaction. Opportunity A=min(1,S); retained opportunity
R=A*J/S, zero when S=0, which means zero modeled opportunity not proven
absence. Hypothetical any-guild opportunity = 1-product(1-A_g), retained =
1-product(1-R_g). Loss = difference; single-guild comparison = mean loss over
recorded guilds; backup advantage is the trait-state loss contrast for any
guild minus that for single guild. Positive value denotes greater loss of
negative-state plants relative to positive-state plants. Sensitivity to
perfectly correlated opportunities uses max(A)-max(R), not a mathematical
bound on the difference of two probabilities. These are explicit exchangeable
guild-opportunity scenarios, not measured service, actual plant-level
pollination probabilities, migration distances or direct pollen deposition.
Species with multiple observed guilds may have unequal efficiencies, omitted
guilds, and unobserved links. Source plant trait coverage very sparse.

Outcomes: direct-only unambiguous floral traits, WP clade-20 centered residual
percentages, non-documented-introduced flora. Controls area, climate, effort,
trait sample counts, source-state sample counts, source pool size, source
richness and source guild proportions. Spatial-block / overlapping-source
HC3 kernel. Primary >=30 joint records and >=3 assessed plants per trait state.
Sensitivity >=50% observed partners among focal guilds, >=5 assessed source
plants per trait state, 10/60 joint records. Common island set within each
endpoint, not across endpoints. Aggregate sufficient statistics only, no
raw private plant information. CI reproduces fitted model, not private
preprocessing. Primary results:
- shallow/open 94 islands (70 N,24 T): backup coefficient +1.173 pp/SD,
  95% CI -0.652 to 2.997, nominal p=.199. Positive across eligible filters
  but not established; strict >=5 source plant state count has only 2 tropical
  islands and is not fitted.
- radial 100 (70 N,30 T): -0.242 [-0.669,0.184], p=.256.
- plain 96 (70 N,26 T): -0.333 [-1.151,0.485], p=.412.
No primary backup contrast supports an effect at nominal .05. Plain
any-guild loss advantage slope -0.868, p=.039, opposite to predicted
positive filtering; exploratory and not corrected. Regional shallow slope
difference persists after adding backup scenario (4.04 -> 3.58 pp/SD
isolation; p=.026 in added model, not a test of slope change). Do not compare
this selected sample's regional coefficient directly with the prior 106-island
sample. Median source plant coverage 2.09% N, ~0.65% T in primary. Actual
pollination efficiency and broader guilds are not measured. H1–H3 unchanged.
