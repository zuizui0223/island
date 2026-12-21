# H4: source guild composition and retention as explanations of regional floral responses
Frozen input: run 50627852791 artifact 17367156452; exact facet SHA256 in
aggregate. 177-island screen: 1003/1062 requests succeeded; joint 3-guild
effort >=30 and common direct floral traits yield 106 islands (70 northern
midlatitude, 36 tropical), 39 spatial blocks. Supply source 1000 km. For every
guild, exact record-rarefied expected source richness S, island richness I,
and shared richness J = sum_s P_s(source) P_s(island). Source share = S/sum S,
retained contribution = J/sum S = source share x conditional retention
(J/S). When S=0, contribution is 0, rate undefined; no imputed absence.
Source availability and expected shared richness are proxies based on
iNaturalist, not true occupancy, dispersal, plant dependency or pollination
effectiveness. Cross-region observation bias and species pool differences may remain.

Plant endpoints = direct-only unambiguous shallow/open vs intermediate/deep,
radial vs bilateral, plain vs other primary colours. Within-clade centered
species-composition residuals (WP path depth 20, sensitivity 10/40);
non-documented-introduced species, native-only sensitivity. Common island
roster, minimum 3 scored species per endpoint; sensitivity >=10. No raw
plant records or identifiable island-level plant outcomes in repository.
Covariates: area, four climate PCs, joint effort and three trait sample
counts. HC3 spatial block and 1000-km source overlap averaged kernel;
region-specific isolation slope contrast is tropical minus northern (pp per
SD log distance). All models same roster, standardization; M0 baseline,
M1 adds log total source richness and Bombus/bird shares (butterfly reference);
M2 adds all three retained contributions; M3 adds isolation by source share
interactions. Direct paired change in M0 regional contrast with robust
cross-model covariance; joint Wald tests for each newly added block, and
leave-spatial-block-out RMSE descriptive (source overlap may remain across
blocks). All coefficients and sensitivity results retained; p values nominal,
exploratory. Not causal mediation.

Primary M0–M2 regional slope contrast shallow 0.718 -> 0.128 pp
(change p=.437); radial -0.100 -> 0.068 (p=.354); plain -0.979 -> -0.361
(p=.430). M0 contrasts individually uncertain. In-sample R2 rises, block-held-out
RMSE does not improve. M3 Bombus source share x isolation on shallow
-1.275 pp (95% CI -2.233,-0.316; nominal p=.010), contrary to predicted
positive moderation, attenuated on alternative clade/effort filters.
No established explanation of regional slope difference. Source composition
and retention vary markedly by region; among 106 common islands, Bombus
source share 9.18% vs 2.37%, contribution 3.63% vs 0.0103%;
conditional expected retention 37.1% (68 islands) vs 5.7% (10 islands).
Direct 177-island screen net loss slope differences Bombus minus butterfly
-0.601 (108 islands; p=.033), Bombus minus nectar-birds -0.648
(48 islands; p=.045), contrary to preferential Bombus richness loss.
Shared-species retention slope contrast for butterfly -0.102
(81 islands; p=.088). These results caution against simply assuming
that mobility implies guild retention across islands. No changes to H1–H3.
