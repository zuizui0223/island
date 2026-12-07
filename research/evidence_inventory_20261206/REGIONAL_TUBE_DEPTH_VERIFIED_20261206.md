# Regional tube-depth audit — verified artifact readback, 6 December 2026

[Run 46809694741](https://github.com/zuizui0223/island/actions/runs/46809694741) completed SUCCESS at 7bb588e6672193ca9cddaa2ef8b68c813f0f0032; [artifact 15569424348](https://github.com/zuizui0223/island/actions/runs/46809694741/artifacts/15569424348), downloaded actual ZIP SHA256 fb047ca5907d8fd7f135663c37d316302d6cf496401776e873ef46f836b44326, CRC passed. receipt.json SHA256 d25ceed62fd0af823fa1295d7b38fef14f05a6573229d8bafd3642a9bb0f370f. This corrects the stale pending state of PR378. Exact frozen broad inputs verified by original runner, exact original CRLF config reconstructed. Original WCVP mapping/range inputs unavailable.

All original aggregate tables and checksums (not raw source inputs):
| Member | Rows | SHA256 |
|---|---:|---|
| frozen_tube_audit.csv |16|41ebc31f515d8ed49366f546ece911df96b47dfcd077daf0aa9a72950e246cbc|
| binary.csv |8|8f0477dd423987837e29f428cd5ffc9abe5cc245828d081e32eb778708e6ba8c|
| delete_block.csv |171|b9746f35a81088b8ce66c185d5d0c0552483006ca38da822ed9bd447e0ff9918|
| three_category.csv |24|3eff16e9d7be7816f1878198c2dd664efcc30c9a9933bd0ec2c7d020b5bb8f4c|
| taxonomy.csv |32|e8ec000294d098c1b7c6b333dd534edf283b93f332d3d4433c72ca5b7bcd33f1|
| common_support.csv |8|b351f02aed3a88d4c1338c8c950140b7a64a3d9c8e0d6494ad3ce1cf0abff8d5|
| origin_common_islands.csv |8|4d46cc7b5f6b530ed9b0fad98799ec06d55f42924d576bcbd564dcb301c9deab|

**Three-category broad result** (separate one-vs-rest logit beta-binomial coefficients per one SD log distance, common classified denominator within each cohort, Holm6 within scope). Full pointwise CI/p and failed native slots in original artifact. Rounded from actual output.
| Evidence | Region | Islands | Shallow / open (beta, Holm p) | Intermediate | Deep |
|---|---|---:|---|---|---|
| All | north-high |240|-.068509, .301464|+.124112, .290139|-.385370, .197124|
| All | southern extra |213|-.145058, .007160|+.069400, .065223|+.163814, .014159|
| Direct | north-high |233|-.037201, .643523|+.098136, .643523|-.374801, .305723|
| Direct | southern extra |203|-.098199, .162521|+.026941, .643523|+.145557, .205645|

Southern All shallow/open and deep both supported after Holm6, deep pointwise CI [.060254,.267373]. North-high three-category shallow/open does not reproduce binary positive sign; intermediate and deep not adjusted-supported. Direct southern directions match All but both fail Holm. Not evidence of a robust hemispheric interaction. No central latitude common support (all eight common-support slots zero islands). Literal-native support 2 north and 26/27 south; all native fits unsupported. WCVP cannot be rerun from missing exact inputs.

**Leave-block binary sensitivity:** 165 fits among 171 planned rows; all estimable north-high deletion signs positive and south negative. Broad All north 47/49 fit, raw-unit range [.125501,.299617], 42 nominal p<.05; south 36/36 fit, [-.085433,-.063711], 36 nominal p<.05. Direct north 46/46 fit, [.116612,.292103], 4 nominal; Direct south 36/36 fit, [-.072819,-.045958], 24 nominal. These are influence diagnostics, not independent confirmations. North-high broad All binary 78.7% maximum cluster variance share, 1.59 effective variance-contributing blocks. The all-scope H1 binary signs are not equivalent to the common three-category outcome.

**Taxonomy diagnostic:** same-carrier beta-binomial gate northern All/Direct p=.082230/.093634. Equal-island observed slopes north +.045386/+.046186, p=.002383/.002480; south -.020259/+.016489, p=.537515/.662034. North family component +.026802 (Holm .053109), Direct +.018013 (Holm .179740); all family/genus/residual components fail the recorded Holm6 family. No independent lineage mechanism. The southern All beta-binomial signal need not appear in an equal-island linear decomposition. No causal pollinator interpretation, no new fits or manuscript promotion.

Source audit design: https://github.com/zuizui0223/island/blob/f04e41124778e3362f5106881a415b5503a66412/docs/chapter1_tube_depth_regional_audit_20261202.md . Keep coarse deleted-block labels in original aggregate artifact, not newly publish them here. Aggregate file retention applies.
