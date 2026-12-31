# Does a shorter tube improve pollen receipt?

Exploratory reanalysis of one South African species, Tritoniopsis revoluta. The data support visitor-specific responses. They do not establish a pathway from reduced mismatch to better pollen receipt and then to lower pollen limitation.

## Single visits

[Newman et al.](https://doi.org/10.1086/738374) provide [Dryad data](https://doi.org/10.5061/dryad.nk98sf81g) with increased floral variation. Barrydale contributed 54 visits and Swartberg 99. Taxon × site fixed intercepts compare flowers visited by the same taxon within each locality. This holds site-level guild diversity constant but cannot estimate its effect or control unobserved flower-level visitor history. Pollen receipt measures grains deposited per visit, not pollen quality or fertilization.

We matched 125 visits to 37 independent mouthpart measurements by locality and taxon label. These are group means, not the visiting individuals. Lasioglossum lacked measurements (28 visits). Per 10 mm shorter tube the fitted absolute gap fell by 4.87 mm and the positive tube-minus-mouth shortfall by 7.44 mm on average. These descriptive differences are mechanically coupled to length. All 46 measured-group Amegilla visits had tubes longer than mean reach. Only flies contributed observations on both sides of the threshold. Nectar height was unavailable.

- Absolute gap per 10 mm predicted little change in log(1 + grains), +0.022 [−0.153, 0.198], P=.800. On the raw scale the slope was −0.28 [−5.51, 4.95].
- Joint positive-part slopes for tube longer than mouth and mouth longer than tube were +0.208 and −1.037 respectively on the log scale. The latter is identified by flies. Signed gap and tube length are collinear within strata. The hinge cannot distinguish a matching mechanism from nonlinear length effects.
- Per 10 mm longer tube, log slopes were +0.553 in long-proboscid flies and +0.128 in short-proboscid insects (bees). The interaction was +0.425 [0.194, 0.656], P=.000384. Raw slope difference was +14.27 grains [7.02, 21.51]. Restricting to the shared length range of the two guilds within each site gave +0.432 (144 visits). Removing the observation excluded by the source R60 file gave +0.428. Site interactions were +0.686 and +0.307 respectively (second interval includes zero).

Visit-level OLS with HC3 and t intervals assumes independent visits. Repeated insects or plants cannot be identified. All P values are nominal. Two localities cannot support population-level generalization.

## Seed production in another population

[Ros et al. 2011, Fig. 4A](https://doi.org/10.1111/j.1095-8312.2011.01705.x) reported a morph × treatment interaction (Wald chi-square 4.957, P=.03) at Gysmanshoek. GloPL codes both records as Bagout, excluded from the prior Sup panel. Natural means were 10.81 vs 4.21 seeds for short vs long morphs, hand-cross means 17.30 vs 15.95. Recomputed ln(hand/natural) short minus long was −0.862 [−2.030, 0.305], P=.148 using independent-arm delta variance from published summary statistics. This is a separate approximation on the ratio scale. It does not reproduce the original model or recover pairing. Neither morph can be assigned the single-visit outcomes of the other populations. No mediation or island effect can be estimated.

## Replay

Use GloPL.csv from BRIDGE.md. Run python reach.py with NumPy, pandas and SciPy, then python check_reach.py. The script reads public Dryad preview tables for version 382955 (p05 Barrydale, p08 morphology, p09 Swartberg, p10 R60), checking row counts. Delete those cache files for a fresh fetch. Panel suffix 09 denotes full data and 10 denotes R60. All slopes are per 10 mm increase. Results, groups and seed CSVs contain aggregate outputs only. CI validates summaries without downloading source files.
