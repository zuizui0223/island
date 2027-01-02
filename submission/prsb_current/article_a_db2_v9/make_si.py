import json,pathlib
P=pathlib.Path(__file__).parent;R=P/'results'
h1=json.load(open(R/'h1_full.json'));h2=json.load(open(R/'h2_full.json'));h3=json.load(open(R/'h3_full.json'));h4=json.load(open(R/'h4_full.json'));pair=json.load(open(R/'paired_v9.json'));con=json.load(open(R/'regional_contrasts_v9.json'));white=json.load(open(R/'white_colour_v9.json'))
def f(x):return '—' if x is None else f'{x:.4g}'
def tbl(head,rows):return '| '+' | '.join(head)+' |\n| '+' | '.join(['---']*len(head))+' |\n'+'\n'.join('| '+' | '.join(map(str,row))+' |' for row in rows)+'\n\n'
reg={'northern_midlatitude':'N mid','northern_high_latitude':'N high','tropical':'Tropical','southern_extratropical':'S extra'}
sc={'v9_partial_all':'All','v9_partial_direct':'Direct + source'}
s='''# Supplementary information

Reproductive assurance increases with island isolation while floral architecture diverges across regions

## S1. Sampling, source material and frozen input

The 4,379-flora union is a fixed subset of the 4,505 recorded floras; 1,037,175 unique island–species pairs are retained. The original geography comprises 8,264 units. The recovered owner V9 checkpoint (1 January 2027) contains the complete versioned All and Direct + source state tables, candidate ledger and reviewed evidence. Exact original occurrence, geography and roster hashes were verified by the replay. All contains 326,805 atomic rows and Direct + source 180,662; 231,879 of 318,885 target species-axes were resolved in the original V9 receipt. Of 326,805 All atomic rows, 2,532 signatures fail the allowed-state ontology; Direct + source has none. The frozen analysis is reproduced without silently modifying those rows. Focal classifiers exclude unrecognised values. The original prospective evidence grades and any rights restrictions are retained and no new permission is inferred.

GSHHG level-1 polygons exclude continental land and one continental split component. The 103 coordinate-preserving GBIF block downloads used 2-km query buffers with no year cutoff; final assignment used original polygons. The initial roster contains 1,039,757 distinct pairs and 115,328 names. Species-specific High and Medium evidence constitutes historical Direct; genus-by-trait inference supplies Low without family or global fallback. Reviewed source additions retain original states where disagreement remains unresolved. Recorded floras include native, introduced and unresolved-origin records.

The source-augmented V9 is an author-selected, retrospectively chosen checkpoint after several DB2 versions were examined. V10–V24 are retained in the legacy archive, with mixed and null findings. Later expansions changed some estimates, including attenuation of the northern bee-depth association. These are not independent samples or confirmatory replications, and V9 is not claimed to be the only admissible database. The prior mixed-version comparison is retained in the versioned analysis archive. The historical Actions replay of 57 focal aggregate inputs agreed with its local parent at tolerance 10⁻⁶; the full original V9 input tables were recovered and the local 56 H1, 16 H2, 12 H3b and 12 bee models rerun, plus the unchanged H3a gradient. H1 point estimates differed by at most 2.08 × 10⁻⁶; H2, H3b and H4 coefficients matched to floating-point precision. The new paired-depth comparison uses V9 source states, not later versions.

## S2. Reproductive assurance and individual floral traits

SC is compatibility, mating system is realised predominantly or obligately selfing versus outcrossing, and autonomous/delayed selfing is visitor-independent capacity versus absent. Binary trait definitions and denominators follow the frozen original configuration; intermediate depth and unclassifiable trait states are not in the shallow/open-versus-deep denominator. Seven traits × four regions per evidence scope are reproduced. Geographic strata are absolute latitude <23.4366° (tropics), 23.4366–66.5634° N (upper bound excluded), ≥66.5634° N, and ≤−23.4366° (southern extratropics). Models include log area and four climate PCs; all predictors are standardised within fit, minimum 50 islands, finite-cluster t inference. Supplementary figure S1 presents binned observations and predicted curves for selfing mating system and autonomous selfing.  Individual tests are nominal two-sided with cluster-t intervals; dependence among traits and geographic blocks is not equivalent to 28 independent trials. The All and Direct + source scopes share records.

### Table S1. Complete V9 traitwise estimates

'''
s+=tbl(['Scope','Region','Outcome','Islands','β','95% CI','p'],[[sc[r['scope']],reg[r['context']],r['outcome'].replace('_',' '),r['n_islands'],f(r.get('estimate')),f(r.get('ci_low'))+' to '+f(r.get('ci_high')),f(r.get('p_two_sided'))] for r in h1])
s+='''## S3. Regional accessibility and morphological reassembly

Scores use the fixed three components and at least two informative states; mixed signatures spanning opposite states are excluded. Island scores are equal-species means, models use equal island weights and spatial-block sandwich errors. Supplementary figure S2 shows the full adjusted accessibility curves. Composite accessibility slopes are conditional on measured reproductive assurance, climate and area. Normal-reference p values match the V9 replay. The All northern-midlatitude p value lies near the conventional threshold; a finite-cluster t reference is slightly more conservative. Positive southern composite estimates coexist with an opposite binary-depth response. A difference in the p values of two regional slopes is not evidence that the slopes differ.

### Table S2. Adjusted and unadjusted accessibility

'''
s+=tbl(['Scope','Region','Adjusted','Islands','β','SE','p'],[[sc[r['scope']],reg[r['context']],str(r['conditional']),r['n_islands'],f(r['coefficients']['z_log_distance_to_continent_km']['estimate']),f(r['coefficients']['z_log_distance_to_continent_km']['se']),f(r['coefficients']['z_log_distance_to_continent_km']['p'])] for r in h2])
s+='''### Table S3. Common-unit northern-minus-southern slopes

Original V9 aggregate contrasts; not refitted in this supplement. Regional coefficients and errors are divided by within-cohort distance standard deviations. Holm within four-comparison families.
'''
s+=tbl(['Scope','Endpoint','North','Difference','95% CI','Holm p'],[[r['scope'],r['endpoint'].replace('_',' '),reg[r['north']],f(r['difference']),f(r['ci_low'])+' to '+f(r['ci_high']),f(r['p_holm_four'])] for r in con])
s+='''### Table S4. Within-island depth-conditioned radial symmetry

The tropical Direct + source analysis contains 1,387 paired trait species. Single-state radial or bilateral symmetry, shallow/open or deep tube; ≥5 species per class and ≥10 paired species. Minimum 50 islands and ten blocks; intermediate tube depths excluded. The paired fraction of flora is included in the model alongside log carrier number, geographical and climate covariates. A paired marginal contrast (radial prevalence minus shallow/open prevalence) provides the second endpoint for the eight-slot Holm family. The eight-slot Holm family assigns p = 1 to unestimable slots. Insufficient support is not a biological null. Points in figure 4 are binned observations; adjusted comparisons are whole-flora estimates, not carrier-specific reproduction.
'''
s+=tbl(['Scope','Region','Islands','Deep β','Shallow β','Difference','95% CI','Holm p'],[[r['scope'],reg[r['region']],r.get('n',r.get('difference',{}).get('n')),f(r.get('pdeep',{}).get('beta')),f(r.get('pshallow',{}).get('beta')),f(r.get('difference',{}).get('beta')), ' to '.join(map(f,r.get('difference',{}).get('ci',[]))) or '—',f(r.get('difference',{}).get('holm8'))] for r in pair])
s+='''### Table S5. Tropical paired slopes before/after reproductive adjustment

Each row uses identical islands before and after adjustment; minimum ten informative reproductive species. The 95% intervals and p values are spatial-cluster t references. The three adjustments are overlapping diagnostic fits, not independent replication.
'''
s+=tbl(['Scope','Adjustment','Islands','Before β','After β','After 95% CI','After p'],[[r['scope'],k,r[k]['after']['n'],f(r[k]['before']['beta']),f(r[k]['after']['beta']),' to '.join(map(f,r[k]['after']['ci'])),f(r[k]['after']['p'])] for r in pair if r['region']=='tropical' for k in ['min2','SC','autonomy'] if k in r])
s+='''### Table S6. Regional white-flower composition

The frozen V9 colour states were joined once per species to the original 4,379-island roster. The denominator consists of island–species records with colour signatures made up solely of recognised named states: white, yellow/orange, green/brown inconspicuous, red/pink, and blue/purple. Unresolved or non-specific multicolour signatures are excluded; combinations of recognised states are retained. White-only means the exact single recorded state white, whereas white-containing includes any eligible signature containing white. Both endpoints are proportions of classifiable species within an island and then equally weighted across islands in each original geographic stratum. No covariate adjustment, floral abundance weighting, causal inference or ancestral-state reconstruction is involved. Primary eligibility is at least 10 classifiable species per island. White-only rankings are unchanged with minimum five or twenty species in both scopes; white-containing prevalence is highest in the tropics at each threshold. All thresholds, denominators and original hashes are in results/white_colour_v9.json; the reconstruction script is summarize_v9_white.py. This is not the plain-colour trait used in table S1 and does not indicate pollinator identity. For context, the montane New Zealand survey (main reference 30) recorded visits from multiple insect orders to 75 of 82 well-sampled plant species; flies accounted for approximately 71% of recorded individuals. Colour-dependent visitation in main reference 31 is context-specific. These regional examples do not identify a global fly effect.

'''
s+=tbl(['Scope','Region','Islands','Classifiable pairs','White-only (%)','White-containing (%)'],[[r['scope'],reg[r['region']],r['islands'],r['classifiable_pairs'],f(100*r['white_only_mean']),f(100*r['white_any_mean'])] for r in white['rows'] if r['minimum_species']==10])
s+='''## S4. Experimental pollen limitation

GloPL distance association β = 0.09191, SE = 0.03806, normal-reference p = 0.01575 (1,408 measurement cells; 1,248 sites; 919 publications). Scores are matched by exact normalised accepted names and converted to 0–1. Distinct eligible samples are used for the two trait axes. Publication total weight equals one within each model; effect type and measurement conditions are considered. Supplemental-only and no-zero-constant sensitivities follow the V9 replay.

### Table S7. Score–pollen limitation associations
'''
s+=tbl(['Scope','Score','Subset','Species','Cells','β','SE','p'],[[sc[r['scope']],r['family'],r['analysis'].replace('_',' '),r['n_species'],r['n_cells'],f(r['estimate']),f(r['se']),f(r['two_sided_p'])] for r in h3['h3b']])
s+='''## S5. Native bee richness and flower depth

Published bee polygons were matched to 225 units with mutual overlap ≥0.90. At least ten classifiable species per relevant trait were required; bee models use spatial-block CR1 finite-cluster t inference. Geometry-matched bee richness is an animal-community correlate, not a measure of effective pollen delivery or of the loss of a functional guild. The matched model includes log isolation, area, four climate PCs and the original effort covariate. SC-adjusted models use the same eligible cohort as the common-cohort unadjusted model. In the northern Direct + source analysis, the conditional slope is negative; the corresponding All estimate is weaker and tropical estimates are not clear. In the archived post-V9 comparison, adding structural-absence records weakened the bee-depth slope on a common island cohort; this is material version dependence rather than unnoticed independent replication.

### Table S8. Bee-richness associations with shallow/open prevalence
'''
s+=tbl(['Scope','Region','SC','Common','Islands','β','95% CI','p'],[[sc[r['scope']],reg[r['region']],str(r['sc']),str(r['common']),r['n'],f(r['bee_given_distance']['beta']),f(r['bee_given_distance']['ci_low'])+' to '+f(r['bee_given_distance']['ci_high']),f(r['bee_given_distance']['p'])] for r in h4])
s+='''## S6. Figure data and reproducibility

The source-to-figure pipeline re-joins the V9 owner state tables and fixed roster, with island-level counts and score tables retained in owner custody. Only aggregate values, curves and bins (at least ten observations per bin) are deposited here. Geographic grid counts contain no trait states. Models are displayed at mean standardised covariates or as marginal predictions over the observed covariate distribution, with pointwise intervals on explicit coefficient panels. The main figures do not use the former DB1 point estimates. The original native-compatible and grade-specific specialised sensitivities from DB1 have not been represented as V9 replications; they remain in the historical SI and may be used only with their version disclosed.

The frozen-source and reconstruction manifest, original input references and rendering scripts are provided in the repository. The private owner ledger and island-level trait data are not automatically redistributed; review-access arrangements remain to be verified. 

### Supplementary figures

### Figure S1. Breeding-system response curves

Equal-island binned observations and beta-binomial predictions for selfing mating system and autonomous selfing in All evidence. Self-compatibility curves are in main figure 2.

### Figure S2. Full adjusted accessibility response curves

All conditional nuisance-adjusted bin means and marginal model lines for each region; slopes for both evidence scopes with pointwise normal-reference 95% intervals. Each curve uses its own axis range; use the slope panel for effect-size comparison.

'''
(P/'SUPPLEMENTARY_INFORMATION.md').write_text(s)
