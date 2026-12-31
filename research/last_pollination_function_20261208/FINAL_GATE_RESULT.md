# Final independent functional-source gate

Status: **both candidate contrasts stopped at support/pre-outcome provenance gates**. No biological outcome was parsed or fitted; the Article A/B results and selector remain untouched.

## Page
The fixed within-context, non-Apis bee comparison has at most 37 plant strings/16 study keys (40 contexts), or 31/12 (34 contexts) for noncrop plants. This fails the 50-plant/30-study gate before conspecific pollen-deposition, trait and provenance restrictions. No taxon-pair effect inferred.

## Rodger
The exact CC BY 4.0 source has 1,528 rows (GloPL 737, Konstanz 589, Stellenbosch 202). After exclusion of GloPL-labelled records and every study key appearing in the GloPL subset of this deposit, exact species-Direct H/M SC and autonomy matches comprise 116 taxa/77 study keys: 97 autonomous/delayed and 19 absent. Study-key counts are not DOI-adjudicated publication counts, and this exclusion alone is not independence from GloPL's full source bibliography.

Restored the original progressive and source-scale archives in a private local session with exact SHA256/CRC checks. The 232 original provenance trait rows match one-to-one; 222 normalized values agree literally with the progressive ledger (10 differ, including multistate coding; no assumption of data error or justified equivalence). In 57 taxa the autonomy source lineage explicitly contains Rodger; two taxa have GloPL source labels. These are source-dependence flags, not a proven same-experiment identity for every record. Remove them conservatively from the independent validation. Remaining upper bound 57 taxa/45 study keys, of which 44 autonomous/delayed and 13 absent. Requiring literal normalized-value agreement as an additional conservative screen gives 52/41, of which 40 autonomous/delayed and 12 absent. Either screen fails the fixed minimum of 15 plants in each stratum. Only one genus remains with both states. Other retained records have not been shown to be source-independent.

The original archive expired on Actions; the execution-location change used the existing owner-only preservation backup rather than substituting a new trait version. No protected row data or protected join keys were published. The public metadata key artifact (run 47969684753, artifact 16127103937; SHA256 1ba52cbace5b5a62c4685c0e266ce36fa404ddfeaacf18a20250574af499a9f4) contains opaque keys from licensed public metadata only, not reproductive outcomes.

## Decision
No rescue by changing the outcome, strata, minimum sample, or evidence grade after seeing support. This is a conservative preflight decision, not evidence against either mechanism. Do not promote a new Article A claim; retain original H1-H4 and the negative/unsupported mechanism evidence. A new independent candidate would need verified non-overlapping trait provenance and adequate support before fitting.

Replay: `python scripts/last_pollination_function_private_provenance_gate.py --keys <public-key-zip> --ledger <private-exact-direct-ledger.csv.gz> --source <private-original-source-zip> --out <private-aggregate.json>`. Only aggregate counts can be exported. The committed replay script implements the local census procedure; the numerical receipt is from the executed private inline census, not a new CI biological fit.
