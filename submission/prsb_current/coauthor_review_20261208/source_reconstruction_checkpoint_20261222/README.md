# Article A upstream reconstruction checkpoint (2026-12-22)

Scientific freeze unchanged. Upstream receipt-only workflows, no private source-to-species mapping uploaded. The original dataset contains 222,688 resolved axis cells; BHL, eFloras-related lineages and Wang-related labels intersect 84,933 (38.1%; overlapping, not reconstructable-cell counts). Their respective counts are 46,238, 41,768, and 26,690. Counts use BHL literal page prefix; eFloras lineage substring or Flora of China/North America source-group labels; Wang source group substring or dataset DOI.

## Confirmed runtime results
- Run 50996551999: BHL bibliography recovered 18,581/18,581 page IDs, joined to 1,401 items, 660 titles. Provider-labelled page rights split: 13,053 PD/not-in-copyright, 3,229 CC licence recorded without PD status, 2,299 other/undetermined. No legal clearance asserted.
- Run 51007506717: all 512 prospectively sampled PD-labelled pages had OCR retrieved. Strict direct-name/colour extraction produced 20 lexical candidates, none matching 629 frozen direct page/species/colour keys. All four GBIF shards matched 103/103 original archives (15,259,474,147 bytes), including the 11,360,827,752-byte archive; island-flora join itself not yet replayed. PMC replay remained running at checkpoint.
- Run 51008206967: on the same 512 pages, explicit flower-colour signals occurred on 453 pages. Offline comparison of 629 frozen page/species/colour keys: exact name 247; exact/abbreviated name 381; any page flower-colour phrase 584; page flower-colour state overlap 577; name plus page colour overlap 349; near-name colour overlap 225. These are diagnostic co-occurrences, not certified species-level attribution. Multiple source lineages can contribute to a resolved multistate value.
- Run 51008345917: both WFO-provided eFloras archives returned HTTP 403 after correcting an incomplete manifest transfer and verifying all 7,164 IDs. Record unauthenticated access failure, do not bypass access restrictions or claim historical version match.
- Original Europe PMC run 50997142685 returned HTTP 500; PMC official cloud route running.

## Reproducibility gates
1. Source bytes and historical version (archive hash where original hash exists).
2. Taxonomic treatment/species identification.
3. Source-linked trait coding and disambiguation, independent of the frozen outcome.
4. Original resolution, quality decisions and taxonomic normalization.
5. Complete original model input comparison and unchanged H1–H4 refit.

Only source acquisition and limited diagnostic stages are confirmed. Keep original claims and data availability limitations until full replay passes. No new data deposit or redistribution rights decision.
