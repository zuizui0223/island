# Article A submission preflight — 2026-12-06 (author only)

This is a technical receipt and decision docket, not submission approval. Preserve the scientific manuscript, SI, source selector and the separation of Article B. No email, access grant, new release or refit is authorized.

## 1. Actual Word files checked

Latest build [47570738757](https://github.com/zuizui0223/island/actions/runs/47570738757), head e99a6982e21e302bb980cf96963a81237c176069, artifact 15953937945. Compared with 5 December run 47473797020 / artifact 15912384061.

| Item | 6 December | 5 December |
|---|---|---|
| Outer ZIP SHA256 | 7854268a3122a135dae61fadb5759dd36c306d60add0fca59f8562fe76c23ba2 | 1f98f36cc8846379f9b512ffe09a0a3ceb0909cdb93e053373513e951dcd09ee |
| Inner ZIP SHA256 | 65e51c1331303e46117be2f6fefbffe748e7c973e209c4b7c60fd020ae307086 | 1d3a3220b0c4fe867c33573b8098ba88a79c2bc348fabd95285c5235e4ba8032 |
| CRC and 51 manifest member hashes/lengths | pass | pass |
| Main + SI Word | 17 + 30 pages in CI render | 17 + 30 pages in CI render |
| Automated page flags | zero | zero |

Actual downloaded archives read locally, not just run metadata. Exact same 52 inner member names including manifest. Only author gate, regenerated DOCX/PDF container bytes and manifest differ. Compared decompressed DOCX entries: main 25/25 and SI 29/29 parts byte-identical, including document XML, media and metadata. All 16 standalone PDF figures, 18 CSVs (17 empirical, one provenance), main and SI Markdown byte-identical. Main has six inline figures, SI ten and 19 tables. Both DOCX core creator/last-modified-by fields Anonymous; no external relationship targets, revision/comment markers, embedded VBA or object parts. The stock empty bibliography custom XML part is present, not author information. Targeted scan of XML and relationships found no known account/name/affiliation tokens, email, local working path or owner deposit identifier. This is a limited static check, not full human proof or guarantee of anonymity through cited datasets, figures, external links or reviewer route. No new visual review performed locally; CI page audit retained. The author review gate linked the Marshall note but the archive lacked that file. Fix the package generator to copy the Marshall, tropical mechanism and this preflight note only into AUTHOR_ONLY; assert exact copies and linked names. Do not change publication-facing files or the scientific analysis.

## 2. Journal requirements (official pages checked 2026-12-06)

- https://royalsociety.org/journals/authors/author-guidelines/ : Word at initial submission for Proceedings B; 200-word abstract limit; omit identifying author names/affiliations from the blinded title page. Current build: 4,704 main-body words, 185 abstract, 34 references, 6 main figures. Journal-specific length calculation and final human proof remain open.
- https://royalsociety.org/journals/ethics-policies/data-sharing-mining/ : provide sufficient accessible inputs and code for review at submission and public reuse at publication, or obtain prior editorial agreement for restrictions. File/column descriptions, units and reproducible code/environment needed. Author-request-only access is not sufficient. Aggregate output verification is not full refitting.
- Existing AI policy and author verification gate remains unchanged. Authors must verify and take responsibility for the actual analysis, reasoning, prose, data, rights and disclosure. Do not manufacture authorship, verification or declaration.

## 3. Submission-critical blocker: lawful input access

The current manuscript's availability statement correctly distinguishes 222,688 frozen resolved trait-axis cells from the redistributable derivative (46,274; 20.78%). Only 1,382/48,497 reproductive-assurance cells (2.85%) are in that derivative. There are 176,413 rights-review cells and one semantic-review cell. No blanket legal restriction or permission is asserted for the pending cells. The derivative cannot silently replace the full input.

Article A's current package contains 17 empirical aggregate CSVs / 505 rows, six main and ten supplementary figure PDFs, and a separate 103-DOI acquisition roster. The root DATA_ACCESS_GATE.md mentions 22 historical parent aggregate tables: that is not the current Article A inventory. Some exact historical WCVP replay inputs remain missing. Do not claim complete reproduction from the current package. Original frozen inputs, source-specific lineage and permissions, permanent code/results versions, input/column definitions and lawful anonymous review access are unresolved.

Existing [core rights scope](https://github.com/zuizui0223/island/blob/e99a6982e21e302bb980cf96963a81237c176069/research/chapter1_fd_integration_20261125/rights_review/CORE_RIGHTS_SCOPE.md) prioritizes BiolFlor/FloraWeb and Pladias for exact H1 reproductive evidence; 10,654/12,401 informative H1 Direct records match species/trait/state to the v1 ledger (not exact lineage), of which 1,278 are in authorized axis cells and 9,376 in review-required axis cells. BiolFlor/FloraWeb and Pladias have 3,869 and 1,102 exact-state source overlaps respectively, overlapping categories and not independent releases. Europe PMC latest PR373 at f2064c4: 368 IDs processed, 46 explicit permissive article licences, 44 frozen cells with required statements verified, **zero newly authorized cells**. No blind retry or automatic permission promotion. A prior private source-scope inventory exists according to the core review; access and attachment approval are not reverified here.

| Owner/action | Concrete evidence to prepare | State |
|---|---|---|
| Corresponding author: editorial enquiry | Article A-specific counts below; ask about source permissions, acceptable review route and missing WCVP input. | Draft unsent; author approval required |
| BiolFlor/FloraWeb and Pladias | Confirm acquisition version, precise source subset, provider and upstream terms; review existing targeted drafts privately. | No permission verified |
| Article-specific Europe PMC and other providers | Recover exact licence scope/attribution/compatibility with original cell provenance; assess permission or separate reconstruction route. | Not cleared; PR373 closed retrieval stage |
| Data/code custodian | Produce a source-specific access matrix, file/column dictionary, frozen environment and input/output map; test authorized reviewer access without identity leak; resolve unavailable historical WCVP inputs or obtain editorial agreement. | Open; no grant or release |
| Authors | Actual Word proof, funding/authorship/conflicts/credits, related-paper allocation and substantive AI-use/human review declarations. | Open |

## 4. Corrected author-only editorial inquiry — UNSENT

Subject: Pre-submission guidance on third-party trait-data access and reproducibility

Dear Proceedings B Editorial Office,

We are preparing a research article on reproductive and floral trait associations with continental isolation across 4,379 recorded island floras. Before submission, we would appreciate advice on the appropriate data-access arrangement for a source-attributed trait compilation.

The analysis uses a frozen database of 222,688 resolved species-by-trait-axis cells. A derivative currently authorized for redistribution contains 46,274 cells; 176,413 await source-specific rights assessment, and one requires semantic review. The derivative contains 1,382 of the 48,497 reproductive-assurance cells, so it cannot replace the full analysis input.

The article-specific working package contains 17 aggregate result tables (505 rows), figure-source information and an occurrence-data citation roster. These document selected reported results but are not sufficient by themselves to refit the models. We retain versioned analytical code and provenance and are assessing exact source permissions and reconstruction routes. Some exact historical inputs for a regional-native sensitivity are currently unavailable.

For records whose terms limit redistribution, would the journal consider source-specific permissions and citations, lawful access through the data providers or an approved restricted reviewer-access arrangement, together with accessible code, processed outputs and explicit reconstruction instructions? What evidence and additional material would you require before submission, including the treatment of the unavailable historical input? We would also document substantive AI assistance and actual author verification in accordance with the current policy.

Thank you for your guidance.

[Corresponding author, affiliation, actual approvals and contact details to be supplied by the authors.]

**Do not send without approval.** No attachments are authorized. Do not upload this AUTHOR_ONLY note or private provider-scope records to the anonymous review files. The manuscript's pending access wording remains unchanged until a lawful, tested route and editorial agreement exist. The earlier Marshall post-hoc result remains an internal review decision only.
