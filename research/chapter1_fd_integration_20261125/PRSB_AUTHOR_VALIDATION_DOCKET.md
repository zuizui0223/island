# PRSB author-side validation docket

Status: preparation only. No author sign-off, editorial acceptance, or change to the frozen scientific selector.

## Actual source-linked evidence

| Workstream | Inspected record or immutable receipt | What has been checked | What the authors must establish |
|---|---|---|---|
| Trait extraction | prompts/trait_evidence_extraction_v2.md, Git blob cb8b8d2e50bd1b629fd02ffebc95b059897cc8fb | The prompt instructs a research assistant to produce evidence-linked candidates, distinguish direct evidence from hierarchical inference, and mark every candidate as needing human review. It forbids inferring autonomous selfing from compatibility alone. | Actual tools/model versions, dates, candidate-to-accepted-row decisions, independent evidence checks, and any missing historical records. The prompt alone does not show that human review was completed. |
| Scientific decisions | config/chapter1_submission_current.json, Git blob 8d284752eddcc01dfa2a979797d08388f98bef82; docs/REPLAY_H1_FINAL_TRAITWISE_T_20261004.md | The frozen selector records the corrected geography, seven separate traitwise analyses and inferential boundaries. The historical selection is retrospective; no new fit was performed during editorial conversion. | Authors confirm scientific rationale, assumptions, exclusions, code and interpretations, and document independent validation. |
| Recent analysis and writing support | PRs 365–370 and 372; original and corrected author-editing receipts | AI-assisted design, code, result synthesis, manuscript revision, citation formatting and file checks are substantive, not merely proofreading. The preserved figures and aggregate tables match the verified preceding package. | Author-led substantive manuscript revision, verification of individual references and scientific conclusions, tool/version and scope documentation. Do not claim author verification based on automated checks. |
| Data rights | rights_review/CORE_RIGHTS_SCOPE_RESULT.json (0d192d6443d6933c13e9e7e9ec526c136ed22636); rights_review/EUROPE_PMC_METADATA_VERIFIED.json (5010bbfa5123009d44cd7e88b3ce635a9419d2fe) | Exact-state matching links 10,654/12,401 H1 core trait rows to the v1 rights proxy; 1,278 matched records are in authorized cells. BiolFlor, Pladias and Europe PMC are the first three conditional priorities (923, 1,399, 1,016 additional matched records in sequence). This is not clearance for the actual H1 lineages. | Scope-specific permission, source version, attribution, lawful sharing terms, and reconciliation of unmatched records. |
| Article-level licences | Original run 45755161777; recovery run 46444702281; PR373 | Previous article-statement job ended at the 25-minute runner limit, reporting 60/86 processed, and produced no receipts. Recovery retains the same scientific/source and privacy gates and extends the timeout. | Review completed receipt and original evidence version/third-party-material scope before any rights change. No new cell authorized. |

## Immediate author decisions

- Review the corrected PRSB working package from run 46442864480, artifact 15390042463. Preserve the immutable original.
- Approve or revise the existing unsent BiolFlor/FloraWeb and Pladias correspondence (rights_review/TARGETED_PERMISSION_REQUESTS_UNSENT.md); confirm exact acquisition versions, corresponding author, and attachment policy before sending. No private scope tables attached automatically.
- Approve or revise the existing PRSB editorial data-access inquiry (submission/prsb_current/DATA_ACCESS_GATE.md). It is not sent.
- Complete the actual AI-use record and human validation before finalizing a declaration under the current Royal Society rules. Record missing historical evidence explicitly. Do not substitute this docket or automated audit for human authorship, validation, or compliance.
