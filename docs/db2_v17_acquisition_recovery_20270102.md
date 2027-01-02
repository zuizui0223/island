# V17 acquisition recovery, 2027-01-02 JST

Both original extraction steps succeeded; artifact encryption failed because the configured public material is an X509 certificate, not a raw public key. Local round-trip tested with the owner-held private key; no private key is stored in Git.

First-run logs:
- flora: 345255 files, 99699 roster files, 87214 valid treatments, 2567 candidate rows; candidate species by trait: floral form 1612, tube depth 415, self-incompatibility 148, autonomous selfing 2.
- article: 820 requests, 814 XML retrieved, 390 articles with hits, 20 tables, 879 paragraphs, 212 matched table rows, 557 candidate species.
- These numbers are source candidates, not confirmed new DB entries. Original encrypted outputs were unavailable because upload was skipped.

Recovery runs: 53222496104 (flora), 53222496108 (articles), 53222712902 (multilingual). Separate aggregate receipts are saved before encrypted candidate upload; certificate is preflighted before acquisition.

Owner-side review script classifies missing/duplicate/conflict/ambiguous candidate keys against V16 and does not modify existing trait states. Unverified OCR and dimensions remain pending.
