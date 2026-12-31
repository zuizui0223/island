# Scientific workflow design precedents (author-side notes)
- Proceedings B, *Text-mined fossil biodiversity dynamics using machine learning*, doi:10.1098/rspb.2019.0022, Fig. 1: inputs, annotation/classifier steps and an output table. Here: source-specific routes, validation and claim schema.
- Proceedings B, doi:10.1098/rspb.2024.0790, Fig. 1: computational workflow with an explicitly labelled data matrix. Here: named record units and analysis-specific joins.
- Proceedings B, doi:10.1098/rspb.2018.1167, Fig. 1: model inputs and comparisons separated. Here: four hypothesis-specific response blocks.
- *Towards global data products of Essential Biodiversity Variables on species traits*, doi:10.1038/s41559-018-0667-3, Fig. 3: source integration and harmonisation.
- *FloraTraiter*, doi:10.1002/aps3.11563: descriptive text to standard trait matrices.
- *A workflow to create trait databases from collections of textual taxonomic descriptions*, doi:10.1016/j.ecoinf.2023.102312: standardised source text, extraction and taxonomic inference.
- *Using large language models to extract plant functional traits from unstructured text*, doi:10.1002/aps3.70011: NLP/LLM pipeline and evaluation for categorical and numeric traits.
- *trAIt*, PMC13320842: literature retrieval, synthesis and species-by-trait output.
The diagrams are original and use the repository's recorded processes, not copies of published figure layouts. No new validation result is claimed.
Repository evidence: docs/v2_llm_evidence_extraction.md; config/v2_llm_evidence_prompt.txt; docs/CHAPTER1_DATABASE_RELEASE.md; docs/chapter1_database_v1_validated_low_provenance.md. The v2 extraction protocol describes an available source-backed lane; the fraction of the frozen ledger originating specifically from LLM extraction is not established.
