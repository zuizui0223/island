"""Presentation-only changes for the comprehensive GEB author-review package."""
from docx import Document

# The two heatmaps use distance_q in render_chapter1_supplement_figures.py.
HEATMAP_KEY = (
    "One, two and three asterisks denote Benjamini–Hochberg q < 0.05, q < 0.01 "
    "and q < 0.001, respectively. Adjustment is within each regional model."
)

def present_legends(legends):
    legends = legends.copy()
    source_path = "The source figure is results/h1_final_traitwise_t_20261004/traitwise_H1.pdf."
    if legends["4"].count(source_path) != 1:
        raise ValueError("Expected the archival Figure 4 source note exactly once.")
    legends["4"] = legends["4"].replace(source_path, "Full estimates are in Supplementary Table S2.")
    legends["S3"] = (
        "## Supplementary Figure S3 | Selfing-adjusted flower colour\n"
        "Cells show the isolation coefficient for each reported colour state in the All-evidence "
        "analysis, conditional on the reproductive-assurance score. Positive coefficients "
        "indicate increasing prevalence with isolation. " + HEATMAP_KEY
    )
    legends["S4"] = (
        "## Supplementary Figure S4 | Floral architecture within colour classes\n"
        "Cells show selfing-adjusted isolation coefficients for each architecture state within "
        "a colour class in the All-evidence analysis. The 14 eligible combinations are ordered "
        "by the smallest regional q, then by the largest absolute coefficient in a tie. The "
        "plot allows up to 24 combinations. " + HEATMAP_KEY
    )
    return legends

def restart_si_lists(path):
    """Give each group of consecutive numbered paragraphs its own Word numbering instance."""
    doc = Document(path)
    numbering = doc.part.numbering_part.element
    style = doc.styles["List Number"]
    default_num_id = style.element.pPr.numPr.numId.val
    abstract_num_id = numbering.num_having_numId(default_num_id).abstractNumId.val
    list_num = None
    for p in doc.paragraphs:
        if p.style.style_id != style.style_id:
            list_num = None
            continue
        if list_num is None:
            list_num = numbering.add_num(abstract_num_id)
            list_num.add_lvlOverride(ilvl=0).add_startOverride(1)
        p._p.get_or_add_pPr().get_or_add_numPr().get_or_add_numId().val = list_num.numId
    doc.save(path)
