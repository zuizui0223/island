from docx import Document
from pathlib import Path
p=Path('REVIEWER_FILES/02_Supplementary_information.docx')
d=Document(p);ps=d.paragraphs
start=next(i for i,x in enumerate(ps) if x.text=='Appendix S18. Supplementary figures')
first=next(i for i,x in enumerate(ps) if x.text.startswith('Supplementary Figure S1 |'))
third=next(i for i,x in enumerate(ps) if x.text.startswith('Supplementary Figure S3 |'))
# Put heading and first figure on the same page; combine two compact figures.
assert ps[first-1]._p.xpath('.//w:br[@w:type="page"]')
assert ps[third-1]._p.xpath('.//w:br[@w:type="page"]')
ps[start]._p.addprevious(ps[first-1]._p)
ps[third-1]._p.getparent().remove(ps[third-1]._p)
d.save(p)
