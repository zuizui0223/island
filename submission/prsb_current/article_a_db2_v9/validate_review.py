"""Fail on package structure or frozen result drift; not a scientific validation."""
import re, hashlib, json, subprocess
from pathlib import Path
from docx import Document
p=Path(__file__).resolve().parent
m=(p/'MANUSCRIPT.md').read_text()
si=(p/'SUPPLEMENTARY_INFORMATION.md').read_text()
abstract=m.split('## Abstract\n\n')[1].split('\n\nKeywords:')[0]
keywords=m.split('Keywords: ')[1].split('\n')[0].split(';')
body,refs=m.split('## References\n')
numbers=list(map(int,re.findall(r'(?m)^(\d+)\. ',refs)))
cited=[]
for block in re.findall(r'\[([\d, ]+)\]',body):
    for n in map(int,block.split(',')):
        if n not in cited: cited.append(n)
assert numbers==list(range(1,len(numbers)+1))
assert cited==numbers, (cited,numbers)
assert len(abstract.split())<=200 and 3<=len(keywords)<=10
assert not re.search(r'\[\d+\]|\b(?:SC|SI|LLM|GBIF|GloPL)\b',abstract)
assert list(map(int,re.findall(r'(?m)^\*\*Figure (\d+)\.',m)))==list(range(1,7))
assert set(map(int,re.findall(r'(?i)\bfigure (\d+)\b',body)))==set(range(1,7))
assert list(map(int,re.findall(r'(?m)^### Table S(\d+)\.',si)))==list(range(1,9))
assert set(map(int,re.findall(r'(?i)\bS(\d+)\b',body)))==set(range(1,9))
for line in (p/'frozen_results.sha256').read_text().splitlines():
    digest,name=line.split()
    assert hashlib.sha256((p/name).read_bytes()).hexdigest()==digest, name
d=Document(p/'REVIEWER_FILES/01_Manuscript.docx')
s=Document(p/'REVIEWER_FILES/02_Supplementary_information.docx')
assert len(d.inline_shapes)==6 and len(s.tables)==8 and len(s.inline_shapes)==2
assert list(map(int,re.findall(r'(?m)^### Figure S(\d+)\.',si)))==[1,2]
assert not d.core_properties.author and not s.core_properties.author
def pages(path):
    return int(re.search(r'(?m)^Pages:\s+(\d+)',subprocess.check_output(['pdfinfo',str(path)],text=True))[1])
receipt={'abstract_words':len(abstract.split()),'manuscript_words_whitespace':len(m.split()),'keywords':len(keywords),'references':len(numbers),'figures':len(d.inline_shapes),'supplementary_tables':len(s.tables),'supplementary_figures':len(s.inline_shapes),'main_pdf_pages':pages(p/'REVIEWER_FILES/01_Manuscript.pdf'),'si_pdf_pages':pages(p/'REVIEWER_FILES/02_Supplementary_information.pdf'),'frozen_results_sha256':'pass','citation_order':'pass','author_metadata_blank':'pass','scope':'structural and frozen-result checks only'}
(p/'REVIEW_VALIDATION.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
