"""Derive source bibliography index from the hash-locked v1 ledger, without species/trait associations."""
import argparse,csv,collections,gzip,hashlib,io,json,re,zipfile
from pathlib import Path
a=argparse.ArgumentParser()
a.add_argument('original_zip',type=Path)
a.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
args=a.parse_args()
with zipfile.ZipFile(args.original_zip) as z:
 b=z.read('trait-source/species_axis_coverage.csv.gz')
 gift=json.loads(z.read('fixed/source/source/gift_source_pool_manifest.json'))
assert hashlib.sha256(b).hexdigest()=='a6eef8d731b2730a99e388ddd0683d7ac9b2af30d43f1f9569c857f89f664b2a'
unique=set();n=0
with gzip.open(io.BytesIO(b),'rt',encoding='utf-8',newline='') as f:
 for r in csv.DictReader(f):
  if not r['source_lineages']:continue
  n+=1
  unique.update(r['source_lineages'].split('|'))
assert n==222688
dois=sorted({x[4:].strip() for x in unique if x.startswith('doi:') and re.fullmatch(r'10\.\d{4,9}/\S+',x[4:].strip(),re.I)})
with (args.out/'trait_source_doi_index.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['doi','url','historical_version','historical_access_date','status'])
 for d in dois:w.writerow([d,'https://doi.org/'+d,'source-specific metadata not yet verified','not established','recorded DOI lineage; verify published metadata/licence and exact coding'])
# Explicit dataset-version identifiers are retained separately; no species or row links.
dataset_rows=sorted(x for x in unique if x.startswith('dataset:') and re.fullmatch(r'dataset:[A-Za-z0-9_.:-]+',x))
j={'canonical_ledger_sha256':hashlib.sha256(b).hexdigest(),'resolved_cells':n,'unique_lineage_tokens':len(unique),'valid_explicit_doi_tokens':len(dois),'unique_token_prefix_counts':dict(collections.Counter(x.split(':',1)[0] for x in unique)),'explicit_dataset_version_tokens':dataset_rows,'gift_version':gift['gift_version'],'gift_eligible_lists':gift['n_eligible_lists'],'fresh_source_retrieval':False,'row_links_exported':False,'complete_source_bibliography':False}
(args.out/'trait_source_index_receipt.json').write_text(json.dumps(j,indent=2)+'\n')
print(n,len(unique),len(dois),gift['gift_version'])
