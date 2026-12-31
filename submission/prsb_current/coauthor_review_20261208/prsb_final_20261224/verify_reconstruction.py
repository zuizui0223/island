"""Validate authorized reconstructed inputs against preserved SHA256 locks. No downloads or reclassification."""
import argparse,json,hashlib
from pathlib import Path
p=argparse.ArgumentParser()
p.add_argument('workspace',type=Path)
a=p.parse_args()
lock=json.loads(Path(__file__).with_name('input_lock.json').read_text())
bad=0
for name,expected in lock['sha256'].items():
 f=a.workspace/name
 if not f.is_file():print('MISSING',name);bad+=1;continue
 with f.open('rb') as h:actual=hashlib.file_digest(h,'sha256').hexdigest()
 same=actual==expected
 print('PASS' if same else 'MISMATCH',name)
 bad+=not same
print('Input hash checks only; not an upstream provenance, rights, or model replay pass.')
raise SystemExit(bool(bad))
