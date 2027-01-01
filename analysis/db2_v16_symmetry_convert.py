"""Extract public species-level symmetry RData to inspect actual schema. No taxon imputation."""
import requests,hashlib,pathlib as P,json,pyreadr,pandas as pd
out=P.Path('symmetry_receipt');out.mkdir(exist_ok=True)
m=requests.get('https://zenodo.org/api/records/6547106',timeout=90);m.raise_for_status();m=m.json()
f=next(x for x in m['files'] if x['key']=='AngSplist_Symmetry20230625_Updated.rdata')
r=requests.get(f['links']['self'],timeout=120);r.raise_for_status()
assert len(r.content)==f['size'] and hashlib.md5(r.content).hexdigest()==f['checksum'].split(':')[-1]
raw=out/'source.rdata';raw.write_bytes(r.content)
tables=pyreadr.read_r(str(raw));receipt={'doi':'10.5281/zenodo.6547106','sha256':hashlib.sha256(r.content).hexdigest(),'objects':[]}
for i,(name,d) in enumerate(tables.items()):
 if not isinstance(d,pd.DataFrame):continue
 fn=f'table_{i}.csv.gz';d.to_csv(out/fn,index=False)
 receipt['objects'].append(dict(name=str(name),n=len(d),columns=list(map(str,d.columns)),output=fn,counts={str(c):d[c].astype(str).value_counts().to_dict() for c in d if d[c].nunique()<=20}))
(out/'receipt.json').write_text(json.dumps(receipt,indent=2,default=str))
