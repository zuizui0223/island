import requests,pathlib as P,json,hashlib
R=P.Path("private_sources");R.mkdir(exist_ok=True);O=P.Path("audit");O.mkdir(exist_ok=True)
u='https://data.mendeley.com/public-files/datasets/wpv6jx3yc4/files/b11fd2ed-04b0-4213-a911-f7fb15d4d74b/file_downloaded'
r=requests.get(u,timeout=45);b=r.content;d=hashlib.sha256(b).hexdigest()
if r.ok and d=='7b03dac2ef5c309cfe9a484248a2c9b14a4b8e7554b9d52e83c1c2766438c74f':(R/"BaggingExperiments.xlsx").write_bytes(b)
(O/"receipt.json").write_text(json.dumps(dict(status=r.status_code,bytes=len(b),sha256=d,verified=d=='7b03dac2ef5c309cfe9a484248a2c9b14a4b8e7554b9d52e83c1c2766438c74f')))
