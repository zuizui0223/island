import sys,pathlib,hashlib,requests,io,json,pandas as pd
P=pathlib.Path;out,work=map(P,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
f="SplistWithSexSyst.csv";expected="ed60b0c9f548173b1c92cd4d3e44741f"
for url in ["https://zenodo.org/records/4895147/files/"+f+"?download=1","https://zenodo.org/api/records/4895147/files/"+f+"/content"]:
 try:
  r=requests.get(url,timeout=(15,90));r.raise_for_status();b=r.content
  if hashlib.md5(b).hexdigest()==expected:break
  print("hash mismatch",url,flush=True)
 except requests.RequestException as e:print(str(e)[:150],flush=True)
else:raise RuntimeError("public source unavailable or exact MD5 not matched")
(work/f).write_bytes(b);d=pd.read_csv(io.BytesIO(b),dtype=str).fillna("")
receipt={"doi":"10.5061/dryad.s1rn8pk7n","zenodo_record":4895147,"url":url,"sha256":hashlib.sha256(b).hexdigest(),"md5":expected,"rows":len(d),"columns":list(d),"low_cardinality_values":{c:d[c].value_counts().to_dict() for c in d if d[c].nunique()<20}}
(out/"wang_sex_source_receipt.json").write_text(json.dumps(receipt,indent=2,default=int))
print(receipt,flush=True)
