import sys,json,pathlib,hashlib,requests,collections,concurrent.futures as F
P=pathlib.Path;out,work=map(P,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True);work.mkdir(parents=True,exist_ok=True)
def query(base,**p):
 r=requests.get(base,params=p,timeout=(12,60));r.raise_for_status();v=r.json();assert isinstance(v,list);return v
root="https://gift.uni-goettingen.de/api/extended/"
base=None
for filename in ("index3.2.php","index32.php"):
 try:
  v=query(root+filename,query="traits_meta")
  if v and any(a.get("Lvl3")=="3.1.1" for a in v):base=root+filename;break
 except Exception as e:print(filename,str(e)[:150],flush=True)
assert base,"stable GIFT 3.2 endpoint unavailable"
ids={"3.1.1","3.4.1"}
refs=query(base,query="reference_traits")
pairs=set()
for a in refs:
 for k,v in a.items():
  if k.startswith("trait") and str(v) in ids:
   pairs.add((str(a["ref_ID"]),str(v)))
print("pairs",len(pairs),flush=True);assert pairs
def source(p):
 ref,t=p
 try:
  v=query(base,query="traits_raw",traitid=t,deriv=0,biasderiv=1,refid=ref)
  for a in v:a["trait_ID"]=t;a["requested_ref_ID"]=ref
  return p,v,None
 except Exception as e:return p,[],str(e)[:180]
rows=[];fail=[]
with F.ThreadPoolExecutor(max_workers=3) as ex:
 for p,v,e in ex.map(source,sorted(pairs)):
  rows.extend(v)
  if e:fail.append([p,e])
  print(p,len(v),bool(e),flush=True)
(work/"gift_raw.json").write_text(json.dumps(rows))
(work/"gift_reference_traits.json").write_text(json.dumps(refs))
try:
 references=query(base,query="references")
 (work/"gift_references.json").write_text(json.dumps(references))
except Exception as e:print("references",str(e)[:150])
summary={"api":base,"release":"3.2","requested_pairs":len(pairs),"failed":fail,"raw_rows":len(rows),"traits":dict(collections.Counter(a["trait_ID"] for a in rows)),"value_by_trait":{i:dict(collections.Counter(str(a.get("trait_value")) for a in rows if a["trait_ID"]==i)) for i in ids},"sha256":hashlib.sha256((work/"gift_raw.json").read_bytes()).hexdigest()}
(out/"gift_reproductive_raw_receipt.json").write_text(json.dumps(summary,indent=2))
print(summary,flush=True)
