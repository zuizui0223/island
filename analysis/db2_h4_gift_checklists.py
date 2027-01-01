"""Fetch unrestricted complete-scope native angiosperm checklists selected before outcome fits.
Public GIFT 3.2 API, no credentials; retain list provenance and native flags, only encrypted owner artifact.
"""
import pathlib as P,sys,json,requests,time,hashlib,concurrent.futures as CF,pandas as pd
W=P.Path(sys.argv[1]);W.mkdir(parents=True,exist_ok=True);ids=json.loads(P.Path(sys.argv[2]).read_text());BASE='https://gift.uni-goettingen.de/api/extended/index3.2.php'
def fetch(i):
 for k in range(3):
  try:
   r=requests.get(BASE,params={'query':'checklists','listid':i,'taxonid':6,'namesmatched':0,'filter':'native'},timeout=(15,60));r.raise_for_status();a=r.json();d=pd.DataFrame(a);q=dict(list_ID=i,status='ok',rows=len(d),sha256=hashlib.sha256(r.content).hexdigest(),columns=list(d));
   if d.empty:return q,None
   assert {'list_ID','entity_ID','work_species','native','quest_native','questionable'}<=set(d),list(d)
   assert set(pd.to_numeric(d.list_ID))=={i}
   return q,d[['list_ID','entity_ID','work_species','native','quest_native','questionable']]
  except Exception as e:
   if k==2:return dict(list_ID=i,status='error',error=str(e)[:200]),None
   time.sleep(2**k)
rows=[];tables=[]
with CF.ThreadPoolExecutor(max_workers=4) as pool:
 for q,d in pool.map(fetch,ids):
  rows.append(q)
  if d is not None:tables.append(d)
  print(q['list_ID'],q['status'],q.get('rows'),flush=True)
if tables:
 d=pd.concat(tables,ignore_index=True);d.to_csv(W/'gift_native_checklists.csv.gz',index=False,compression='gzip');summary={'rows':len(d),'entities':int(d.entity_ID.nunique()),'native_values':d.native.value_counts(dropna=False).to_dict(),'questionable_values':d.questionable.value_counts(dropna=False).to_dict(),'quest_native_values':d.quest_native.value_counts(dropna=False).to_dict()}
else:summary={}
(W/'receipt.json').write_text(json.dumps(dict(version='3.2',requested=len(ids),success=sum(x['status']=='ok' for x in rows),summary=summary,requests=rows),indent=2,default=str)+'\n');assert tables
