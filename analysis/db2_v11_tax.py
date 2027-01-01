import pathlib as P,json,requests,concurrent.futures as C,time
R=P.Path('private_sources');R.mkdir(exist_ok=True);A=P.Path('audit');A.mkdir(exist_ok=True)
names=json.loads(P.Path('config/db2_v11_source_taxa.json').read_text())
def tax(n):
 for attempt in range(2):
  try:
   r=requests.get('https://api.gbif.org/v1/species/match',params={'name':n,'kingdom':'Plantae','strict':'true'},timeout=15);r.raise_for_status();a=r.json();b={}
   if a.get('matchType')=='EXACT' and a.get('acceptedUsageKey'):
    b=requests.get(f'https://api.gbif.org/v1/species/{a["acceptedUsageKey"]}',timeout=15).json()
   return {'source_name':n,'match':a,'accepted':b}
  except Exception as e:pass
 return {'source_name':n,'error':'request failed'}
with C.ThreadPoolExecutor(max_workers=12) as e:m=list(e.map(tax,names))
(R/'taxon_matches.json').write_text(json.dumps(m))
(A/'receipt.json').write_text(json.dumps({'requested':len(names),'exact':sum(x.get('match',{}).get('matchType')=='EXACT' for x in m),'errors':sum('error' in x for x in m)}))
