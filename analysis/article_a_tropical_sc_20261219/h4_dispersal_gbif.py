"""One observation platform, matched source polygons, no eBird. Observation proxy, not occupancy."""
import concurrent.futures as cf, urllib.request as ur, urllib.parse as up, json,time,sys
import pandas as pd,numpy as np
from scipy.stats import hypergeom
from h4_dispersal_fit import model,scale,covars
from pathlib import Path
G={'Bombus':['Bombus'],'butterfly':['Hesperiidae','Papilionidae','Pieridae','Lycaenidae','Riodinidae','Nymphalidae','Hedylidae'],'nectar_bird':['Trochilidae','Nectariniidae','Meliphagidae']}
BASE='https://api.gbif.org/v1/'
DATA='50c9509d-22c7-4a22-a47d-8c48425ef4a7'
def get(path,params):
 url=BASE+path+'?'+up.urlencode(params,doseq=True)
 for i in range(4):
  try:
   req=ur.Request(url,headers={'User-Agent':'island-macroecology-H4/1.0 (research reproducibility)'})
   with ur.urlopen(req,timeout=75) as f:return json.load(f)
  except Exception:
   if i==3:raise
   time.sleep(2**i*2)
def keys():
 out={}
 for g,ns in G.items():
  out[g]=[]
  for n in ns:
   r=get('species/match',{'name':n,'rank':'GENUS' if n=='Bombus' else 'FAMILY'})
   assert r.get('matchType')=='EXACT' and r.get('canonicalName')==n and r.get('status')=='ACCEPTED',(n,r)
   out[g].append(r['usageKey'])
 return out
def fetch(task,ks):
 ident,side,g,wkt=task
 params={'datasetKey':DATA,'taxonKey':ks[g],'year':'2010,2021','occurrenceStatus':'PRESENT','hasGeospatialIssue':'false','hasCoordinate':'true','geometry':wkt,'limit':0,'facet':'speciesKey','facetLimit':2000}
 try:
  r=get('occurrence/search',params);counts=r['facets'][0]['counts'] if r['facets'] else []
  assert len(counts)<2000
  d={x['name']:int(x['count']) for x in counts}
  assert sum(d.values())<=r['count']
  return dict(id=ident,side=side,guild=g,count=r['count'],species=d,ok=True)
 except Exception as e:return dict(id=ident,side=side,guild=g,ok=False,error=str(e))
def main():
 p=pd.read_csv('h4_dispersal_polygons.csv.gz')
 ks=keys();Path('h4_dispersal_taxa.json').write_text(json.dumps(ks,indent=2))
 tasks=[(a.id,s,g,getattr(a,s)) for a in p.itertuples() for s in ['island','mainland'] for g in G]
 results=[]
 with cf.ThreadPoolExecutor(max_workers=6) as pool:
  fs=[pool.submit(fetch,a,ks) for a in tasks]
  for i,f in enumerate(cf.as_completed(fs),1):
   results.append(f.result())
   if i%30==0: print(i,len(tasks),flush=True)
 Path('h4_dispersal_facets.json').write_text(json.dumps({'timestamp':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'dataset':DATA,'rows':results}))
 lookup={(r['id'],r['side'],r['guild']):r for r in results}
 rows=[]
 for a in p.itertuples():
  rr=[[lookup[a.id,s,g] for g in G] for s in ['mainland','island']]
  if not all(r['ok'] for ss in rr for r in ss):continue
  for mode in ['combined_effort','within_guild']:
   totals=[sum(sum(r['species'].values()) for r in ss) for ss in rr]
   D=dict(id=a.id,mode=mode)
   for j,g in enumerate(G):
    freq=[np.array(list(ss[j]['species'].values()),dtype=int) for ss in rr]
    n=min(totals) if mode=='combined_effort' else min(map(sum,freq))
    M=totals if mode=='combined_effort' else list(map(sum,freq))
    for s,x,m in zip(['source','island'],freq,M):
     D[g+'_'+s]=float(hypergeom.sf(0,m,x,n).sum()) if n>=10 and m>=n else np.nan
    D[g+'_effort']=n
   rows.append(D)
 z=pd.DataFrame(rows)
 z.to_csv('h4_dispersal_rarefied.csv',index=False)
 assert len(z)>0,'No paired responses; see API receipts'
 z=z.merge(p.drop(columns=['island','mainland']),on='id');z['log_area']=np.log1p(z.area);z['log_dist']=np.log1p(z.distance)
 out=[];support=[]
 for mode,u in z.groupby('mode'):
  for g in ['butterfly','nectar_bird']:
   for region,regions in [('global',list(z.region.unique())),('north',['northern_midlatitude']),('tropical',['tropical']),('north_trop',['northern_midlatitude','tropical'])]:
    v=u[u.region.isin(regions)].dropna(subset=['Bombus_source','Bombus_island',g+'_source',g+'_island','block','log_dist','log_area','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
    v=v[(v.Bombus_source>=1)&(v[g+'_source']>=1)&(v.Bombus_effort>=30)&(v[g+'_effort']>=30)]
    support.append(dict(mode=mode,comparison=g,region=region,n=len(v),blocks=v.block.nunique()))
    if len(v)<25:continue
    B=np.log2(1+v.Bombus_source)-np.log2(1+v.Bombus_island);A=np.log2(1+v[g+'_source'])-np.log2(1+v[g+'_island'])
    W=np.column_stack([covars(v),scale(np.log1p(v[['Bombus_source',g+'_source','Bombus_effort',g+'_effort']])),pd.get_dummies(v.region,drop_first=True,dtype=float)])
    # remove redundant efforts if identical in combined mode
    keep=[]
    for j in range(W.shape[1]):
     if np.linalg.matrix_rank(np.column_stack([np.ones(len(v)),W[:,keep+[j]]]))>len(keep)+1:keep.append(j)
    out+=model(v,np.column_stack([B,A,B-A]),scale(v[['log_dist']]),W[:,keep],['Bombus',g,'Bombus_minus_'+g],['isolation'],mode+'_'+region+'_'+g)
 pd.DataFrame(support).to_csv('h4_dispersal_support.csv',index=False)
 pd.DataFrame(out,columns=['tag','endpoint','term','n','blocks','beta','se','lo','hi','p']).to_csv('h4_dispersal_results.csv',index=False)
 print(pd.DataFrame(support).to_string(index=False));print(pd.DataFrame(out).to_string(index=False))
 failures=sum(not r['ok'] for r in results);print('API failed',failures,'of',len(results))
 assert failures<=len(results)*.2,'Too many API errors; no complete screen'
if __name__=='__main__':main()
