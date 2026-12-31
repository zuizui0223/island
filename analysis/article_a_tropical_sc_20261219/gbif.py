import requests,shapely as sh,json,os,sys,time,concurrent.futures
from pathlib import Path
geo=json.load(open('geo.json'))
cache=Path('gbif');cache.mkdir(exist_ok=True)
def query(k):
 path=cache/(k+'.json')
 if path.exists():return
 g=sh.from_wkb(bytes.fromhex(geo[k]))
 h=g; tol=0.00002
 while sh.get_num_coordinates(h)>110:
  h=g.simplify(tol);tol*=1.4
 h=sh.orient_polygons(h)
 w=sh.to_wkt(h,rounding_precision=6)
 h=sh.from_wkt(w)
 ratio=h.intersection(g).area/h.union(g).area
 params=dict(taxonKey=[7901,7911,7908,7905,4334,4345,7916,6920],year='2000,2025',occurrenceStatus='PRESENT',hasGeospatialIssue='false',geometry=w,limit=0,facet='speciesKey',facetLimit=1000)
 try:
  r=requests.get('https://api.gbif.org/v1/occurrence/search',params=params,timeout=40)
  if not r.ok:raise ValueError((r.status_code,r.text[:100]))
  a=r.json()
  counts=a['facets'][0]['counts'] if a['facets'] else []
  assert len(counts)<1000
  path.write_text(json.dumps(dict(count=a['count'],counts=counts,ratio=ratio,url=r.url,date=r.headers.get('Date'))))
  print(k,a['count'],len(counts),round(ratio,3),flush=True)
 except Exception as e:print(k,str(e)[:180],flush=True)
with concurrent.futures.ThreadPoolExecutor(5) as ex:list(ex.map(query,list(geo)[:int(sys.argv[1])]))
if int(sys.argv[1])>=len(geo):
 missing=sum(not (cache/(k+'.json')).exists() for k in geo)
 if missing:raise RuntimeError(f'{missing} missing requests. Rerun to resume.')
