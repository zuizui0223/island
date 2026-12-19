"""Combine Insecta facets with frozen visitor counts. Keep the linkage private."""
from pathlib import Path
from urllib.parse import parse_qs,urlsplit
import pandas as pd,json,math
keys={7901,7911,7908,7905,4334,4345,7916,6920}
rows=[]
for p in sorted(Path('effort').glob('*.json')):
 d=json.loads(p.read_text());other=json.loads((Path('gbif')/p.name).read_text())
 a,b=[parse_qs(urlsplit(z['url']).query) for z in (d,other)]
 assert all(a[k]==b[k] for k in ('geometry','year','hasGeospatialIssue','occurrenceStatus'))
 assert set(map(int,b['taxonKey']))==keys and a['taxonKey']==['216']
 def facet(field):
  return {int(t['name']):int(t['count']) for t in d['counts'].get(field,[]) if t['count']>0}
 family=facet('FAMILY_KEY');years=facet('YEAR')
 assert sum(years.values())==d['count'] and sum(family.values())<=d['count']
 assert all(2000<=y<=2025 for y in years)
 target=sum(n for k,n in family.items() if k in keys)
 background=sum(n for k,n in family.items() if k not in keys)
 identified=sum(z['count'] for z in other['counts'])
 rows.append([p.stem,d['count'],background,len(family.keys()-keys),len(years),target,other['count'],identified,round(d['ratio'],6)])
x=pd.DataFrame(rows,columns='island_id insects other families years focal old_focal identified overlap'.split())
assert len(x)==188 and x.island_id.is_unique and set(x.island_id)==set(json.load(open('geo.json')))
x.to_csv('private_effort.csv',index=False)
public=x.drop(columns='island_id')
public.sort_values(list(public.columns)).to_csv('insect_counts.csv',index=False)
print('changed focal counts:',(x.focal!=x.old_focal).sum())
