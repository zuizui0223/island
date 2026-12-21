import pandas as pd, numpy as np,zipfile,hashlib,json
from pathlib import Path
bee=set("Apidae Andrenidae Colletidae Halictidae Megachilidae Melittidae Stenotritidae".split())
keys={7901,7911,7908,7905,4334,4345,7916}
def guilds():
 assert hashlib.sha256(Path('wol.zip').read_bytes()).hexdigest()=='0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6'
 with zipfile.ZipFile('wol.zip') as z:
  e=pd.read_csv(z.open('interactions.csv'))
  sp=pd.read_csv(z.open('species.csv'))
 e=e[(e.row_role=='Plant')&(e.column_role=='Pollinator')&(pd.to_numeric(e.strength,errors='coerce')>0)].merge(sp,left_on='column_species',right_on='species',validate='m:1',how='left')
 e['bee']=e.family.isin(bee)
 e['hover']=e.family.eq('Syrphidae')
 e['other']=~e.bee & e.family.notna() & e.order.isin('Hymenoptera Diptera Lepidoptera Coleoptera Thysanoptera Hemiptera Neuroptera Orthoptera'.split())
 e['unresolved']=~(e.bee|e.other)
 e['known']=e.column_species.where(e.bee|e.other)
 e['bee_resolved']=e.bee.astype(float).where(e.bee|e.other)
 e['plant']=e.row_species.str.replace('_',' ').str.lower().str.strip()
 e['avg_network']=e.groupby(['plant','network']).bee_resolved.transform('mean')
 net=e.drop_duplicates(['plant','network']).groupby('plant').avg_network.agg(['mean','count'])
 return e.groupby('plant').agg(bee=('bee','max'),other=('other','max'),hover=('hover','max'),uncertain=('unresolved','max'),visitors=('column_species','nunique'),studies=('network','nunique'),known=('known','nunique'),bee_fraction=('bee_resolved','mean')).join(net.rename(columns={'mean':'network_fraction','count':'networks'}))
def insects():
 out=[]
 for p in Path('effort').glob('*.json'):
  r=json.loads(p.read_text())
  fam={int(t['name']):t['count'] for t in r['counts'].get('FAMILY_KEY',[])}
  b=sum(fam.get(i,0) for i in keys);h=fam.get(6920,0)
  out.append([p.stem,b,h,sum(fam.values())-b-h,r['ratio']])
 return pd.DataFrame(out,columns='island_id bees flies other_records iou'.split()).set_index('island_id')
