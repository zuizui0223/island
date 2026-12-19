import json,math,pandas as pd
from pathlib import Path
def rare(n,c,m):
 if n<m:return None
 return sum(1-math.comb(n-j,m)/math.comb(n,m) for j in c)
rows=[]
for p in sorted(Path('gbif').glob('*.json')):
 d=json.loads(p.read_text())
 c=[v['count'] for v in d['counts']]
 n=sum(c)
 assert n<=d['count']
 rows.append([p.stem,d['count'],n,len(c),d['ratio'],rare(n,c,5),rare(n,c,10)])
x=pd.DataFrame(rows,columns='island_id total records richness iou es5 es10'.split())
x.to_csv('private_visitors.csv',index=False)
print(x.describe())
# Anonymous frequency spectra for independent effort standardization.
spectra=[]
for p in sorted(Path('gbif').glob('*.json')):
 d=json.loads(p.read_text())
 spectra.append(sorted([v['count'] for v in d['counts']],reverse=True))
assert len(spectra)==188
json.dump(sorted(spectra),open('gbif_spectra.json','w'))
pd.DataFrame([[len(x),x.total.sum(),x.records.sum(),(x.total==0).sum(),(x.records==0).sum(),x.es5.mean(),x.es10.mean(),(x.iou>=.95).sum()]],columns='islands total identified no_occurrence no_species mean_es5 mean_es10 iou95'.split()).to_csv('gbif_summary.csv',index=False)
