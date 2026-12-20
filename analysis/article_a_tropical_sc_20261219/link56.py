import pandas as pd,numpy as np,re,hashlib
from pathlib import Path
# Stream extract with extract56.sh before running.
h=set()
with open('sphcache') as f:
 for line in f:
  r=line.strip('\n').split('\t')
  if len(r)>=12 and r[11]=='Sphingidae':h.add(r[1])
pattern=re.compile(r'^([A-Z][a-z-]+ [a-z-]+) ([A-Z][a-z-]+ [a-z-]+) (pollinates|visitsFlowersOf|pollinatedBy|flowersVisitedBy)$')
links=set()
with open('gextract') as f:
 for line in f:
  m=pattern.fullmatch(line.strip())
  if m:
   x,y,t=m.groups()
   if any(name.split()[1] in {"ind","sp","spp","spec","indet","cf","aff","unknown","unidentified","unid"} for name in [x,y]):continue
   if t in ('pollinatedBy','flowersVisitedBy'):x,y=y,x
   links.add((y,x,t in ('pollinates','pollinatedBy')))
q=pd.DataFrame(sorted(links),columns=['plant','animal','poll'])
q['hawk']=q.animal.isin(h)
print(len(h),len(q),q.hawk.sum())
def summarize(q,tag):
 g=q.drop_duplicates(['plant','animal']).groupby('plant').hawk.agg(['size','sum'])
 g.columns=['degree','hawks']
 g['share']=g.hawks/g.degree
 g.to_csv('private_links_'+tag+'.csv')
 print(tag,len(g),g.hawks.gt(0).sum())
summarize(q,'all')
summarize(q[q.poll],'poll')
summarize(q[q.animal!='Macroglossum stellatarum'],'omit')
mm=pd.read_csv('feeding_proboscis_cc0.csv').set_index('species').proboscis_mm
q['hawk']=q.hawk & q.animal.map(mm).ge(mm.quantile(.75))
summarize(q,'long')
