"""Expand paired GBIF capture to six disjoint guilds and compare same-island guild loss.
Prior three-guild facets are fixed; Bombus is re-queried with total bees for exact subtraction.
"""
import json,time,concurrent.futures as cf
from pathlib import Path
import pandas as pd,numpy as np
from h4_dispersal_gbif import get,fetch,DATA
from h4_guild_retention import rare
from h4_dispersal_fit import model,scale,covars
G={'all_bees':['Apidae','Andrenidae','Colletidae','Halictidae','Megachilidae','Melittidae'],
   'Bombus':['Bombus'],'hoverfly':['Syrphidae'],'hawkmoth':['Sphingidae']}
GROUPS=['Bombus','butterfly','nectar_bird','other_bee','hoverfly','hawkmoth']
def keys():
 out={}
 for g,ls in G.items():
  out[g]=[]
  for n in ls:
   r=get('species/match',{'name':n,'rank':'GENUS' if n=='Bombus' else 'FAMILY'})
   assert r.get('matchType')=='EXACT' and r.get('canonicalName')==n and r.get('status')=='ACCEPTED',(n,r)
   out[g].append(r['usageKey'])
 return out
def acquire(shard,nshard):
 p=pd.read_csv('h4_guild_retention_polygons.csv.gz').sort_values('id').iloc[shard::nshard]
 ks=keys();tasks=[(a.id,s,g,getattr(a,s)) for a in p.itertuples() for s in ['island','mainland'] for g in G]
 rows=[]
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for i,f in enumerate(cf.as_completed([ex.submit(fetch,t,ks) for t in tasks]),1):
   rows.append(f.result())
   if i%30==0:print(shard,i,len(tasks),flush=True)
 Path(f'sixguild_shard_{shard}.json').write_text(json.dumps({'dataset':DATA,'keys':ks,'timestamp':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'rows':rows}))
 print('failed',sum(not x['ok'] for x in rows),'of',len(rows))
def integrate():
 p=pd.read_csv('h4_guild_retention_polygons.csv.gz')
 old=json.loads(Path('prior/h4_guild_retention_facets.json').read_text())['rows']
 fresh=[]
 for f in sorted(Path('shards').rglob('sixguild_shard_*.json')):fresh+=json.loads(f.read_text())['rows']
 assert len(fresh)==len(p)*2*len(G)
 L={(r['id'],r['side'],r['guild']):r for r in old}
 for r in fresh:L[r['id'],r['side'],r['guild']]=r
 bad=0;dif=0
 for a in p.itertuples():
  for s in ['island','mainland']:
   bee,bom=(L[a.id,s,g] for g in ['all_bees','Bombus'])
   if not bee['ok'] or not bom['ok']:continue
   b=bee['species'];x=bom['species']
   if any(b.get(k,0)<v for k,v in x.items()):bad+=1;continue
   d={k:v-x.get(k,0) for k,v in b.items() if v>x.get(k,0)}
   L[a.id,s,'other_bee']=dict(ok=True,species=d)
 rows=[]
 for a in p.itertuples():
  rr=[[L.get((a.id,s,g),{'ok':False}) for g in GROUPS] for s in ['mainland','island']]
  if not all(q['ok'] for ss in rr for q in ss):continue
  totals=[sum(sum(q['species'].values()) for q in ss) for ss in rr];n=min(totals)
  if n<10:continue
  # All six share total count; three-guild comparator uses identical islands and its own matched count.
  row={'id':a.id,'effort':n}
  for j,g in enumerate(GROUPS):
   S,I=[ss[j]['species'] for ss in rr]
   a0,b0,J,ga=rare(S,I,*totals,n)
   row.update({g+'_source':a0,g+'_island':b0,g+'_shared':J,g+'_gain':ga})
  rows.append(row)
 z=pd.DataFrame(rows).merge(p.drop(columns=['island','mainland']),on='id')
 z['log_area']=np.log1p(z.area);z['log_dist']=np.log1p(z.distance)
 z.to_csv('h4_sixguild_panel.csv',index=False)
 z['source_total']=z[[g+'_source' for g in GROUPS]].sum(axis=1)
 out=[];base=[];support=[]
 for cut in [30,10,60]:
  for reg,rs in [('global',list(z.region.unique())),('north',['northern_midlatitude']),('tropical',['tropical']),('north_trop',['northern_midlatitude','tropical'])]:
   u=z[z.region.isin(rs)&(z.effort>=cut)].dropna(subset=['block','log_area','log_dist','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
   for g in GROUPS:
    a=u[g+'_source'];b=u[g+'_island'];q=u[g+'_shared'];eligible=a>=1
    base.append(dict(cut=cut,region=reg,guild=g,n=len(u),source_mean=a.mean(),island_mean=b.mean(),share=(a/u.source_total).mean(),retained_contribution=(q/u.source_total).mean(),conditional_n=int(eligible.sum()),conditional_rate=(q[eligible]/a[eligible]).mean()))
   for g in GROUPS[1:]:
    for metric in ['net','shared']:
     v=u if metric=='net' else u[(u.Bombus_source>=1)&(u[g+'_source']>=1)]
     support.append(dict(cut=cut,region=reg,comparison=g,metric=metric,n=len(v),blocks=v.block.nunique()))
     if len(v)<25:continue
     if metric=='net':
      B=np.log2(1+v.Bombus_source)-np.log2(1+v.Bombus_island);A=np.log2(1+v[g+'_source'])-np.log2(1+v[g+'_island'])
     else:B=1-v.Bombus_shared/v.Bombus_source;A=1-v[g+'_shared']/v[g+'_source']
     W=np.column_stack([covars(v),scale(np.log1p(v[['Bombus_source',g+'_source','source_total','effort']])),pd.get_dummies(v.region,drop_first=True,dtype=float)])
     keep=[]
     for j in range(W.shape[1]):
      if np.linalg.matrix_rank(np.column_stack([np.ones(len(v)),W[:,keep+[j]]]))>len(keep)+1:keep.append(j)
     out+=model(v,np.column_stack([B,A,B-A]),scale(v[['log_dist']]),W[:,keep],['Bombus',g,'difference'],['isolation'],f'{cut}_{reg}_{g}_{metric}')
 pd.DataFrame(base).to_csv('h4_sixguild_baseline.csv',index=False)
 pd.DataFrame(support).to_csv('h4_sixguild_support.csv',index=False)
 result=pd.DataFrame(out,columns=['tag','endpoint','term','n','blocks','beta','se','lo','hi','p']);result.to_csv('h4_sixguild_results.csv',index=False)
 print('Fresh request failures',sum(not r['ok'] for r in fresh),'/',len(fresh),'subtraction mismatches',bad)
 print(pd.DataFrame(base).query('cut==30').to_string(index=False))
 print(result[result.tag.str.startswith('30_')&result.endpoint.eq('difference')].to_string(index=False))
 assert len(z)>0
if __name__=='__main__':
 import sys
 if sys.argv[1]=='acquire':acquire(int(sys.argv[2]),int(sys.argv[3]))
 else:integrate()
