from trio_traits import *
raw=[]
for g,t in traits.items():
 a=pd.read_csv('private_'+g+'.csv').dropna(subset=['species','speciesKey'])
 a=a[a.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+')]
 eligible=a.groupby('species').speciesKey.nunique().eq(1)
 a['length']=a.species.map(t).where(a.species.map(eligible))
 a['group']=g
 raw.append(a)
d=pd.concat(raw,ignore_index=True)
out=[]
for label in ['known','inclusive','wild']:
 v=d.coordinateUncertaintyInMeters
 if label=='inclusive':v=v.fillna(0)
 h=d[v.between(0,1000)]
 if label=='wild':h=h[h.species!='Apis mellifera']
 a=h.drop_duplicates(['island_id','group','species'])
 for k,b in a.groupby('group'):
  out.append([label,k,len(traits[k]),len(h[h.group==k]),b.species.nunique(),b.island_id.nunique(),b.dropna(subset=['length']).species.nunique(),b.dropna(subset=['length']).island_id.nunique()])
 z=h.groupby('island_id').size().rename('records').to_frame()
 s=pd.crosstab(a.island_id,a.group)
 z['rich']=s.sum(axis=1)
 z['diversity']=1-s.div(z.rich,axis=0).pow(2).sum(axis=1)
 z['groups']=(s>0).sum(axis=1)
 a=a.dropna(subset=['length']).copy()
 cut={k:np.quantile(list(t.values()),.75) for k,t in traits.items()}
 a['short']=a.length<a.group.map(cut)
 a['rank']= [np.mean(np.array(list(traits[g].values()))>l) for g,l in zip(a.group,a.length)]
 a['under10']=a.length<10
 a['under20']=a.length<20
 z['measured']=a.groupby('island_id').size()
 z['coverage']=z.measured/z.rich
 z['noLong']=a.groupby('island_id').short.min().astype(int)
 r=a.groupby(['island_id','group'])[['short','rank','under10','under20']].mean()
 z=z.join(r.groupby(level=0).mean())
 z['pooled']=a.groupby('island_id').short.mean()
 z['minCount']=r.groupby(level=0).size().where(lambda x:x==3,0)
 z['perGroup']=a.groupby(['island_id','group']).size().groupby(level=0).min()
 z=z.join(r.short.unstack())
 z['apishare']=s.apidae/z.rich
 z['flyshare']=s.fly/z.rich
 z['shannon']=-(s.div(z.rich,axis=0)*np.log(s.div(z.rich,axis=0).replace(0,1))).sum(axis=1)
 z.to_csv('private_trio_'+label+'.csv')
 print(label,len(z),len(z[z.minCount==3]),len(z[(z.minCount==3)&(z.measured>=5)]),cut)
pd.DataFrame(out,columns='panel group source records species islands matched_species matched_islands'.split()).to_csv('trio_flow.csv',index=False)
