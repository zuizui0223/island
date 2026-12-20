"""Pair identical plant species on island and mainland networks, exact accepted binomial names."""
import numpy as np,pandas as pd,zipfile,re,hashlib
from scipy.spatial.distance import cdist
def sha(p):return hashlib.sha256(open(p,'rb').read()).hexdigest()
assert sha('rodger_eupp.csv.gz')=='6e4e5399338d530462d8683b53a5e564d48e287e423be420c07d8046815ef38a'
assert sha('rodger_eupp_metadata.csv')=='adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833'
sites=pd.read_csv('rewire_sites.csv')
def norm(x):return x.fillna('').str.lower().str.strip().str.replace(r'\s+',' ',regex=True)
fams={'apidae','syrphidae','sphingidae'}
E=pd.read_csv('rodger_eupp.csv.gz',encoding='latin1',low_memory=False)
M=pd.read_csv('rodger_eupp_metadata.csv',encoding='latin1')
broad=set(M.groupby('Study_id').Number_of_main_orders_recorded.min().loc[lambda s:s>=4].index)
E=E[E.Plant_rank.eq('SPECIES')&E.Interaction.gt(0)].copy()
E=E.rename(columns={'Plant_accepted_name':'plant','Pollinator_accepted_name':'visitor','Pollinator_family':'family','Pollinator_rank':'rank','Latitude':'lat','Longitude':'lon','Study_id':'study','Sampling_method':'method','Interaction':'weight'})
E['broad']=E.study.isin(broad);E['dataset']='EU';E['rank']=E['rank'].str.lower()
E['method']=E.method.fillna('unknown');E['site']=E.study.astype(str)+'|'+E.method.astype(str)+'|'+E.lat.astype(str)+'|'+E.lon.astype(str)
E['study']='EU:'+E.study
cols=['plant','visitor','family','rank','lat','lon','study','method','weight','dataset','site','broad']
# WOL is a secondary global dataset; network matrices supply relative interaction weights, not standardized counts.
wz=zipfile.ZipFile('mainland_wol.zip')
for f,h in {'networks.csv':'f0109a68510bf347006aa97582dd448d94daf29b91b9061e7d1c2a88850856f3','species.csv':'77cd3b16a224ddfca3af2fb80a89bb322f7e8a57778e63487e0ce67751195a2d','interactions.csv':'1cf75c52a7d9a1475ebf9fdd76e6a14b537edea4badb45bc81a225c7c50d442b'}.items():assert hashlib.sha256(wz.read(f)).hexdigest()==h
N=pd.read_csv(wz.open('networks.csv'));S=pd.read_csv(wz.open('species.csv')).drop_duplicates('species').set_index('species');W=pd.read_csv(wz.open('interactions.csv'))
N=N[N.interaction_type.eq('Pollination')&N.weighted.eq(1)]
def doi(a):return str(a).lower().split('doi.org/')[-1].strip().strip('.')
N=N[~N.doi.map(doi).isin(set(M.DOI.dropna().map(doi)))]
W=W[W.network.isin(N.network)&W.strength.gt(0)&W.row_role.eq('Plant')&W.column_role.eq('Pollinator')].merge(N[['network','latitude','longitude','author']],on='network')
W=W.rename(columns={'row_species':'plant','column_species':'visitor','latitude':'lat','longitude':'lon','strength':'weight'})
W['rank']=W.visitor.map(S['rank']).str.lower();W['family']=W.visitor.map(S.family);W=W[W.plant.map(S['rank']).str.lower().eq('species')]
W['study']='WOL:'+W.author.fillna(W.network);W['method']='matrix';W['dataset']='WOL';W['site']=W.network;W['broad']=False
D=pd.concat([E[cols],W[cols]],ignore_index=True)
for c in ['plant','visitor','family','rank']:D[c]=norm(D[c])
D=D[D.plant.str.fullmatch('[a-z-]+ [a-z-]+')].merge(sites,on=['lat','lon'],how='left')
D=D[D.land.isin(['mainland','island'])]
D['resolved']=D['rank'].eq('species')&D.visitor.str.fullmatch('[a-z-]+ [a-z-]+')
D['visitor']=D.visitor.where(D.resolved,'unresolved:'+D.visitor)
D['focal']=D.family.isin(fams)
D=D.groupby(['dataset','study','site','method','broad','lat','lon','land','plant','visitor','family','resolved','focal'],as_index=False).weight.sum()
D.to_csv('private_rewire_interactions.csv.gz',index=False)
rec=D.groupby(['dataset','study','site','method','broad','lat','lon','land','plant'],as_index=False).agg(weight=('weight','sum'),n=('visitor','nunique'))
# species identity coverage
res=D[D.resolved].groupby(['site','plant']).weight.sum()
rec['resolved']=res.reindex(pd.MultiIndex.from_frame(rec[['site','plant']])).fillna(0).values/rec.weight
rec=rec[rec.weight.ge(20)&rec.n.ge(2)&rec.resolved.ge(.8)].copy()
rec.to_csv('private_rewire_networks.csv',index=False)
out=[]
def xyz(d):
 a,b=np.radians(d.lat),np.radians(d.lon)
 return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
for tag,ds,broad0,radius,same in [('eu_same500','EU',True,500,True),('eu_broad500','EU',True,500,False),('eu_broad1000','EU',True,1000,False),('eu_all500','EU',False,500,False),('eu_all1000','EU',False,1000,False),('wol500','WOL',False,500,False),('wol1000','WOL',False,1000,False)]:
 d=rec[rec.dataset.eq(ds)&rec.broad] if broad0 else rec[rec.dataset.eq(ds)]
 # Mainland counterpart from same dataset and sampling method, nearest geographic site.
 for (plant,method),g in d.groupby(['plant','method']):
  a=g[g.land.eq('island')];b=g[g.land.eq('mainland')]
  if a.empty or b.empty:continue
  dis=2*6371.0088*np.arcsin(np.clip(cdist(xyz(a),xyz(b))/2,0,1))
  if same:dis=np.where(a.study.to_numpy()[:,None]==b.study.to_numpy()[None,:],dis,np.inf)
  for j,k in enumerate(dis.argmin(1)):
   if dis[j,k]>radius:continue
   x=a.iloc[j];y=b.iloc[k]
   out.append([tag,plant,x.site,y.site,x.study,y.study,dis[j,k],x.weight,y.weight])
p=pd.DataFrame(out,columns=['tag','plant','island_site','main_site','island_study','main_study','km','island_weight','main_weight'])
p.to_csv('private_rewire_pairs.csv',index=False)
print(p.groupby('tag').agg(pairs=('plant','size'),plants=('plant','nunique'),island_sites=('island_site','nunique'),main_sites=('main_site','nunique'),island_studies=('island_study','nunique'),main_studies=('main_study','nunique')).to_string(),flush=True)
