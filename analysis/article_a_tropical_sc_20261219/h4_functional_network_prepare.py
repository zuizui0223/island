"""Observed co-visitation by butterflies/birds for bee-visited plants; public source data."""
import pandas as pd,numpy as np,zipfile,hashlib
from scipy.stats import hypergeom
from pathlib import Path
bee=set('apidae andrenidae colletidae halictidae megachilidae melittidae stenotritidae'.split())
butter=set('hesperiidae papilionidae pieridae lycaenidae riodinidae nymphalidae hedylidae'.split())
bird_order=set('passeriformes apodiformes psittaciformes columbiformes piciformes'.split())
bird_family=set('trochilidae nectariniidae meliphagidae zosteropidae dicaeidae'.split())
def norm(x):return x.fillna('').str.lower().str.strip().str.replace('_',' ',regex=False).str.replace(r'\s+',' ',regex=True)
def classify(d):
 f=d.family;o=d.order
 d['guild']=np.select([f.isin(bee),f.isin(butter),f.isin(bird_family)|o.isin(bird_order),f.eq('sphingidae'),o.eq('diptera'),o.eq('coleoptera'),o.eq('lepidoptera')&f.ne(''),o.eq('hymenoptera')&f.ne(''),o.isin(['chiroptera','squamata','hemiptera','thysanoptera','orthoptera','neuroptera'])],['bee','butterfly','bird','hawkmoth','fly','beetle','other_moth','other_hymenoptera','other'],'unknown')
 return d
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha('rodger_eupp.csv.gz')=='6e4e5399338d530462d8683b53a5e564d48e287e423be420c07d8046815ef38a'
assert sha('rodger_eupp_metadata.csv')=='adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833'
E=pd.read_csv('rodger_eupp.csv.gz',encoding='latin1',low_memory=False)
M=pd.read_csv('rodger_eupp_metadata.csv',encoding='latin1')
broad=set(M.groupby('Study_id').Number_of_main_orders_recorded.min().loc[lambda s:s>=4].index)
E=E[E.Plant_rank.eq('SPECIES')&E.Interaction.gt(0)].rename(columns={'Plant_accepted_name':'plant','Pollinator_accepted_name':'visitor','Pollinator_family':'family','Pollinator_order':'order','Pollinator_rank':'rank','Latitude':'lat','Longitude':'lon','Study_id':'study','Sampling_method':'method'})
E['broad']=E.study.isin(broad);E['dataset']='EU';E['study']='EU:'+E.study.astype(str)
E['plant_rank']='Species'
WZ=zipfile.ZipFile('mainland_wol.zip')
for f,h in {'networks.csv':'f0109a68510bf347006aa97582dd448d94daf29b91b9061e7d1c2a88850856f3','species.csv':'77cd3b16a224ddfca3af2fb80a89bb322f7e8a57778e63487e0ce67751195a2d','interactions.csv':'1cf75c52a7d9a1475ebf9fdd76e6a14b537edea4badb45bc81a225c7c50d442b'}.items():assert hashlib.sha256(WZ.read(f)).hexdigest()==h
N=pd.read_csv(WZ.open('networks.csv'));S=pd.read_csv(WZ.open('species.csv')).drop_duplicates('species').set_index('species');W=pd.read_csv(WZ.open('interactions.csv'))
N=N[N.interaction_type.eq('Pollination')]
def doi(a):return str(a).lower().split('doi.org/')[-1].strip().strip('.')
N=N[~N.doi.map(doi).isin(set(M.DOI.dropna().map(doi)))]
W=W[W.network.isin(N.network)&W.strength.gt(0)&W.row_role.eq('Plant')&W.column_role.eq('Pollinator')].merge(N[['network','latitude','longitude','author']],on='network')
W=W.rename(columns={'row_species':'plant','column_species':'visitor','latitude':'lat','longitude':'lon'})
W['rank']=W.visitor.map(S['rank']);W['plant_rank']=W.plant.map(S['rank']);W['family']=W.visitor.map(S.family);W['order']=W.visitor.map(S.order)
W['study']='WOL:'+W.author.fillna(W.network);W['dataset']='WOL';W['broad']=False;W['method']='matrix'
cols=['plant','visitor','family','rank','plant_rank','order','lat','lon','study','dataset','broad','method']
D=pd.concat([E[cols],W[cols]],ignore_index=True)
for c in ['plant','visitor','family','order','rank','plant_rank']:D[c]=norm(D[c])
D=D[D.plant.str.fullmatch('[a-z-]+ [a-z-]+')&D.plant_rank.eq('species')].merge(pd.read_csv('rewire_sites.csv'),on=['lat','lon'],how='left')
D=D[D.land.isin(['mainland','island'])]
D=classify(D)
D['resolved']=D['rank'].eq('species')&D.visitor.str.fullmatch('[a-z-]+ [a-z-]+')&D.guild.ne('unknown')
# combine repeated surveys at identical coordinates within same study and method, no duplicate links
D=D[['dataset','study','lat','lon','land','broad','method','plant','visitor','guild','resolved','family']].drop_duplicates()
D['reg']=np.select([D.lat.abs()<=23.44,D.lat.between(23.44,66.56),D.lat.lt(-23.44)],['T','N','S'],'H')
D['site']=D.study+'|'+D.lat.astype(str)+'|'+D.lon.astype(str)+'|'+D.method.fillna('unknown')
D.to_csv("private_functional_network_all.csv.gz",index=False)
print(D.groupby(["land","dataset"]).size())
