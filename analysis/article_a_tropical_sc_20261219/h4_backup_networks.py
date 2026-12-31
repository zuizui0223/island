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
D=D[['dataset','study','lat','lon','land','broad','method','plant','visitor','guild','resolved']].drop_duplicates()
D['reg']=np.select([D.lat.abs()<=23.44,D.lat.between(23.44,66.56),D.lat.lt(-23.44)],['T','N','S'],'H')
D['site']=D.study+'|'+D.lat.astype(str)+'|'+D.lon.astype(str)+'|'+D.method.fillna('unknown')
coverage=D.groupby(['site','plant']).resolved.mean()
seen=D[D.resolved].copy()
# drop taxonomically conflicting labels at same site, not classified as missing visitor
valid=seen.groupby(['site','visitor']).guild.nunique().eq(1);seen=seen[valid.reindex(pd.MultiIndex.from_frame(seen[['site','visitor']])).to_numpy()]
cnt=seen.groupby(['site','plant','guild']).visitor.nunique().unstack(fill_value=0)
for g in ['bee','butterfly','bird']:
 if g not in cnt:cnt[g]=0
data=cnt.reset_index().merge(D[['site','dataset','study','lat','lon','land','broad','reg']].drop_duplicates('site'),on='site')
data['coverage']=coverage.reindex(pd.MultiIndex.from_frame(data[['site','plant']])).to_numpy()
data['total']=cnt.sum(axis=1).to_numpy();data['alt']=data.butterfly+data.bird;data['other']=data.total-data.bee-data.alt
data['sites_guilds']=seen.groupby('site').guild.nunique().reindex(data.site).to_numpy()
# exact rarefaction of k distinct visitor species, conditional >=1 bee link; neither abundance nor effectiveness
def p0(n,c,k):return hypergeom.pmf(0,n,c,k)
for k in [2,3,5]:
 n=data.total; b=data.bee; q=data.alt; o=data.other
 pb=1-p0(n,b,k)
 data[f'backup{k}']=1-(p0(n,q,k)-p0(n,q+b,k))/pb
 data[f'any{k}']=1-(p0(n,n-b,k)-p0(n,n,k))/pb
 data[f'butter{k}']=1-(p0(n,data.butterfly,k)-p0(n,data.butterfly+b,k))/pb
 data[f'bird{k}']=1-(p0(n,data.bird,k)-p0(n,data.bird+b,k))/pb
 # exclusively rescued by butterflies/birds, without other alternative
 data[f'unique{k}']=(p0(n,o,k)-p0(n,o+b,k)-p0(n,o+q,k)+p0(n,n,k))/pb
data['backup0']=data.alt.gt(0).astype(float);data['any0']=data.total.gt(data.bee).astype(float);data['butter0']=data.butterfly.gt(0).astype(float);data['bird0']=data.bird.gt(0).astype(float);data['unique0']=(data.alt.gt(0)&data.other.eq(0)).astype(float)
data=data[data.bee.gt(0)&data.coverage.ge(.5)].copy()
data.to_csv('private_backup_plant_site.csv.gz',index=False)
# summary by study, first average plants within site, then sites within study/region/land. EU and WOL not pooled for global test.
out=[];studyrows=[]
for tag,ds,cv,k,broad0 in [('wol_full','WOL',.5,0,False),('wol_pair2','WOL',.5,2,False),('wol_pair3','WOL',.5,3,False),('wol_strict','WOL',.8,2,False),('eu_pair2','EU',.5,2,True),('eu_full','EU',.5,0,True)]:
 h=data[data.dataset.eq(ds)&data.coverage.ge(cv)&data.total.ge(k)&data.sites_guilds.ge(2)]
 if broad0:h=h[h.broad]
 h=h.copy()
 metrics=[x+str(k) for x in ['backup','any','butter','bird','unique']]
 # no study with <3 eligible bee plants at each site
 h=h[h.groupby('site').plant.transform('nunique').ge(3)]
 if h.empty:continue
 for (reg,land),g in h.groupby(['reg','land']):
  a=g.groupby(['study','site'])[metrics].mean().groupby('study').mean()
  out.append([tag,reg,land,len(g),g.plant.nunique(),g.site.nunique(),len(a),*a.mean().values,*a.std(ddof=1).values])
  for j,x in a.iterrows():studyrows.append([tag,reg,land,j,*x.values])
pd.DataFrame(out,columns='tag region land plant_site_cells plants sites studies backup any butterfly bird unique sd_backup sd_any sd_butterfly sd_bird sd_unique'.split()).to_csv('h4_backup_network_support.csv',index=False)
pd.DataFrame(studyrows,columns='tag region land study backup any butterfly bird unique'.split()).to_csv('h4_backup_network_study.csv',index=False)
print(pd.DataFrame(out,columns='tag region land plant_site_cells plants sites studies backup any butterfly bird unique sd_backup sd_any sd_butterfly sd_bird sd_unique'.split()).to_string(index=False))
