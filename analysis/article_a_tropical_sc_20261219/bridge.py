"""Run in the PR analysis directory with the authorized archive root as argument."""
from pathlib import Path
import hashlib,sys,zipfile,math
import numpy as np,pandas as pd
from scipy.stats import t, norm
from wp import tree,ancestry
from guilds import bee
root=Path(sys.argv[1])
def digest(file):return hashlib.sha256(Path(file).read_bytes()).hexdigest()
assert digest('GloPL.csv')=='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
assert digest('wol.zip')=='0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6'
def name(x):return x.str.replace('_',' ',regex=False).str.strip().str.lower().str.replace(r'\s+',' ',regex=True)
with zipfile.ZipFile('wol.zip') as z:
 e=pd.read_csv(z.open('interactions.csv'));meta=pd.read_csv(z.open('networks.csv'));sp=pd.read_csv(z.open('species.csv'))
e=e[(e.row_role=='Plant')&(e.column_role=='Pollinator')&(e.strength>0)].merge(sp,left_on='column_species',right_on='species',how='left',validate='m:1')
e['plant']=name(e.row_species)
e=e.drop_duplicates(['plant','network','column_species'])
def guild(row):
 if row.kingdom!='Animals':return None
 f=row.family;o=row.order
 if o=='Hymenoptera' and pd.notna(f):return 'bee' if f in bee else 'other_hym'
 if o=='Diptera' and pd.notna(f):return 'hover' if f=='Syrphidae' else 'other_fly'
 if o=='Lepidoptera' and pd.notna(f):return 'butterfly' if f in 'Hesperiidae Nymphalidae Lycaenidae Riodinidae Papilionidae Pieridae Hedylidae'.split() else 'moth'
 if o=='Coleoptera':return 'beetle'
 if o in 'Apodiformes Passeriformes Psittaciformes Columbiformes Piciformes Cuculiformes'.split():return 'bird'
 if o in 'Hemiptera Heteroptera Thysanoptera Neuroptera Orthoptera'.split():return 'minor'
e['guild']=e.apply(guild,axis=1)
def rare(c,n,k):
 if n<k:return np.nan
 return sum(1-math.comb(n-int(j),k)/math.comb(n,k) for j in c if j)
def diversity(edges,field):
 g=edges.dropna(subset=[field]).groupby(['plant','network',field]).size().unstack(fill_value=0)
 n=g.sum(axis=1)
 return pd.DataFrame(dict(degree=n,rich=(g>0).sum(axis=1),pair=1-(g*(g-1)).sum(axis=1)/(n*(n-1)).replace(0,np.nan),
  rare3=[rare(c,int(j),3) for c,j in zip(g.values,n)],rare5=[rare(c,int(j),5) for c,j in zip(g.values,n)])).reset_index()
v=diversity(e,'guild')
v['pair_order']=diversity(e[e.guild.notna()],'order').set_index(['plant','network']).pair.reindex(pd.MultiIndex.from_frame(v[['plant','network']])).values
v['logDegree']=np.log(v.degree)
v=v.merge(meta[['network','latitude','longitude','doi']],on='network',validate='m:1')
p=pd.read_csv('GloPL.csv',encoding='latin1')
p['plant']=name(p.Species_accepted_names)
p['study']=p.DOI.fillna(p.Author+'|'+p.Year.astype(str))
p['site']=p.Latitude.astype(str)+'|'+p.Longitude.astype(str)
p['method']=p.PL_Effect_Size_Type1.fillna('unknown')+'_'+p.Level_of_Supplementation.fillna('unknown')
p['pl']=p.PL_Effect_Size
p=p[np.isfinite(p.pl)&p.plant.notna()]
sup=p[p.PL_Effect_Size_Type2=='Sup'].copy()
tips,par=tree('WP')
def clade(x):
 if x not in tips:return None
 a=ancestry(tips[x],par)
 return max((i for i in a if a[i]<=20),key=a.get)
def traits(scope):
 d=pd.read_csv(root/'work/traitwise/source/snapshot'/('chapter1_trait_state_audit_'+scope+'.csv.gz'))
 d=d[d.resolved_for_primary].pivot(index='accepted_species',columns='trait_name',values='canonical_signature')
 d.index=name(d.index)
 q=pd.DataFrame(index=d.index)
 q['depth']=d.tube_depth_class.map({'absent_or_open':0,'shallow':0,'absent_or_open|shallow':0,'intermediate':1,'deep':2})
 if scope=='direct':q['tube_only']=q.depth.where(d.tube_depth_class.isin(['shallow','intermediate','deep'])).map({0:1,1:0,2:0})
 q['short']=q.depth.map({0:1,1:0,2:0})
 q['strict']=q.depth.map({0:1,2:0})
 q['gradient']=1-q.depth/2
 q['auto']=d.autonomous_selfing_capacity.map({'autonomous':1,'delayed':1,'absent':0})
 q['radial']=d.floral_symmetry.map({'actinomorphic':1,'zygomorphic':0})
 return q
a=traits('all')
plants=v.groupby('plant')[['pair','degree','rare3','rich','logDegree']].mean()
def cells(x):
 return x.groupby(['plant','study','site','method'],as_index=False).pl.mean()
def species(x):
 return cells(x).groupby(['plant','study','site']).pl.mean().groupby(level=[0,1]).mean().groupby(level=0).mean().rename('pl')
def overlap():
 h=v.merge(sup[['plant','Latitude','Longitude','DOI','study','site']].drop_duplicates(),on='plant').join(a,on='plant')
 lat,lon,la,lo=[np.radians(h[x]) for x in ['latitude','longitude','Latitude','Longitude']]
 h['km']=12742*np.arcsin(np.sqrt(np.clip(np.sin((la-lat)/2)**2+np.cos(lat)*np.cos(la)*np.sin((lo-lon)/2)**2,0,1)))
 h['same_doi']=h.doi.notna()&h.DOI.notna()&(h.doi.astype('string').str.lower()==h.DOI.str.lower())
 rows=[]
 for group,j in [('all',h),('depth',h.dropna(subset=['depth'])),('depth_pair',h.dropna(subset=['depth','pair']))]:
  for k in [0.001,1,10,50,100,500,np.inf]:
   z=j[j.km<=k]
   rows.append([group,k,z.plant.nunique(),z.network.nunique(),z.study.nunique(),z.loc[z.same_doi,'plant'].nunique()])
 pd.DataFrame(rows,columns='subset km species networks studies doi_species'.split()).to_csv('bridge_overlap.csv',index=False)
overlap()
if __name__=='__main__':
 print(v.shape, v.plant.nunique(),e.guild.notna().sum(),len(e))
 for z in [v,v.dropna(subset=['pair']),v.dropna(subset=['rare5']),sup,p]:
  w=z.join(a,on='plant');print(w.groupby('depth').plant.agg(['size','nunique']))
 print(pd.read_csv('bridge_overlap.csv').to_string(index=False))
