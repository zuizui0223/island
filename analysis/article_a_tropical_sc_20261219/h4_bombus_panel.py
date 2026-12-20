import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
from shapely.geometry import Point
from coast_records import land
p=pd.read_csv('private_macro_h4_panel.csv.gz').query("family=='apidae' and radius==1000 and mm==10").copy()
h=pd.read_csv('private_apidae.csv').dropna(subset=['species','speciesKey'])
h=h[h.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+') & h.year.between(2010,2021)&h.coordinateUncertaintyInMeters.between(0,1000)]
b=pd.read_csv('private_main_apidae.csv')
def xyz(lo,la):
 x,y=np.radians(lo),np.radians(la)
 return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
v=[];c=[]
for k,poly in land():
 for g in __import__('shapely').get_parts(poly):
  if g.geom_type!='Polygon':continue
  a=np.asarray(g.exterior.coords);v.append(xyz(a[:,0],a[:,1]));c.extend([k]*len(a))
v=np.vstack(v);c=np.array(c);coast=cKDTree(v);tree=cKDTree(xyz(b.decimalLongitude,b.decimalLatitude));co=b.continent.values;nn,sp=pd.factorize(b.species)
is_bomb=sp.str.startswith('Bombus ');out=[]
for a in p.itertuples():
 anchor=np.array([a.x,a.y,a.z]);k=coast.query(anchor)[1];assert np.linalg.norm(v[k]-anchor)<1e-6
 idx=np.array(tree.query_ball_point(anchor,2*np.sin(1000/12742.0176)),dtype=int);idx=idx[co[idx]==c[k]]
 m=np.bincount(nn[idx],minlength=len(sp));s=h[h.island_id.eq(a.id)].species.value_counts();n=min(m.sum(),s.sum())
 assert n>=10
 rm=hypergeom.sf(0,m.sum(),m[m>0],n);ri=hypergeom.sf(0,s.sum(),s,n)
 main_b=rm[is_bomb[m>0]].sum();isl_b=ri[s.index.str.startswith('Bombus ')].sum()
 out.append([a.id,a.region,main_b,isl_b,rm.sum(),ri.sum(),int(m[is_bomb].sum()>0),int(s.index.str.startswith('Bombus ').any())])
d=pd.DataFrame(out,columns='id region mainland_bombus island_bombus mainland_apidae island_apidae source_bombus island_recorded'.split())
d=d.merge(p[['id','draw','main_rec','isl_rec','x','y','z']],on='id');d.to_csv('private_h4_bombus_panel.csv',index=False)
print(d.groupby('region').agg(islands=('id','size'),source_bombus=('source_bombus','sum'),island_bombus=('island_recorded','sum'),source_mean=('mainland_bombus','mean'),island_mean=('island_bombus','mean')).to_string())
print(d[d.source_bombus>0].groupby('region').agg(islands=('id','size'),source_mean=('mainland_bombus','mean'),island_mean=('island_bombus','mean')).to_string())
