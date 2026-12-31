"""Build public GSHHG sampling polygons; no plant records in export."""
from coast_records import *
from scipy.spatial import cKDTree
from shapely.geometry import Polygon
from shapely.geometry.polygon import orient
p=pd.read_csv('private_macro_h4_panel.csv.gz').query("family=='apidae' and radius==1000 and mm==10").copy()
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id')
p=p.join(cov[['distance_to_continent_km','area_km2','spatial_block','climate_pc1','climate_pc2','climate_pc3','climate_pc4']],on='id')
def xyz(lo,la):
 x,y=np.radians(lo),np.radians(la);return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
polys=list(land());v=[];c=[]
for k,poly in polys:
 for g in sh.get_parts(poly):
  if g.geom_type!='Polygon':continue
  a=np.asarray(g.exterior.coords);v.append(xyz(a[:,0],a[:,1]));c.extend([k]*len(a))
v=np.vstack(v);c=np.array(c);tree=cKDTree(v)
# All non-N and random 20 per Northern isolation quartile, outcome blind.
rng=np.random.default_rng(20261220);N=p[p.region.eq('northern_midlatitude')].sort_values('id')
p=pd.concat([p[~p.region.eq('northern_midlatitude')]]+[g.sample(n=min(len(g),20),random_state=int(rng.integers(2**31))) for _,g in N.groupby(pd.qcut(N.distance_to_continent_km,4),observed=True)])
wanted=set(p.id);geoms={}
for rec in s.iterShapeRecords():
 if rec.record[-1]<1:continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in wanted:geoms[k]=g
 if len(geoms)==len(wanted):break
def compact(g):
 parts=[x for x in sh.get_parts(g) if x.geom_type=='Polygon']
 if not parts:return None
 best=max(parts,key=lambda x:x.area)
 if best.area/g.area<.90:return None
 for tol in [0,.0001,.0005,.001,.002,.005,.01,.02,.04,.08,.16,.32]:
  x=Polygon(best.exterior).simplify(tol,preserve_topology=True)
  if x.geom_type=='Polygon' and len(x.exterior.coords)<=180 and x.intersection(g).area/x.union(g).area>=.90 and len(x.interiors)==0:
   return sh.to_wkt(orient(x,sign=1),rounding_precision=5)
 return None
out=[];reject=[]
for a in p.itertuples():
 g=geoms[a.id];anchor=np.array([a.x,a.y,a.z]);i=tree.query(anchor)[1]
 assert np.linalg.norm(v[i]-anchor)<1e-6
 lon=np.arctan2(a.y,a.x);lat=np.arcsin(a.z);b=np.linspace(0,2*np.pi,145);d=1000/6371.0088
 la=np.arcsin(np.sin(lat)*np.cos(d)+np.cos(lat)*np.sin(d)*np.cos(b))
 lo=lon+np.arctan2(np.sin(b)*np.sin(d)*np.cos(lat),np.cos(d)-np.sin(lat)*np.sin(la))
 if np.any(abs(lo)>np.pi) or g.bounds[2]-g.bounds[0]>180:
  reject.append((a.id,'dateline'));continue
 circle=Polygon(np.column_stack([np.degrees(lo),np.degrees(la)]))
 poly=sh.union_all([x for k,x in polys if k==c[i]])
 m=poly.intersection(circle)
 iw,mw=compact(g),compact(m)
 if iw is None or mw is None:reject.append((a.id,'polygon fidelity'));continue
 out.append(dict(id=a.id,region=a.region,distance=a.distance_to_continent_km,area=a.area_km2,block=a.spatial_block,x=a.x,y=a.y,z=a.z,**{f'climate_pc{j}':getattr(a,f'climate_pc{j}') for j in range(1,5)},island=iw,mainland=mw))
pd.DataFrame(out).to_csv('h4_dispersal_polygons.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(reject,columns=['id','reason']).to_csv('h4_dispersal_rejected.csv',index=False)
print('included',len(out),pd.DataFrame(out).region.value_counts().to_dict(),'excluded',len(reject))
