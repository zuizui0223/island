from coast_records import *
from trio_traits import traits
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
def xyz(lon,lat):
 x,y=np.radians(lon),np.radians(lat)
 return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
def chord(r):return 2*np.sin(r/12742.0176)
z=pd.read_csv('private_trio_known.csv',index_col=0).join(pd.read_csv(Path(sys.argv[1])/'results/geography_20260924/corrected_geography_covariates.csv',index_col=0)[['analysis_regime','spatial_block']])
z=z.query("analysis_regime=='northern_midlatitude' and groups==3")
v=[];l=[]
for c,p in land():
 for g in sh.get_parts(p):
  if g.geom_type!='Polygon':continue
  a=np.asarray(g.exterior.coords)
  v.append(xyz(a[:,0],a[:,1]))
  l.extend([c]*len(a))
v=np.vstack(v);l=np.array(l)
T=cKDTree(v)
anchors={}
for rec in s.iterShapeRecords():
 if rec.record[-1]<1:continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in z.index:
  p=g.representative_point()
  anchors[k]=T.query(xyz(p.x,p.y))[1][0]
assert set(anchors)==set(z.index)
pd.DataFrame({k:v[j] for k,j in anchors.items()},index=['x','y','z']).T.to_csv('private_anchors.csv')
