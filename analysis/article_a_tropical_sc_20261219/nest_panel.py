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
rows=[]
for group,t in traits.items():
 h=pd.read_csv('private_'+group+'.csv').dropna(subset=['species','speciesKey'])
 h=h[h.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+')]
 valid=h.groupby('species').speciesKey.nunique().eq(1)
 h=h[h.island_id.isin(z.index)&h.coordinateUncertaintyInMeters.between(0,1000)]
 b=pd.read_csv('private_main_'+group+'.csv')
 bv=b.groupby('species').speciesKey.nunique().eq(1)
 cut=np.quantile(list(t.values()),.75)
 names,sp=pd.factorize(b.species)
 keys=b.speciesKey.to_numpy()
 co=b.continent.to_numpy()
 tree=cKDTree(xyz(b.decimalLongitude,b.decimalLatitude))
 for k,j in anchors.items():
  a=h[h.island_id==k]
  counts=a.groupby('species').size()
  years=a.groupby('species').year.nunique()
  islandkeys=a.groupby('species').speciesKey.agg(set)
  for r in [500,1000]:
   idx=np.asarray(tree.query_ball_point(v[j],chord(r)),dtype=int)
   idx=idx[co[idx]==l[j]]
   freq=np.bincount(names[idx],minlength=len(sp))
   q=dict(zip(sp[freq>0],freq[freq>0]))
   mainlandkeys=set(keys[idx])
   for name in sorted(set(q)|set(counts.index)):
    known=name in t and valid.get(name,True) and bv.get(name,True)
    rows.append((k,r,group,name,counts.get(name,0),years.get(name,0),q.get(name,0),known,known and t[name]>=cut,bool(islandkeys.get(name,set()) & mainlandkeys),z.loc[k,'spatial_block']))
 print(group,len(rows),flush=True)
pd.DataFrame(rows,columns='id km family species island years main known long key_shared block'.split()).to_csv('private_nest.csv',index=False)
