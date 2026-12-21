from coast_records import *
from trio_traits import traits
from scipy.spatial import cKDTree
from scipy.stats import hypergeom
def xyz(lon,lat):
 x,y=np.radians(lon),np.radians(lat)
 return np.column_stack([np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)])
def chord(r):return 2*np.sin(r/12742.0176)
z=pd.read_csv('private_trio_known.csv',index_col=0).query('minCount==3 and measured>=5')
assert len(z)==137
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
 h=h[h.island_id.isin(z.index)&h.coordinateUncertaintyInMeters.between(0,1000)&h.species.map(valid)&h.species.isin(t)]
 b=pd.read_csv('private_main_'+group+'.csv')
 bv=b.groupby('species').speciesKey.nunique().eq(1)
 b=b[b.species.isin(t)&b.species.map(bv)].reset_index(drop=True)
 cut=np.quantile(list(t.values()),.75)
 tree=cKDTree(xyz(b.decimalLongitude,b.decimalLatitude))
 for k,j in anchors.items():
  a=h.loc[h.island_id==k,'species'].value_counts()
  assert np.isclose((a.index.map(t)<cut).mean(),z.loc[k,group])
  for r in [500,1000]:
   d=b.iloc[tree.query_ball_point(v[j],chord(r))]
   q=d.loc[d.continent==l[j],'species'].value_counts()
   if q.empty:continue
   m=min(q.sum(),a.sum())
   def summary(x):
    length=x.index.map(t).to_numpy()
    long=length>=cut
    prob=hypergeom.sf(0,x.sum(),x.values,m)
    return [len(x),x.sum(),long.sum(),long.mean(),prob[long].sum(),prob.sum(),np.log(length).mean()]
   linked=q.index.isin(a.index)
   big=q.index.map(t)>=cut
   # Each name has inclusion probability 1 on the smaller, fully drawn side.
   def inclusion(counts):
    probs=hypergeom.sf(0,counts.sum(),counts.values,m)
    return pd.Series(probs,index=counts.index)
   shared=inclusion(q).mul(inclusion(a),fill_value=0)
   matched=shared[shared.index.map(t)>=cut].sum()
   rows.append([k,r,group,*v[j],*summary(q),*summary(a),m,(linked&big).sum(),(linked&~big).sum(),matched,shared.sum()-matched])
st='n rec long share rareLong rareTotal logLen'.split()
df=pd.DataFrame(rows,columns=['id','radius','group','x','y','z']+[p+'_'+s for p in ['main','isl'] for s in st]+['draw','sharedLong','sharedShort','matchedLong','matchedShort'])
df.to_csv('private_supply.csv',index=False)
for radius,b in df.groupby('radius'):
 g=b.groupby('id')
 mask=(g.size()==3)&(g.main_long.min()>=1)&(g.main_long.sum()>=5)&(g.main_rec.sum()>=50)
 print(radius,g.ngroups,mask.sum(),(mask&(z.perGroup>=2)).sum(),g.main_long.sum()[mask].describe())
