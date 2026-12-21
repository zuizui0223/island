import pandas as pd,numpy as np,zipfile,shapefile,shapely as sh,hashlib,sys
from shapely.geometry import shape
from pathlib import Path
ids=set(pd.read_csv(Path(sys.argv[1])/'results/geography_20260924/corrected_geography_covariates.csv').island_id)
geoms={}
for rec in shapefile.Reader('GSHHS_h_L1.shp').iterShapeRecords():
 if rec.record[-1]<1:continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in ids:geoms[k]=g
print(len(geoms),flush=True)
names=np.array(list(geoms))
polys=np.array(list(geoms.values()))
sh.prepare(polys)
tree=sh.STRtree(polys)
for group in sys.argv[2:]:
 with open(group+'.zip','rb') as handle:
  assert hashlib.file_digest(handle,'sha256').hexdigest()=={'fly':'87e0f3fa67525677c4c4b8fdefbb9091fcc863eb94eef871550d233f6329c65e','apidae':'8e92256d40036b85915c91281de0d877f1b800362371b7281a013bf1b48bc6d8'}[group]
 with zipfile.ZipFile(group+'.zip') as z:
  file=next(x for x in z.namelist() if x=='occurrence.txt' or x.endswith('.csv'))
  cols='year species speciesKey family occurrenceStatus decimalLatitude decimalLongitude coordinateUncertaintyInMeters'.split()
  a=[];total=0
  for d in pd.read_csv(z.open(file),sep='\t',usecols=cols,quoting=3,chunksize=120000,low_memory=False):
   total+=len(d)
   for v in ['year','decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters']:d[v]=pd.to_numeric(d[v],errors='coerce')
   d=d[d.year.between(2010,2021)&d.family.eq({'fly':'Syrphidae','apidae':'Apidae'}[group])&d.occurrenceStatus.eq('PRESENT')].dropna(subset=['decimalLatitude','decimalLongitude'])
   x=d.decimalLongitude.values;y=d.decimalLatitude.values
   i,j=tree.query(sh.points(x,y))
   ok=sh.contains_xy(polys[j],x[i],y[i])
   assert len(np.unique(i[ok]))==ok.sum()
   a.append(d.iloc[i[ok]].assign(island_id=names[j[ok]]))
  print(group,total,flush=True)
  assert total=={'fly':1816834,'apidae':8062586}[group]
  v=pd.concat(a)
  v[['island_id','year','species','speciesKey','coordinateUncertaintyInMeters']].to_csv('private_'+group+'.csv',index=False)
  print(len(v),v.island_id.nunique(),flush=True)
