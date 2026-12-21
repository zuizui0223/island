from pathlib import Path
import shapefile,shapely as sh,hashlib,pandas as pd,numpy as np,sys
from shapely.geometry import shape
assert hashlib.sha256(Path('hist.zip').read_bytes()).hexdigest()=='f163be6bc051ab6f582d571258e9f0473dfdc3ee452fa5d598f386d1f1e1b5ca'
d=pd.read_csv('hist.zip',sep='\t',quoting=3,usecols='year species speciesKey family occurrenceStatus decimalLatitude decimalLongitude coordinateUncertaintyInMeters'.split(),low_memory=False)
d=d[d.year.between(2010,2021)&d.family.eq('Sphingidae')&d.occurrenceStatus.eq('PRESENT')].dropna(subset=['decimalLatitude','decimalLongitude'])
t=pd.read_csv('feeding_proboscis_cc0.csv').set_index('species').proboscis_mm
print(len(d),t.describe(),flush=True)
d['mm']=d.species.map(t)
ids=set(pd.read_csv(Path(sys.argv[1])/'results/geography_20260924/corrected_geography_covariates.csv').island_id)
pts=sh.points(d.decimalLongitude,d.decimalLatitude)
tree=sh.STRtree(pts)
frames=[]
for rec in shapefile.Reader('GSHHS_h_L1.shp').iterShapeRecords():
 if rec.record[-1]<1:continue
 x1,y1,x2,y2=rec.shape.bbox
 if not len(tree.query(sh.box(x1,y1,x2,y2))):continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in ids:
  i=tree.query(g,predicate='contains')
  if len(i):frames.append(d.iloc[i].assign(island_id=k))
z=pd.concat(frames)
assert z.index.is_unique
z[['island_id','year','species','speciesKey','mm','coordinateUncertaintyInMeters']].to_csv('private_moth.csv',index=False)
print(len(z),z.island_id.nunique(),z.dropna(subset=['mm']).island_id.nunique())
