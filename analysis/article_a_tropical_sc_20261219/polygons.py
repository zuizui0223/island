import shapefile,shapely as sh, hashlib,pandas as pd,json
from shapely.geometry import shape
r=shapefile.Reader('GSHHS_h_L1.shp')
ids=set(pd.read_csv('private_all.csv').island_id)|set(pd.read_csv('private_direct.csv').island_id)
data={}
for rec in r.iterShapeRecords():
 if rec.shape.bbox[1]>-23 or rec.record[-1]<1:continue
 g=sh.make_valid(sh.make_valid(sh.union_all([shape(rec.shape.__geo_interface__)])))
 k='gshhg_2.3.7_h_'+hashlib.sha256(g.wkb).hexdigest()[:20]
 if k in ids:data[k]=g.wkb_hex
print(len(data),len(ids))
json.dump(data,open('geo.json','w'))
assert set(data)==ids and len(ids)==188
