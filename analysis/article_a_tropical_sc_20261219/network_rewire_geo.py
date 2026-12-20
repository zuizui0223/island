"""Public study coordinates classified against the same GSHHG coastline layer."""
import pandas as pd,numpy as np,zipfile,shapefile,shapely as sh
from shapely.geometry import shape,Point
from coast_records import land
e=pd.read_csv('rodger_eupp.csv.gz',encoding='latin1',usecols=['Latitude','Longitude','Study_id','Network_id','Sampling_method'])
e=e.rename(columns={'Latitude':'lat','Longitude':'lon','Study_id':'study','Network_id':'network'})
w=pd.read_csv(zipfile.ZipFile('mainland_wol.zip').open('networks.csv')).query("interaction_type=='Pollination'").rename(columns={'latitude':'lat','longitude':'lon','author':'study'})
coords=pd.concat([e[['lat','lon']],w[['lat','lon']]]).dropna().drop_duplicates().reset_index(drop=True)
x=coords.lon.values;y=coords.lat.values
cl=np.full(len(coords),'unclassified',dtype='<U12');area=np.full(len(coords),np.nan)
for c,p in land():
 q=sh.contains_xy(p,x,y);cl[q]='mainland'
todo=np.flatnonzero(cl=='unclassified');xx=x[todo];yy=y[todo]
reader=shapefile.Reader('GSHHS_h_L1.shp')
for i,s in enumerate(reader.iterShapes()):
 if i<6:continue
 a,b,c,d=s.bbox
 k=np.where((xx>=a)&(xx<=c)&(yy>=b)&(yy<=d))[0]
 if not len(k):continue
 p=sh.make_valid(shape(s.__geo_interface__));q=sh.contains_xy(p,xx[k],yy[k])
 cl[todo[k[q]]]='island'
coords['land']=cl
coords.to_csv('rewire_sites.csv',index=False)
print(coords.land.value_counts())
for a in [e,w]:
 a=a.merge(coords,on=['lat','lon'],how='left');print(a.groupby('land').study.nunique());print(a[a.land.eq('island')].groupby('study').size().sort_values(ascending=False).head(30))
