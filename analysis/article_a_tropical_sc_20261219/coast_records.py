from pathlib import Path
import pandas as pd,numpy as np,shapefile,shapely as sh,zipfile,hashlib,sys
from shapely.geometry import shape
s=shapefile.Reader('GSHHS_h_L1.shp')
def land():
 for i in range(6):
  c=s.record(i)[4]
  assert c in [0,1,2,3,6]
  yield c,sh.make_valid(shape(s.shape(i).__geo_interface__))
if __name__=='__main__':
 polys=list(land())
 for c,p in polys:sh.prepare(p)
 for group in sys.argv[1:]:
  path='hist.zip' if group=='moth' else group+'.zip'
  with open(path,'rb') as f:
   assert hashlib.file_digest(f,'sha256').hexdigest()=={'moth':'f163be6bc051ab6f582d571258e9f0473dfdc3ee452fa5d598f386d1f1e1b5ca','fly':'87e0f3fa67525677c4c4b8fdefbb9091fcc863eb94eef871550d233f6329c65e','apidae':'8e92256d40036b85915c91281de0d877f1b800362371b7281a013bf1b48bc6d8'}[group]
  with zipfile.ZipFile(path) as z:
   file=next(x for x in z.namelist() if x=='occurrence.txt' or x.endswith('.csv'))
   cols='year species speciesKey family occurrenceStatus decimalLatitude decimalLongitude coordinateUncertaintyInMeters'.split()
   a=[]
   for d in pd.read_csv(z.open(file),sep='\t',usecols=cols,quoting=3,chunksize=120000,low_memory=False):
    d=d[d.year.between(2010,2021)&d.family.eq({'fly':'Syrphidae','apidae':'Apidae','moth':'Sphingidae'}[group])&d.occurrenceStatus.eq('PRESENT')&d.coordinateUncertaintyInMeters.between(0,1000)].dropna(subset=['decimalLatitude','decimalLongitude','species','speciesKey'])
    d=d[d.species.str.fullmatch('[A-Z][a-z-]+ [a-z-]+')]
    for c,p in polys:
     keep=sh.contains_xy(p,d.decimalLongitude.values,d.decimalLatitude.values)
     if keep.any():a.append(d.loc[keep,['species','speciesKey','decimalLatitude','decimalLongitude']].assign(continent=c))
   v=pd.concat(a)
   v.to_csv('private_main_'+group+'.csv',index=False)
   print(group,len(v),flush=True)
