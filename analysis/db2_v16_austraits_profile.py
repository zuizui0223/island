import zipfile,glob,pandas as pd,collections as C,json,re
z=zipfile.ZipFile(glob.glob('run31/regional/files/austraits*')[0]);t=next(x for x in z.namelist() if x.endswith('/traits.csv'));c=C.Counter();w=[]
for d in pd.read_csv(z.open(t),chunksize=100000,dtype=str,encoding_errors='replace'):
 c.update(d.trait_name.value_counts().to_dict());q=d[d.trait_name.str.contains('floral|flower|corolla|petal|self|pollinat|mating|breeding|sexual|reproduct',case=False,regex=True,na=False)]
 w.append(q)
d=pd.concat(w,ignore_index=True);d.to_csv('run31/austraits_candidates.csv.gz',index=False)
print('total',sum(c.values()),'candidate rows',len(d),'taxa',d.taxon_name.nunique())
for k,v in d.groupby('trait_name'):
 print(k,len(v),v.taxon_name.nunique(),v.value.astype(str).value_counts().head(12).to_dict(),v.unit.astype(str).value_counts().head(5).to_dict())
