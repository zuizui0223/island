"""BeeBDC v11, published 2024-02-15 cleaned archive; point-in-polygon observed richness.
The dataset is not a native species checklist; no unobserved zero, no inference of nativity.
"""
import pathlib as P,sys,requests,hashlib,zipfile,json,collections as C,re
import numpy as np,pandas as pd,geopandas as gpd
from scipy.special import gammaln
W=P.Path(sys.argv[1]);W.mkdir(parents=True,exist_ok=True);R={}
def save(): (W/'receipt.json').write_text(json.dumps(R,indent=2,default=str)+'\n')
def field(names,opts):
 for x in opts:
  if x.casefold() in names:return names[x.casefold()]
 raise ValueError('missing column among '+str(opts))
def comb_log(n,k):return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def rare(count,m):
 n=sum(count)
 if n<m:return None
 q=np.array(count,dtype=float);a=n-q;z=np.zeros(len(q));ok=a>=m;z[ok]=np.exp(comb_log(a[ok],m)-comb_log(n,m));return float(np.sum(1-z))
try:
 meta=requests.get('https://api.figshare.com/v2/articles/21709757/versions/11',timeout=90);meta.raise_for_status();meta=meta.json();x=next(x for x in meta['files'] if x['name']=='05_cleaned_database_2024-02-15.csv.zip');expected='bbbae5245bcb69eebb49e12346caefeb';url=x.get('downloadUrl') or x.get('download_url');f=W/'bee.zip';h=hashlib.md5();n=0
 with requests.get(url,stream=True,timeout=(30,180)) as r:
  r.raise_for_status()
  with f.open('wb') as o:
   for b in r.iter_content(1024*1024):h.update(b);o.write(b);n+=len(b)
 assert n==546884574 and h.hexdigest()==expected;R.update(doi=meta.get('doi'),bytes=n,md5=h.hexdigest());save()
 sys.path.insert(0,str(P.Path('scripts').resolve()));from hawkmoth_global_gbif_collect import polygons
 geo=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});assert hashlib.sha256(P.Path('results/geography_20260924/corrected_geography_covariates.csv').read_bytes()).hexdigest()=='08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7';ids=set(P.Path('config/db2_frozen_h1_islands.txt').read_text().splitlines());assert len(ids)==4379
 (W/'gshhg').mkdir(exist_ok=True);islands,ta=polygons(geo,W/'gshhg');assert ta['exact_polygon_ids']==8264;islands=islands[islands.island_id.isin(ids)].copy();assert len(islands)==4379;R['target_geography']=ta;save()
 A={k:C.defaultdict(C.Counter) for k in ['known_precision','including_unknown_precision']};flow=C.Counter();sources=C.Counter()
 with zipfile.ZipFile(f) as z:
  member=next(i for i in z.infolist() if i.filename=='05_cleaned_database_2024-02-15.csv');
  with z.open(member) as inp: head=list(pd.read_csv(inp,nrows=0,encoding='utf-8-sig',encoding_errors='surrogateescape').columns)
  R['columns']=head;save();names={x.casefold():x for x in head};lat=field(names,['decimalLatitude']);lon=field(names,['decimalLongitude']);sp=field(names,['scientificName','species']);year=field(names,['year']);prec=field(names,['coordinateUncertaintyInMeters']);source=next((names[k] for k in ['datasource','datasetname','datasetkey','source'] if k in names),None);R['chosen_fields']={'species':sp,'lat':lat,'lon':lon,'year':year,'precision':prec,'source':source};save();cols=[lat,lon,sp,year,prec]+([source] if source else [])
  with z.open(member) as inp:
   for d in pd.read_csv(inp,usecols=cols,dtype=str,encoding='utf-8-sig',encoding_errors='surrogateescape',chunksize=100000,low_memory=False):
    flow['raw']+=len(d)
    for k in [lat,lon,year,prec]:d[k]=pd.to_numeric(d[k],errors='coerce')
    # The source is cleaned and deduplicated. Require exact binomial label; no genus-only counts or trinomial splitting.
    d[sp]=d[sp].str.strip();d=d[d[sp].str.fullmatch(r'[A-Z][A-Za-z-]+ [a-z][A-Za-z-]+',na=False)&d[lat].between(-90,90)&d[lon].between(-180,180)&d[year].between(2010,2023)&(d[prec].isna()|d[prec].between(0,1000))];d=d[~(d[lat].eq(0)&d[lon].eq(0))];flow['eligible']+=len(d)
    if d.empty:continue
    d=gpd.GeoDataFrame(d,geometry=gpd.points_from_xy(d[lon],d[lat]),crs=4326);j=gpd.sjoin(d,islands[['island_id','geometry']],predicate='within',how='inner');amb=j.index.duplicated(keep=False);flow['ambiguous']+=int(amb.sum());j=j[~amb];flow['assigned']+=len(j)
    if source:sources.update(j[source].fillna('missing').value_counts().to_dict())
    for scope in A:
     q=j if scope=='including_unknown_precision' else j[j[prec].notna()]
     for i,v in q.groupby('island_id'):A[scope][i].update(v[sp].value_counts().to_dict())
    if flow['raw']%1000000==0:print(dict(flow),flush=True)
 rows=[]
 for scope,m in A.items():
  for i,c in m.items():
   n=sum(c.values());rows.append(dict(scope=scope,island_id=i,records=n,observed_richness=len(c),coverage_diagnostic=1-sum(v==1 for v in c.values())/n,rarefied50=rare(list(c.values()),50),rarefied100=rare(list(c.values()),100)))
 d=pd.DataFrame(rows);d.to_csv(W/'bee_observed_richness.csv',index=False);R['flow']=dict(flow);R['source_counts']=dict(sources);R['summary']=[dict(scope=s,islands=len(v),ge50=int(v.records.ge(50).sum()),ge100=int(v.records.ge(100).sum())) for s,v in d.groupby('scope')];R['status']='observed_richness_ready';save()
except Exception as e:R['error']=str(e)[:500];R['status']='blocked';save();raise
