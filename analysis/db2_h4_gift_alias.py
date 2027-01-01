"""Outcome-blind source intake, public API only. No native status inferred from bee occurrences."""
import argparse,json,hashlib,pathlib,re,zipfile,collections,time,os
import requests,pandas as pd,numpy as np,geopandas as gpd
from concurrent.futures import ThreadPoolExecutor
from shapely import make_valid
p=argparse.ArgumentParser();p.add_argument('mode',choices=['gift','bee']);p.add_argument('work',type=pathlib.Path);a=p.parse_args();W=a.work;W.mkdir(parents=True,exist_ok=True)
R={};BASE='https://gift.uni-goettingen.de/api/extended/index3.2.php';ROOT='https://gift.uni-goettingen.de/geojson/geojson_smaller3.2/'
def get(url,params=None,timeout=120):
 for i in range(3):
  try:
   r=requests.get(url,params=params,timeout=timeout);r.raise_for_status();return r
  except requests.RequestException:
   if i==2:raise
   time.sleep(2**i)
def api(query,**kwargs):return get(BASE,{'query':query,**kwargs}).json()
def frame(v):
 if isinstance(v,list):return pd.DataFrame(v)
 if isinstance(v,dict):
  if 'data' in v:return frame(v['data'])
  return pd.DataFrame(v)
 raise ValueError('unexpected JSON table')
def profile(d):return dict(rows=len(d),columns=list(d.columns),small_values={str(c):d[c].fillna('<NA>').astype(str).value_counts().to_dict() for c in d if d[c].nunique(dropna=True)<=15})
def save(): (W/'receipt.json').write_text(json.dumps(R,indent=2,default=str)+'\n')
def download(url,path,max_bytes,expected=None):
 h=hashlib.md5();n=0
 with requests.get(url,stream=True,timeout=(30,180)) as r:
  r.raise_for_status()
  with path.open('wb') as f:
   for b in r.iter_content(1024*1024):
    n+=len(b)
    if n>max_bytes:raise ValueError('download budget exceeded')
    h.update(b);f.write(b)
 if expected and h.hexdigest()!=expected:raise ValueError('MD5 mismatch')
 return dict(bytes=n,md5=h.hexdigest())
def figshare(id):
 m=get(f'https://api.figshare.com/v2/articles/{id}').json();return {k:m.get(k) for k in ['id','title','doi','version','license','files','url_public_html']}
def gift():
 try:R['gift_figshare']=figshare(24448108)
 except Exception as e:R['gift_figshare']={'error':str(e)}
 save()
 for q in ['versions','regions','lists','taxonomy']:
  try:
   d=frame(api(q));R[q]=profile(d);d.to_csv(W/(q+'.csv'),index=False);save()
  except Exception as e:R[q]={'error':str(e)[:300]};save()
 if any('error' in R[x] for x in ['regions','lists','taxonomy']):return
 # Reconstruct original geographic IDs by existing code; use the original checklist geometry as an additional exact match.
 import sys;sys.path.insert(0,str(pathlib.Path('scripts').resolve()))
 from marshall_bee_flora_overlap import pairs,strict_unique,read_public_csv,audit_tables
 from marshall_island_bee_intake import extract
 from hawkmoth_global_gbif_collect import polygons
 geo=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str});assert hashlib.sha256(pathlib.Path('results/geography_20260924/corrected_geography_covariates.csv').read_bytes()).hexdigest()=='08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7'
 m=get('https://zenodo.org/api/records/23222636').json();f=next(x for x in m['files'] if x['key']=='Data.zip');z=W/'Marshall.zip';download(f['links']['self'],z,300_000_000);assert hashlib.sha256(z.read_bytes()).hexdigest()=='76c05d284c6c2b7d6766f6f779b5e5746baab8d5c2da45725422251ac9e1224f';extract(z,W/'marshall');fs=list((W/'marshall').rglob('*'));R['marshall_files']=[str(x.relative_to(W)) for x in fs if x.is_file()];save()
 # Explicitly identify data tables by required columns, not positional assumptions.
 models=[];checks=[]
 for f in fs:
  if f.suffix.lower()!='.csv':continue
  try:d,_=read_public_csv(f)
  except Exception:continue
  if {'OBJECTID_1','FinalRichNat','coverage_adj','n_records','Cov','IslandName'}<=set(d):models.append(d)
  if {'OBJECTID_1','Corrected','full_name','NonNative','Uncertain','IslandName'}<=set(d):checks.append(d)
 assert len(models)==len(checks)==1,(len(models),len(checks))
 shapes=[gpd.read_file(f) for f in fs if f.suffix.lower()=='.shp'];shapes=[x for x in shapes if 'OBJECTID_1' in x and len(x)==309];assert len(shapes)==1;g=shapes[0];m,_=audit_tables(g,checks[0],models[0]);(W/'gshhg').mkdir(exist_ok=True);target,ta=polygons(geo,W/'gshhg');assert ta['exact_polygon_ids']==8264
 match=strict_unique(pairs(g,target),.9,g).merge(m[m.model_eligible][['sid','IslandName','FinalRichNat','coverage_adj','n_records']],on='sid',validate='one_to_one');assert len(match)==225,len(match)
 match.to_csv(W/'marshall_match.csv',index=False);target=target[target.island_id.isin(match.island_id)].copy();target.to_file(W/'target.gpkg',driver='GPKG');R['marshall_matched']=len(match);save()
 # Candidate names are exact normalized strings only; geometry must corroborate. No fuzzy/fallback assignment.
 reg=pd.read_csv(W/'regions.csv',dtype=str);lists=pd.read_csv(W/'lists.csv',dtype=str);tax=pd.read_csv(W/'taxonomy.csv',dtype=str)
 def norm(x):return re.sub(r'[^\w]+',' ',str(x).casefold()).strip()
 assert {'entity_ID','geo_entity','entity_class'}<=set(reg);reg['norm']=reg.geo_entity.map(norm);names=set(match.IslandName.map(norm));# Expand name candidates without changing geometric match acceptance or looking at trait outcomes.
 import unicodedata
 def alias(x):
  x=unicodedata.normalize('NFKD',str(x).casefold()).encode('ascii','ignore').decode()
  x=re.sub(r'\b(islands?|isles?|islas?|ilhas?|iles?|isola|insel|ostrov|shima|jima)\b',' ',x)
  return re.sub(r'[^a-z0-9]+',' ',x).strip()
 valid=lists[(lists.native_indicated=='1')&(lists.restricted=='0')&lists.taxon_ID.isin(['1','2','5','6'])&lists.subset.isin(['all','native','native and naturalized','native and historically introduced'])&(lists.suit_geo=='1')&(lists.entity_class=='Island')]
 aliases={alias(x) for x in match.IslandName if alias(x)}
 cand=reg[reg.norm.isin(names)|(reg.entity_ID.isin(valid.entity_ID)&reg.geo_entity.map(alias).isin(aliases))].copy()
 R['exact_name_candidate_regions']=int(reg.norm.isin(names).sum());R['expanded_candidate_regions']=len(cand);R['candidate_entity_classes']=cand.entity_class.value_counts().to_dict();save()
 def shape(row):
  try:
   r=get(ROOT+str(row.entity_ID)+'.geojson',timeout=45);f=W/'shapes'/f'{row.entity_ID}.geojson';f.write_bytes(r.content);d=gpd.read_file(f);d=d.to_crs(4326);d['entity_ID']=str(row.entity_ID);return d[['entity_ID','geometry']]
  except Exception as e:return {'entity_ID':row.entity_ID,'error':str(e)[:180]}
 (W/'shapes').mkdir(exist_ok=True);geoms=[];errors=[]
 with ThreadPoolExecutor(max_workers=4) as pool:
  for v in pool.map(shape,cand.itertuples(index=False)):
   if isinstance(v,dict):errors.append(v)
   else:geoms.append(v)
 R['shape_failures']=errors;R['shape_success']=len(geoms);save()
 if not geoms:return
 A=gpd.GeoDataFrame(pd.concat(geoms,ignore_index=True),crs=4326);A.geometry=A.geometry.map(make_valid);A=A[A.geom_type.isin(['Polygon','MultiPolygon'])&~A.geometry.is_empty];A=A[A.bounds.maxx-A.bounds.minx<180];B=target[target.bounds.maxx-target.bounds.minx<180].copy();A=A.to_crs(6933).reset_index(drop=True);B=B.to_crs(6933).reset_index(drop=True);rows=[]
 for i,r in gpd.sjoin(A,B,predicate='intersects').iterrows():
  x=A.loc[i].geometry;y=B.loc[r.index_right].geometry;v=x.intersection(y).area
  if x.area and y.area and v/x.area>=.9 and v/y.area>=.9:rows.append((str(r.entity_ID),str(r.island_id),v/x.area,v/y.area))
 cross=pd.DataFrame(rows,columns=['entity_ID','island_id','source_overlap','target_overlap']);cross=cross[~cross.entity_ID.duplicated(False)&~cross.island_id.duplicated(False)];cross.to_csv(W/'gift_crosswalk.csv',index=False);R['gift_polygon_match']=len(cross);save()
 # Inspect API table schemas and return all lists for matched entities; no restricted content requests.
 ls=lists[lists.entity_ID.isin(cross.entity_ID)].copy();ls.to_csv(W/'matched_lists.csv',index=False);R['matched_lists']=profile(ls);R['taxonomy_columns']=list(tax);save()
 # Require native-indicated whole taxonomic group and unrestricted; actual coding inspected before selection.
 R['status']='crosswalk_ready'
def bee():
 m=figshare(21709757);R['bee_figshare']=m;save();f=[x for x in m.get('files',[]) if re.search(r'cleaned_database|cleaned.*zip',x['name'],re.I) and not re.search(r'uncleaned',x['name'],re.I)];R['cleaned_candidates']=f;save()
 if not f:f=[x for x in m.get('files',[]) if re.search(r'results.*\.zip$',x['name'],re.I)];R['results_archive_candidates']=f;save()
 for x in f:
  if x.get('size',0)>4_000_000_000:continue
  path=W/pathlib.Path(x['name']).name;check=download(x.get('downloadUrl') or x.get('download_url'),path,4_000_000_000,x.get('computed_md5') or x.get('supplied_md5'));R['bee_download']=check;save()
  if zipfile.is_zipfile(path):
   with zipfile.ZipFile(path) as z:
    R['bee_zip_members']=[dict(name=i.filename,size=i.file_size) for i in z.infolist()];tables=[i for i in z.infolist() if i.filename.lower().endswith('.csv')];R['bee_tables']={i.filename:list(pd.read_csv(z.open(i),nrows=0).columns) for i in tables};save()
  else:R['bee_columns']=list(pd.read_csv(path,nrows=0).columns)
  R['status']='source_schema_ready';break
 if not f:R['status']='metadata_only_cleaned_file_not_directly_named'
try:
 (gift if a.mode=='gift' else bee)()
except Exception as e:R['error']=f'{type(e).__name__}: {e}'[:500];R['status']='blocked';raise
finally:save()
