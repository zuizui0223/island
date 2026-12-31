"""Source-side co-visitor capacity mapped to mainland native candidate flora; no realized island plants construct exposure."""
import pandas as pd,numpy as np,json,hashlib,shapely as sh
from shapely.geometry import shape
from scipy.spatial import cKDTree
from coast_records import land
from wp import tree,ancestry
from pathlib import Path
assert hashlib.sha256(Path('mainland_tdwg.geojson').read_bytes()).hexdigest()=='c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840'
def xyz(lon,lat):
 lon,lat=np.radians(lon),np.radians(lat)
 return np.stack([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)],axis=-1)
def chord(km):return 2*np.sin(km/12742.0176)
p=pd.read_csv('private_macro_h4_panel.csv.gz')
a=p[['id','x','y','z']].drop_duplicates('id').set_index('id')
# global grid, explicitly including southern latitudes; use source consistency rather than island floras
lon,lat=np.meshgrid(np.arange(-179.875,180,.25),np.arange(-84.875,85,.25))
lon,lat=lon.ravel(),lat.ravel()
inside=np.zeros(len(lon),bool)
for _,poly in land():
 sh.prepare(poly);inside|=sh.contains_xy(poly,lon,lat)
lon,lat=lon[inside],lat[inside];grid=sh.points(lon,lat)
p=json.load(open('mainland_tdwg.geojson'))
codes=np.array([f['properties']['LEVEL3_COD'] for f in p['features']])
polys=[sh.make_valid(shape(f['geometry'])) for f in p['features']]
pairs=sh.STRtree(polys).query(grid,predicate='within')
count=np.bincount(pairs[0],minlength=len(grid));good=count[pairs[0]]==1
cell=np.full(len(grid),-1);cell[pairs[0,good]]=pairs[1,good]
tr=cKDTree(xyz(lon,lat));weights=np.cos(np.radians(lat));rows=[]
for ident,anchor in a.iterrows():
 for km in [500,1000]:
  j=np.array(tr.query_ball_point(anchor.values,chord(km)))
  t=np.bincount(cell[j]+1,weights=weights[j],minlength=len(codes)+1)
  if t.sum()==0 or t[1:].sum()/t.sum()<.8:continue
  w=t[1:]/t[1:].sum()
  rows.extend((ident,km,c,x) for c,x in zip(codes[w>=.01],w[w>=.01]))
regions=pd.DataFrame(rows,columns=['id','radius','tdwg','fraction'])
regions.to_csv('private_backup_regions.csv.gz',index=False)
# Mainland-only network data, probability of observed nonbee backup given bee and two distinct linked visitors.
d=pd.read_csv('private_backup_plant_site.csv.gz')
d=d[(d.land=='mainland')&(d.total>=2)&(d.coverage>=.5)&(d.sites_guilds>=2)&((d.dataset=='WOL')|d.broad)]
nm=pd.read_csv('private_mainland_name_map.csv.gz').set_index('name').accepted
d['accepted']=d.plant.map(nm)
d=d.dropna(subset=['accepted'])
d=d.groupby(['accepted','study']).agg(backup=('backup2','mean'),any=('any2','mean'),bird=('bird2','mean'),butter=('butter2','mean')).reset_index()
# equal weight by study per source plant; avoid pooling across regional source lineages
feat=d.groupby('accepted')[['backup','any','bird','butter']].mean();feat['studies']=d.groupby('accepted').study.nunique()
tips,par=tree('WP')
feat=feat[feat.index.isin(tips)]
groups=[]
for sp in feat.index:
 v=ancestry(tips[sp],par);groups.append(max((k for k in v if v[k]<=20),key=v.get))
g=pd.Series(groups,index=feat.index);feat['clade_backup']=feat.backup-feat.backup.groupby(g).transform('mean')
check=pd.read_csv('private_mainland_checklist.csv.gz')
by={k:set(g.species) for k,g in check.groupby('area_code_l3')}
out=[]
for (ident,km),h in regions.groupby(['id','radius']):
 pool=set.union(*(by[k] for k in h.tdwg if k in by))
 f=feat[feat.index.isin(pool)]
 for tag,ff in [('all',f),('replicated',f[f.studies>=2])]:
  if len(ff)<5:continue
  out.append([ident,km,tag,len(pool),len(ff),len(ff)/len(pool),*ff[['backup','any','bird','butter','clade_backup']].mean().values])
out=pd.DataFrame(out,columns='id radius scope pool_n assessed_n coverage backup any bird butter clade_backup'.split())
out.to_csv('private_backup_source_features.csv.gz',index=False)
pd.DataFrame([{'mainland_studies':d.study.nunique(),'assessed_species':len(feat),'replicated_species':int((feat.studies>=2).sum()),'bird_species_positive':int((feat.bird>1e-8).sum()),'butter_species_positive':int((feat.butter>1e-8).sum())}]).to_csv('h4_backup_source_support.csv',index=False)
print(out.groupby(['radius','scope']).agg(islands=('id','size'),median_n=('assessed_n','median'),median_coverage=('coverage','median'),backup_sd=('backup','std'),bird_mean=('bird','mean'),butter_mean=('butter','mean')).to_string())
