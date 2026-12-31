"""Geographic mainland candidate plant pools and independent visitor association profiles."""
import json,hashlib,zipfile
from pathlib import Path
import numpy as np,pandas as pd,shapely as sh
from shapely.geometry import shape
from scipy.spatial import cKDTree
from coast_records import land

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert digest('mainland_tdwg.geojson')=='c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840'
assert digest('mainland_wol.zip')=='0159fdd0e827d272aa51ce6a1ffa159feed262e63bb888731183f8a9d62eb3e6'
fd=np.load('private_detect.npz')
ids=fd['ids']; anchors=pd.read_csv('private_anchors.csv',index_col=0).loc[ids]
# independent mainland grid; equal-angle cell areas weighted by cos latitude
def xyz(lon,lat):
    lon,lat=np.radians(lon),np.radians(lat)
    return np.stack([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)],axis=-1)
def chord(km):return 2*np.sin(km/12742.0176)
land_polys=[p for _,p in land()]
# no islands, including in network filtering; mainland polygons per earlier source definition
lon,lat=np.meshgrid(np.arange(-179.875,180,.25),np.arange(.125,85,.25))
lon,lat=lon.ravel(),lat.ravel()
inside=np.zeros(len(lon),bool)
for p in land_polys:
    sh.prepare(p);inside|=sh.contains_xy(p,lon,lat)
lon,lat=lon[inside],lat[inside];grid=sh.points(lon,lat)
p=json.load(open('mainland_tdwg.geojson'))
codes=np.array([f['properties']['LEVEL3_COD'] for f in p['features']])
polys=[sh.make_valid(shape(f['geometry'])) for f in p['features']]
pairs=sh.STRtree(polys).query(grid,predicate='within')
# drop ambiguous overlaps rather than count an area twice
count=np.bincount(pairs[0],minlength=len(grid)); good=count[pairs[0]]==1
cell=np.full(len(grid),-1);cell[pairs[0,good]]=pairs[1,good]
tree=cKDTree(xyz(lon,lat));weights=np.cos(np.radians(lat))
rows=[];dominant=[]
for ident,anchor in anchors.iterrows():
    j=np.array(tree.query_ball_point(anchor.values,chord(500)))
    t=np.bincount(cell[j]+1,weights=weights[j],minlength=len(codes)+1)
    assigned=t[1:].sum()/t.sum()
    assert assigned>.8,(ident,assigned)
    w=t[1:]/t[1:].sum()
    use=w>=.01
    assert use.any()
    dominant.append((ident,codes[np.argmax(w)],assigned))
    rows.extend((ident,c,w0) for c,w0 in zip(codes[use],w[use]))
pd.DataFrame(rows,columns=['id','tdwg','area_fraction']).to_csv('private_mainland_regions.csv',index=False)
pd.DataFrame(dominant,columns=['id','dominant','grid_coverage']).to_csv('private_mainland_dominant.csv',index=False)
print('source regions',len(set(x[1] for x in rows)),'min grid match',min(d[2] for d in dominant))
# independent plant visitor association from mainland-only Web of Life networks
with zipfile.ZipFile('mainland_wol.zip') as z:
    e=pd.read_csv(z.open('interactions.csv'));meta=pd.read_csv(z.open('networks.csv'));sp=pd.read_csv(z.open('species.csv'))
keep=meta[['longitude','latitude']].notna().all(axis=1)
mainland=np.zeros(len(meta),bool)
for p in land_polys:
    mainland|=sh.contains_xy(p,meta.longitude.fillna(999).values,meta.latitude.fillna(999).values)
net=meta.loc[keep&mainland,'network']
e=e[(e.row_role=='Plant')&(e.column_role=='Pollinator')&(e.strength>0)&e.network.isin(net)]
e=e.merge(sp[['species','family','rank']],left_on='column_species',right_on='species',how='left',validate='m:1')
e=e[e.family.isin(['Apidae','Syrphidae','Sphingidae'])].copy()
def norm(v):return v.str.strip().str.replace('_',' ',regex=False).str.replace(r'\s+',' ',regex=True).str.lower()
e['plant']=norm(e.row_species);e['visitor']=norm(e.column_species)
e=e[e.plant.str.fullmatch('[a-z-]+ [a-z-]+')&e.visitor.str.fullmatch('[a-z-]+ [a-z-]+')&e['rank'].eq('Species')].drop_duplicates(['plant','network','visitor'])
# use shared mouthpart draws across species and islands
f=np.load('private_reach_expanded.npz')
names=np.concatenate([f['names_'+k] for k in ['apidae','fly','moth']])
lens=np.concatenate([np.exp(f['primary_'+k]) for k in ['apidae','fly','moth']],axis=1)
# previous detection panel excluded nonfeeding hawkmoths
exclude=['acherontia','laothoe','mimas','smerinthus','marumba']
name=pd.Index(norm(pd.Series(names)));assert name.is_unique
e=e[~e.visitor.str.split().str[0].isin(exclude)]
e['idx']=name.get_indexer(e.visitor)
pstats=e.groupby('plant').visitor.nunique().rename('all')
h=e[e.idx>=0].copy(); matched=h.groupby('plant').visitor.nunique().rename('matched')
stats=pd.concat([pstats,matched],axis=1).fillna(0)
def association(minimum):
    eligible=stats[(stats.matched>=minimum)&(stats.matched/stats['all']>=.5)].index
    hh=h[h.plant.isin(eligible)].copy()
    species=pd.Index(sorted(hh.plant.unique()))
    # Equal networks for each plant; within network use distinct matched visitor species.
    hh['weight']=1/hh.groupby(['plant','network']).visitor.transform('size')/hh.groupby('plant').network.transform('nunique')
    W=np.zeros((len(species),len(names)))
    np.add.at(W,(species.get_indexer(hh.plant),hh.idx.to_numpy()),hh.weight.to_numpy())
    assert np.allclose(W.sum(1),1)
    long=(lens>=20).astype(float)@W.T
    long10=(lens>=10).astype(float)@W.T
    np.savez_compressed('private_mainland_association'+str(minimum)+'.npz',species=species.to_numpy(dtype=str),long=long,long10=long10)
    return dict(minimum=minimum,mainland_networks=e.network.nunique(),network_plants=len(stats),eligible_plants=len(species),eligible_networks=hh.network.nunique(),positive_plants=int(sum(long.mean(0)>0)),positive10_plants=int(sum(long10.mean(0)>0)),visitors=e.visitor.nunique(),matched_visitors=e[e.idx>=0].visitor.nunique())
summary=[association(i) for i in [3,1]]
print(summary)
pd.DataFrame(summary).to_csv('mainland_network_support.csv',index=False)
