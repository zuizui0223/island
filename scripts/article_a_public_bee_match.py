"""Restore public Marshall data and spatial match only; NO protected plant data."""
import argparse, pathlib, requests, pandas as pd, geopandas as gpd
import marshall_bee_richness_bridge as b
p=argparse.ArgumentParser()
p.add_argument('--geography',type=pathlib.Path,required=True);p.add_argument('--work',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
a.work.mkdir(parents=True,exist_ok=True)
import time
z=a.work/"Data.zip"
urls=["https://zenodo.org/records/23222636/files/Data.zip?download=1","https://zenodo.org/api/records/23222636/files/Data.zip/content"]
for attempt in range(2):
    for url in urls:
        try:
            b.get(url,z,300_000_000)
            if b.digest(z)==b.DATA_SHA:break
        except (requests.RequestException,ValueError) as e:print("Bee data retry",str(e),flush=True)
        z.unlink(missing_ok=True)
    if z.exists() and b.digest(z)==b.DATA_SHA:break
    time.sleep(3)
assert z.exists() and b.digest(z)==b.DATA_SHA,"Exact original Marshall source unavailable; no substitute"
b.extract(z,a.work/"data");root=a.work/"data"/"Data"
g=gpd.read_file(root/"islands.shp")
c,_=b.read_public_csv(root/"islandspecieslist.csv");m,_=b.read_public_csv(root/"model_table.csv")
assert len(g)==309 and len(c)==11424 and len(m)==305
m,tab=b.audit_tables(g,c,m);assert tab["model_eligible"]==289
geo=pd.read_csv(a.geography,dtype={"island_id":str,"spatial_block":str})
gd=a.work/"gshhg";gd.mkdir(exist_ok=True)
target,ta=b.polygons(geo,gd);assert ta["exact_polygon_ids"]==8264
q=b.pairs(g,target);assert len(q)==468
for t in b.THRESHOLDS:assert len(b.unique(q,t))==b.EXPECTED[t]
z=b.strict_unique(q,.9,g).merge(m[m.model_eligible][["sid","FinalRichNat","n_records","Cov","coverage_adj","Archipelago","Angi.Isl.Nat"]],on="sid",validate="one_to_one")
assert len(z)==225
a.out.parent.mkdir(parents=True,exist_ok=True);z[["island_id","FinalRichNat","coverage_adj","n_records"]].to_csv(a.out,index=False)
print('PUBLIC_MATCH_PASS 225')
