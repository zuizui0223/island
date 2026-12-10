"""Resolve the known spatial-summary defect without re-running the range models.

Use only the prior public model-support artifact and exact deposited grid.
Report source-centre latitudes for the complete matrix; do not repair geometry
by buffering or infer native occurrence from model zeros.
"""
import collections
import hashlib
import json
import math
import tempfile
import zipfile
from pathlib import Path
import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Geod

from range_matrix_preflight import req, download, DOI

root = Path("previous-range")
out = Path("coordinate-audit")
out.mkdir(exist_ok=True)
p = pd.read_csv(root/"bombus_model_positive_pairs.csv", dtype=str)
s = pd.read_csv(root/"bombus_grid_support.csv", dtype={"siteid":str})
j = json.loads((root/"SUMMARY.json").read_text())
assert len(p)==7838 and p.normalized_model_taxon.nunique()==171
assert not p.duplicated().any() and p.siteid.nunique()==1981
assert len(s)==7035 and s.siteid.is_unique
assert (s.modelled_Bombus_species_count == s.siteid.map(p.groupby("siteid").size()).fillna(0)).all()
assert set(j["taxon_labels"]) == set(p.normalized_model_taxon)
assert set(p.siteid)<=set(s.siteid)
bad=~np.isfinite(s[["representative_lon","representative_lat"]]).all(axis=1)
assert bad.sum()==21 and (s.loc[bad,"modelled_Bombus_species_count"]>0).sum()==11

with req("https://zenodo.org/api/records/20525240") as res:
    md=json.load(res)
assert md["doi"]==DOI and md["metadata"]["license"]["id"]=="cc-by-4.0"
files={f["key"]:f for f in md["files"]}
with tempfile.TemporaryDirectory() as t:
    t=Path(t)
    receipt=download(files["Hexgon_shapefile.zip"],t/"grid.zip")
    assert receipt["sha256"]=="60fd013b1d12c476b80a03affbba9c7e97dd43e75e53eb36262a2576fb097b50"
    with zipfile.ZipFile(t/"grid.zip") as z:
        shps=[m for m in z.infolist() if m.filename.lower().endswith(".shp") and not Path(m.filename).name.startswith("._")]
        assert len(shps)==1
        path=Path(shps[0].filename)
        for m in z.infolist():
            q=Path(m.filename)
            if q.parent==path.parent and q.stem==path.stem and q.suffix.lower() in {".shp",".shx",".dbf",".prj",".cpg"}:
                assert m.file_size<200000000
                (t/q.name).write_bytes(z.read(m))
        g=gpd.read_file(t/path.name)
    assert len(g)==10242 and g.crs is not None
    g["siteid"]=g.siteid.astype(str)
    assert g.siteid.is_unique and set(s.siteid)<=set(g.siteid)
    g=g[g.siteid.isin(s.siteid)].copy()
    # CENTRELAT and CENTRELON are the source grid's own metadata fields.
    # Do not mix those centres with polygon representative points.
    g["source_centre_lon"]=pd.to_numeric(g.CENTRELON,errors="raise")
    g["source_centre_lat"]=pd.to_numeric(g.CENTRELAT,errors="raise")
    assert np.isfinite(g[["source_centre_lon","source_centre_lat"]]).all().all()
    assert g.source_centre_lon.between(-180,180).all()
    assert g.source_centre_lat.between(-90,90).all()
    x=s.merge(g[["siteid","source_centre_lon","source_centre_lat"]],on="siteid",validate="one_to_one")
    assert len(x)==7035
    oldfinite=np.isfinite(x[["representative_lon","representative_lat"]]).all(axis=1)
    # Geodesic discrepancies are descriptive and test field semantics.
    geod=Geod(ellps="WGS84")
    q=x[oldfinite]
    _,_,dist=geod.inv(q.representative_lon.to_numpy(),q.representative_lat.to_numpy(),
                      q.source_centre_lon.to_numpy(),q.source_centre_lat.to_numpy())
    assert np.isfinite(dist).all()
    # Check official centre against centroid transformed as points separately,
    # avoiding full-ring transformation across seam/pole.
    cent=g.geometry.centroid
    pt=gpd.GeoSeries(cent,index=g.index,crs=g.crs).to_crs(4326)
    valid=np.isfinite(pt.x)&np.isfinite(pt.y)
    _,_,dcent=geod.inv(pt.x[valid].to_numpy(),pt.y[valid].to_numpy(),g.source_centre_lon[valid].to_numpy(),g.source_centre_lat[valid].to_numpy())
    # Geometry validity only diagnosed here. This cannot certify overlays.
    native_geometry_invalid=int((~g.geometry.is_valid).sum())
    transformed=g.to_crs(4326)
    old_invalid=int((~transformed.geometry.is_valid).sum())
    def bands(lat):
        return pd.cut(lat,[-90,-23.5,23.5,60,91],right=False,include_lowest=True,
                      labels=["southern_extratropical","tropical","northern_midlatitude","northern_high"])
    x["centre_band"]=bands(x.source_centre_lat)
    x["old_band"]=bands(x.representative_lat.where(oldfinite))
    assert x.centre_band.notna().all()
    regions=[]
    for name,part in x.groupby("centre_band",observed=False):
        regions.append({"latitude_band":str(name),"matrix_cells":len(part),
                        "bombus_positive_model_cells":int((part.modelled_Bombus_species_count>0).sum()),
                        "previously_invalid_rows":int((~np.isfinite(part.representative_lat)).sum())})
    assert sum(y["matrix_cells"] for y in regions)==7035 and sum(y["bombus_positive_model_cells"] for y in regions)==1981
    report={"grid_source_sha256":receipt["sha256"],"matrix_cells":len(x),
            "old_invalid":int((~oldfinite).sum()),"old_invalid_positive":int(((~oldfinite)&x.modelled_Bombus_species_count.gt(0)).sum()),
            "source_centre_invalid":0,"positive_cells":1981,"pairs":7838,"raw_bombus_labels":171,
            "source_geometry_invalid":native_geometry_invalid,"wgs84_transformed_geometry_invalid":old_invalid,
            "centroid_point_transform_valid":int(valid.sum()),
            "centre_vs_transformed_centroid_km":{"median":float(np.median(dcent)/1000),"p95":float(np.quantile(dcent,.95)/1000),"max":float(np.max(dcent)/1000)},
            "centre_vs_old_representative_km":{"median":float(np.median(dist)/1000),"p95":float(np.quantile(dist,.95)/1000),"max":float(np.max(dist)/1000)},
            "valid_old_band_changes":int((x.loc[oldfinite,"centre_band"]!=x.loc[oldfinite,"old_band"]).sum()),
            "model_cells_by_source_centre_latitude_band":regions,"geometry_overlay_certified":False,
            "native_range_classifier":False,"plant_outcomes_opened":False,
            "note":"Source-provided geographic centres used consistently for latitude summaries only. A finite centre does not certify polygon geometry or native occupancy."}
    x[["siteid","source_centre_lon","source_centre_lat","modelled_Bombus_species_count","centre_band"]].to_csv(out/"bombus_grid_source_centres.csv",index=False)
    (out/"COORDINATE_RESULT.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("COORDINATE_RESULT",json.dumps(report,allow_nan=False),flush=True)
