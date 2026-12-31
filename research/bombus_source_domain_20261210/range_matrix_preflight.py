"""Audit the public Bombus modelled-range matrix and grid. No plant outcomes or native absence inference."""
import collections
import csv
import hashlib
import io
import json
import math
import re
import tempfile
import urllib.request
import zipfile
from pathlib import Path

DOI = "10.5281/zenodo.20525240"
PINS = {"data.zip": (126014850, "4bfd250a66d21c791d0a55db08b5ada6"),
        "Hexgon_shapefile.zip": (13239571, "999c8c9eb6688628588d0d794ac390e1")}

def req(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Island-public-range-preflight/1.0"}), timeout=90)

def download(f, target):
    name = f["key"]
    size, expected = PINS[name]
    assert f["size"] == size and f["checksum"] == "md5:"+expected
    md5, sha = hashlib.md5(), hashlib.sha256()
    n = 0
    with req(f["links"]["self"]) as res, target.open("wb") as out:
        while chunk := res.read(1024*1024):
            n += len(chunk)
            assert n <= size
            md5.update(chunk)
            sha.update(chunk)
            out.write(chunk)
    assert n == size and md5.hexdigest() == expected
    print("VERIFIED_DOWNLOAD", name, n, sha.hexdigest(), flush=True)
    return {"bytes":n, "md5":md5.hexdigest(), "sha256":sha.hexdigest()}

def label(s):
    return re.sub(r"[_\s]+", " ", s.strip()).casefold()

def quantile(seq,p):
    a=sorted(seq)
    if not a:return None
    k=(len(a)-1)*p
    i=int(k)
    return a[i]+(a[min(i+1,len(a)-1)]-a[i])*(k-i)

def main():
    import geopandas as gpd
    with req("https://zenodo.org/api/records/20525240") as res:
        md=json.load(res)
    assert md["doi"] == DOI and md["metadata"]["license"]["id"]=="cc-by-4.0"
    files={f["key"]:f for f in md["files"]}
    out=Path("range-preflight")
    out.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        receipts={name:download(files[name],tmp/name) for name in PINS}
        with zipfile.ZipFile(tmp/"data.zip") as z:
            members=z.infolist()
            matrix=[m for m in members if Path(m.filename).name=="bee_presence_only_matrix_15deg.csv"]
            assert len(matrix)==1
            m=matrix[0]
            assert m.file_size<2000000000
            print("MATRIX_MEMBER",m.filename,m.file_size,flush=True)
            taxa=set()
            sites=set()
            pairs=set()
            raw_labels=set()
            duplicates=0
            raw_rows=0
            with z.open(m) as binary, io.TextIOWrapper(binary,encoding="utf-8-sig",newline="") as stream:
                rows=csv.DictReader(stream)
                assert {"siteid","species"}<=set(rows.fieldnames), rows.fieldnames
                print("MATRIX_HEADER",rows.fieldnames,flush=True)
                for row in rows:
                    raw_rows+=1
                    sid=row["siteid"].strip()
                    tax=row["species"].strip()
                    assert sid and tax
                    taxa.add(tax)
                    sites.add(sid)
                    norm=label(tax)
                    if norm.startswith("bombus "):
                        raw_labels.add(tax)
                        assert re.fullmatch(r"bombus [a-z-]+",norm),tax
                        p=(sid,norm)
                        duplicates+=p in pairs
                        pairs.add(p)
        assert raw_rows>0 and pairs and raw_labels
        with zipfile.ZipFile(tmp/"Hexgon_shapefile.zip") as z:
            shp=[m for m in z.infolist() if m.filename.lower().endswith(".shp") and not Path(m.filename).name.startswith("._")]
            assert len(shp)==1,[m.filename for m in shp]
            name=Path(shp[0].filename)
            allowed={".shp",".shx",".dbf",".prj",".cpg"}
            chosen=[m for m in z.infolist() if Path(m.filename).parent==name.parent and Path(m.filename).stem==name.stem and Path(m.filename).suffix.lower() in allowed]
            assert {Path(m.filename).suffix.lower() for m in chosen}>={".shp",".shx",".dbf",".prj"}
            dest=tmp/"grid"
            dest.mkdir()
            for m in chosen:
                assert m.file_size<200000000
                (dest/Path(m.filename).name).write_bytes(z.read(m))
        grid=gpd.read_file(dest/name.name)
        print("GRID_SCHEMA",list(grid.columns),str(grid.crs),len(grid),flush=True)
        assert "siteid" in grid and grid.crs is not None
        grid["key"]=grid.siteid.astype(str)
        assert grid.key.is_unique
        assert sites<=set(grid.key), {"matrix_ids":len(sites),"matched":len(sites&set(grid.key))}
        counts=collections.Counter(s for s,t in pairs)
        print("BOMBUS_COUNTS",len(raw_labels),len({t for s,t in pairs}),len(counts),len(pairs),duplicates,flush=True)
        # A coarse equal-area cell is not island habitat. Report real spatial grain and
        # extent only. Do not assign native status, extrapolate zero cells, or open plant data.
        selected=grid[grid.key.isin(sites)].copy()
        area=selected.to_crs(6933).geometry.area/1e6
        selected["range_count"]=selected.key.map(counts).fillna(0).astype(int)
        positive=selected[selected.range_count>0]
        pts=selected.to_crs(4326).geometry.representative_point()
        selected["lon"],selected["lat"]=pts.x,pts.y
        region_rows=[]
        for name,lo,hi in [("southern_extratropical",-90,-23.5),("tropical",-23.5,23.5),("northern_midlatitude",23.5,60),("northern_high",60,91)]:
            part=selected[(selected.lat>=lo)&(selected.lat<hi)]
            region_rows.append({"latitude_band":name,"matrix_cells":len(part),"bombus_positive_model_cells":int((part.range_count>0).sum())})
        by_species=collections.Counter(t for s,t in pairs)
        # Public model-derived names and site keys only. Keep positive-only semantics.
        with (out/"bombus_model_positive_pairs.csv").open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(["siteid","normalized_model_taxon"])
            w.writerows(sorted(pairs))
        with (out/"bombus_grid_support.csv").open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(["siteid","representative_lon","representative_lat","modelled_Bombus_species_count"])
            w.writerows(selected[["key","lon","lat","range_count"]].itertuples(index=False,name=None))
        result={"doi":DOI,"downloads":receipts,"matrix_member":matrix[0].filename,
                "matrix_rows":raw_rows,"matrix_taxon_labels":len(taxa),"matrix_cells":len(sites),"grid_total":len(grid),
                "bombus_raw_labels":len(raw_labels),"bombus_normalized_model_taxa":len(by_species),
                "bombus_positive_cells":len(counts),"bombus_positive_pairs":len(pairs),"duplicate_normalized_pairs":duplicates,
                "grid_area_km2_quantiles":{"min":float(area.min()),"median":float(area.median()),"max":float(area.max())},
                "positive_cell_species_count_median":quantile(list(counts.values()),.5),
                "positive_cell_species_count_max":max(counts.values()),
                "model_cells_by_latitude_band":region_rows,
                "taxon_labels":sorted(by_species),"range_models_not_native_status":True,
                "plant_outcomes_opened":False,"model_zeros_are_not_absence":True,
                "note":"Pre-phylogeny matrix; raw labels are not exact accepted-taxonomy coverage. Representative latitudes only, not current island source assignment. Unmodelled species/cells are not native absence."}
        (out/"SUMMARY.json").write_text(json.dumps(result,indent=2)+"\n")
        print("RANGE_PREFLIGHT",json.dumps(result,ensure_ascii=True),flush=True)
if __name__=="__main__":
    main()
