"""Compare frozen Article A aggregate rows with exact original anonymous receipts.

No raw source rows, models, release, or rights decision. This verifies numerical
serialization/array positions, not the biological models.
"""
import csv
import hashlib
import io
import json
import math
import sys
import zipfile
from pathlib import Path

def require(ok, message):
    if not ok:
        raise ValueError(message)

def blob(raw):
    return hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest()

def matching(a, b):
    if type(a) is bool or type(b) is bool:
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(a, b, abs_tol=1e-10, rel_tol=0)
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(matching(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(matching(x, y) for x, y in zip(a, b))
    return a == b

def cell_equal(cell, value):
    if value is None:
        return cell == ""
    if type(value) is str:
        return cell == value
    if type(value) is bool:
        return cell.lower() == str(value).lower()
    try:
        return matching(json.loads(cell), value)
    except (TypeError, ValueError):
        return False

def flattened(panel, name):
    v = panel
    for k in name.split("__"):
        if isinstance(v, list):
            v = v[int(k)] if k.isdigit() and int(k) < len(v) else None
        elif isinstance(v, dict):
            v = v.get(k)
        else:
            return None
    return v

def main():
    archive, source_dir, dictionary, out = map(Path, sys.argv[1:])
    d = json.loads(dictionary.read_text())
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None, "outer CRC")
        require(len([n for n in z.namelist() if not n.endswith("/")]) == 1, "outer roster")
        raw = z.read("Chapter1_PRSB_ARTICLE_A_POLLINATOR_AUTHOR_REVIEW_ONLY.zip")
    require(hashlib.sha256(raw).hexdigest() == d["archive"]["inner_sha256"], "inner digest")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "inner CRC")
        files = {Path(n).name:z.read(n) for n in z.namelist() if "/BLINDED_WORKING/" in n and n.endswith(".csv")}
    report = {}
    def compare(name, source, fields, key, use_flat=False):
        pin = d["original_source_pins"][source]["receipt"]
        payload = (source_dir / (source + ".json")).read_bytes()
        require(blob(payload) == pin["blob"], source + " pinned receipt bytes")
        panels = json.loads(payload)["panels"]
        rr = list(csv.DictReader(io.StringIO(files[name].decode("utf-8-sig"))))
        def k(p):
            return tuple(json.dumps(json.loads(p[x]) if isinstance(p.get(x), str) and p[x].startswith("[") else p.get(x), sort_keys=True) if x == "pair" else str(p[x]) for x in key)
        source_by_key = {k(p):p for p in panels}
        require(len(source_by_key) == len(panels) == len(rr), name + " panel roster")
        matched = blank = fit = 0
        for row in rr:
            require(k(row) in source_by_key, name + " panel key")
            p = source_by_key[k(row)]
            require(row["status"] == p["status"], name + " status")
            fit += row["status"] == "fit"
            for col in fields:
                val = flattened(p, col) if use_flat else p.get(col)
                require(cell_equal(row[col], val), f"{name} {k(row)} {col}")
                if val is None:
                    blank += 1
                else:
                    matched += 1
        report[name] = {"panels":len(rr),"fitted":fit,"values_matched":matched,"unavailable_values_matched":blank}
    compare("Table_S11c_matched_recurrence_all_panels.csv", "recurrence", ["positive_regions","minimum_slope","mean_slope","between_region_sd","regions","coherent_weight_sensitivity"], ["scope","reproduction","flower"])
    compare("Table_S11d_joint_prediction_all_panels.csv", "joint", ["gains","model_means","taxon_equal_gain","common_or_comparison","stratified_or","slope_audit"], ["scope","pair","region"])
    name = "Table_S8g_genus_transport.csv"
    fields = [k for k in d["tables"][name]["columns"] if k.startswith(("block_equal_gains__","target_taxon_equal_gain__","slopes__"))]
    compare(name, "transport", fields, ["scope","nmin","mode"], True)
    name = "Table_S8h_genus_transport_coverage.csv"
    fields = [k for k in d["tables"][name]["columns"] if k.startswith("coverage_audit__")]
    compare(name, "transport", fields, ["scope","nmin","mode"], True)
    require(d["resolved_index_semantics"]["previously_unresolved"] == 16, "resolved roster")
    require(d["resolved_index_semantics"]["corrected_misordered_columns"] == 18, "corrected roster")
    result = {"verified_frozen_aggregate_fields":report,"raw_refit":False,"rights_cleared":False,"ready_to_submit":False}
    out.write_text(json.dumps(result, indent=2) + "\n")
    print("AGGREGATE_SEMANTIC_READBACK "+json.dumps(result), flush=True)

if __name__ == "__main__":
    main()
