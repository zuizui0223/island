"""Verify the exact Article A review bundle, without accessing protected inputs.
Usage: python verify_article_a_review_archive.py ARCHIVE --out receipt.json
Integrity/schema verification is not a rights decision or biological replay.
"""
import argparse
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path, PurePosixPath

OUTER = "aacd3d4b3cea4ef861a0cca1d00ce3c49653adf240135dd446138c7087d26ac4"
INNER = "38dbfb3406a4968596fc6b5e70f4c1ec9dbe4383d21ea2f017cde40354185ca9"
CORE = {
    "Table_S1_data_summary.csv": "ca1970e97598a5d0948d1bda2bca97589f18e74c200f7560e00f1f77b9ce6bdf",
    "Table_S2_H1_traitwise.csv": "1968bb0f097ac98b3361819ccd7898a760d74a2094ee10f540f87246ae8034c6",
    "Table_S3a_H2_all_finite_cluster.csv": "9fa305e79dadd03c5a3de452d12e9603a6c311f852e3c37b89f5fe22436b9f37",
    "Table_S3b_H2_direct_finite_cluster.csv": "a1367c130926a1ef64dd47a1bfd09d68d33a15b83f3675336be56e2419061116",
    "Table_S5_H3_pollen_limitation.csv": "b8abf9a2802ddc86d41e29debfd65bd96c1bcdf0a34d1773317f23ba36b67cc5",
    "Table_S6a_H4_scores.csv": "f8609febce6c57e4fc40c7b25ce3b732cfebbf56c00382ac68399395aed6b5e2",
}
NOTES = {
    "MARSHALL_BEE_BRIDGE_AUTHOR_REVIEW_20261206.md",
    "SUBMISSION_PREFLIGHT_20261206.md",
    "TROPICAL_FLORAL_MECHANISM_AUTHOR_REVIEW_20261202.md",
}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def members(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "ZIP CRC")
        names = [n for n in z.namelist() if not n.endswith("/")]
        require(len(names) == len(set(names)), "duplicate ZIP member")
        require(all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts and "\\" not in n for n in names), "unsafe ZIP member")
        return {n: z.read(n) for n in names}


def verify(path):
    raw = Path(path).read_bytes()
    if sha(raw) == OUTER:
        outer = members(raw)
        require(len(outer) == 1, "outer roster")
        raw = next(iter(outer.values()))
    require(sha(raw) == INNER, "not the pinned Article A archive")
    original = members(raw)
    roots = {n.split("/", 1)[0] for n in original}
    require(len(roots) == 1 and all("/" in n for n in original), "inner root")
    f = {n.split("/", 1)[1]: b for n, b in original.items()}
    manifest = json.loads(f["REVIEW_MANIFEST.json"])
    require(set(manifest["files"]) == set(f) - {"REVIEW_MANIFEST.json"}, "manifest roster")
    require(len(manifest["files"]) == 54, "manifest count")
    for name, spec in manifest["files"].items():
        require(len(f[name]) == spec["bytes"] and sha(f[name]) == spec["sha256"], "member mismatch: " + name)
    for n in NOTES:
        require("AUTHOR_ONLY/" + n in f and not any(k.startswith("BLINDED_WORKING/") and k.endswith("/" + n) for k in f), "author-only note: " + n)
    tables = {}
    for name, raw in sorted(f.items()):
        if name.startswith("BLINDED_WORKING/") and name.endswith(".csv"):
            r = list(csv.reader(io.StringIO(raw.decode("utf-8-sig"))))
            require(bool(r) and len(set(r[0])) == len(r[0]), "CSV header: " + name)
            require(all(len(row) == len(r[0]) for row in r[1:]), "CSV width: " + name)
            tables[name] = {"rows": len(r)-1, "columns": r[0], "sha256": sha(raw)}
    empirical = {n: v for n, v in tables.items() if "/AGGREGATE_RESULTS/" in n}
    require(len(empirical) == 17 and sum(v["rows"] for v in empirical.values()) == 505, "empirical table roster")
    require(len(tables) == 18 and tables["BLINDED_WORKING/Table_GBIF_download_citations.csv"]["rows"] == 103, "GBIF roster")
    for n, h in CORE.items():
        require(tables["BLINDED_WORKING/AGGREGATE_RESULTS/" + n]["sha256"] == h, "core result lock: " + n)
    figures = [n for n in f if n.startswith(("BLINDED_WORKING/MAIN_FIGURES/", "BLINDED_WORKING/SUPPLEMENTARY_FIGURES/")) and n.endswith(".pdf")]
    require(len(figures) == 16, "standalone figure roster")
    return {"run": 47579752353, "artifact": 15957901264, "outer_sha256": OUTER, "inner_sha256": INNER,
            "manifest_members_verified": 54, "crc_pass": True, "core_result_hashes_verified": len(CORE),
            "empirical_tables": len(empirical), "empirical_rows": 505, "gbif_dois": 103,
            "figure_pdfs": len(figures), "author_only_notes": sorted(NOTES), "tables": tables,
            "audit": manifest["audit"], "biological_refit": False, "rights_clearance": False,
            "reviewer_access_verified": False, "ready_to_submit": False,
            "scope": "Frozen ZIP and aggregate CSV schema checks only; column names are not a complete semantic data dictionary."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    receipt = verify(a.archive)
    a.out.write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k:v for k,v in receipt.items() if k != "tables"}, ensure_ascii=False))
