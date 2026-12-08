"""Exact deposit version and rights readback; no biological outcome extraction."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from last_pollination_function_source_preflight import (
    MAX_JSON, MAX_TABLE, header_only, metadata, read_bytes,
)

PINNED = (
    (16160265, 1, 30155367, "PageNicholson2021_SVE-visit-regression_data.csv", 157105, "dc493fa8966cd4fda26f692bdbda1038"),
    (16337136, 1, 30332925, "PageNicholson2021_meta-data.docx", 16030, "fa0f064c52945c9d084476a044a99e41"),
    (14607882, 1, 28041726, "S3_pc_publish.csv", 688699, "2e16349bb80d7337fed63096424d6392"),
    (14607882, 1, 28041729, "S4_pc_metadata.csv", 4568, "27ec5c586241c122fe42ab3d058b8c63"),
)


def allowed_license(value: str) -> bool:
    value = value.strip().casefold().rstrip("/")
    if value.startswith(("https://creativecommons.org/", "http://creativecommons.org/")):
        value = value.removesuffix("/legalcode")
    return value in {
        "cc by 4.0", "cc-by-4.0", "cc by 3.0", "cc-by-3.0",
        "creative commons attribution 4.0 international",
        "creative commons attribution 3.0 unported",
        "cc0", "cc0 1.0", "cc0-1.0", "cc0 1.0 universal",
        "https://creativecommons.org/licenses/by/4.0",
        "http://creativecommons.org/licenses/by/4.0",
        "https://creativecommons.org/licenses/by/3.0",
        "http://creativecommons.org/licenses/by/3.0",
        "https://creativecommons.org/publicdomain/zero/1.0",
        "http://creativecommons.org/publicdomain/zero/1.0",
    }


def inspect_deposit(article_id: int, version: int) -> dict:
    doi = f"10.6084/m9.figshare.{article_id}.v{version}"
    result = {"doi": doi, "errors": [], "rights_candidates": [], "file_match": False}
    try:
        obj = metadata(f"articles/{article_id}/versions/{version}")
        if int(obj.get("id", -1)) != article_id or int(obj.get("version", -1)) != version:
            raise ValueError("version mismatch")
        lic = obj.get("license") or {}
        if isinstance(lic, dict):
            result["rights_candidates"].extend(
                {"source": "figshare_exact_version", "value": str(lic[k])}
                for k in ("name", "url") if lic.get(k)
            )
        result["files"] = [{
            "id": f.get("id"), "name": f.get("name"), "size": f.get("size"),
            "md5": f.get("computed_md5") or f.get("supplied_md5"),
        } for f in obj.get("files", [])]
        result["figshare_version_verified"] = True
    except Exception as exc:
        result["errors"].append({"source": "figshare_version", "type": type(exc).__name__})
    try:
        record = json.loads(read_bytes("https://api.datacite.org/dois/" + doi, MAX_JSON))["data"]
        if str(record["id"]).casefold() != doi:
            raise ValueError("DOI mismatch")
        for item in record["attributes"].get("rightsList", []):
            result["rights_candidates"].extend(
                {"source": "datacite_exact_doi", "value": str(item[k])}
                for k in ("rights", "rightsUri", "rightsIdentifier") if item.get(k)
            )
        result["datacite_doi_verified"] = True
    except Exception as exc:
        result["errors"].append({"source": "datacite", "type": type(exc).__name__})
    # No fallback from article licensing, unversioned metadata, or generic repository terms.
    entries = result["rights_candidates"]
    result["explicit_permissive_record"] = bool(entries) and all(allowed_license(x["value"]) for x in entries)
    return result


def run() -> dict:
    deposits = {}
    for a, v, file_id, name, size, md5 in PINNED:
        key = f"{a}.v{v}"
        if key not in deposits:
            deposits[key] = inspect_deposit(a, v)
            deposits[key]["target_files"] = []
        rec = deposits[key]
        item = {"id": file_id, "name": name, "pinned_size": size, "pinned_md5": md5}
        matches = [
            f for f in rec.get("files", []) if f["id"] == file_id and
            f["name"] == name and f["size"] == size and f["md5"] == md5
        ]
        item["exact_version_file_match"] = len(matches) == 1
        item["header_status"] = "metadata_only"
        if item["exact_version_file_match"] and rec["explicit_permissive_record"] and name.endswith(".csv"):
            try:
                data = read_bytes(f"https://ndownloader.figshare.com/files/{file_id}", MAX_TABLE)
                if len(data) != size or hashlib.md5(data, usedforsecurity=False).hexdigest() != md5:
                    raise ValueError("checksum mismatch")
                item["sha256"] = hashlib.sha256(data).hexdigest()
                item["header"] = header_only(data, name)
                item["header_status"] = "verified_header_only"
            except Exception as exc:
                item["header_status"] = "unavailable"
                item["error_type"] = type(exc).__name__
        rec["target_files"].append(item)
    return {
        "source_run": 47967990752, "source_artifact": 16125992836,
        "source_artifact_sha256": "32b22b2fda5060e5210c07b186fa0cbaedc59bf939310bcdc8ba29c5249cfe34",
        "biological_outcome_parsed": False, "biological_fit": False,
        "protected_data_access": False, "rights_cleared": False,
        "source_support_established": False, "deposits": deposits,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.self_test:
        assert allowed_license("CC BY 4.0")
        assert allowed_license("https://creativecommons.org/licenses/by/4.0/")
        assert allowed_license("https://creativecommons.org/licenses/by/4.0/legalcode")
        assert not allowed_license("https://creativecommons.org/licenses/by-nc/4.0/legalcode")
        assert not allowed_license("CC BY-NC 4.0")
        assert not allowed_license("unknown")
        print("exact-license gate tests passed")
        return
    if args.out is None:
        parser.error("--out is required")
    receipt = run()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({k: {"license": v["explicit_permissive_record"], "headers": [
        f["header_status"] for f in v["target_files"]
    ]} for k, v in receipt["deposits"].items()}))


if __name__ == "__main__":
    main()
