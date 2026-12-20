"""Public source metadata / header-only preflight. No biological rows emitted."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen

BASE = "https://api.figshare.com/v2/"
MAX_JSON = 8_000_000
MAX_TABLE = 10_000_000
LICENSE_NAMES = ("cc by", "cc0", "creative commons attribution", "creative commons zero")


def read_bytes(url: str, limit: int) -> bytes:
    request = Request(url, headers={"User-Agent": "island-source-preflight/1.0"})
    with urlopen(request, timeout=25) as response:
        if not response.geturl().startswith("https://"):
            raise ValueError("non-HTTPS redirect")
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError("response exceeds fixed byte limit")
    return data


def metadata(path: str):
    return json.loads(read_bytes(BASE + path, MAX_JSON))


def header_only(data: bytes, filename: str) -> list[str]:
    # Parse only the first record; no data values or example rows in the receipt.
    delimiter = "\t" if filename.lower().endswith(".tsv") else ","
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig")), delimiter=delimiter)
    fields = next(reader, [])
    if not fields or len(fields) > 500 or any(len(x) > 250 for x in fields):
        raise ValueError("unrecognized header")
    return fields


def file_receipt(item: dict, license_name: str, fetch_header: bool = True) -> dict:
    file_id = int(item["id"])
    name = str(item["name"])
    size = int(item.get("size") or 0)
    expected = item.get("computed_md5") or item.get("supplied_md5")
    result = {"id": file_id, "name": name, "size": size, "md5": expected}
    allowed = any(license_name.casefold().startswith(x) for x in LICENSE_NAMES)
    if not fetch_header or not allowed or not name.lower().endswith((".csv", ".tsv")):
        result["header_status"] = "metadata_only"
    elif item.get("is_link_only") or not 0 < size <= MAX_TABLE or not expected:
        result["header_status"] = "size_or_checksum_or_link_gate"
    else:
        try:
            data = read_bytes("https://ndownloader.figshare.com/files/" + str(file_id), MAX_TABLE)
            if len(data) != size or hashlib.md5(data, usedforsecurity=False).hexdigest() != expected:
                raise ValueError("file size or MD5 differs from metadata")
            result["sha256"] = hashlib.sha256(data).hexdigest()
            result["header"] = header_only(data, name)
            result["header_status"] = "verified_file_header_only"
        except Exception as exc:
            result["header_status"] = "unavailable"
            result["error_type"] = type(exc).__name__
    return result


def article_receipt(article_id: int) -> dict:
    obj = metadata("articles/" + str(article_id))
    if int(obj["id"]) != article_id:
        raise ValueError("article identity mismatch")
    license_info = obj.get("license") or {}
    if not isinstance(license_info, dict):
        license_info = {"name": str(license_info)}
    license_name = str(license_info.get("name") or "")
    return {
        "id": article_id,
        "title": obj.get("title"),
        "doi": obj.get("doi"),
        "version": obj.get("version"),
        "published_date": obj.get("published_date"),
        "license": {"name": license_name, "url": license_info.get("url")},
        "files": [file_receipt(f, license_name) for f in obj.get("files", [])],
    }


def run() -> dict:
    receipt = {
        "scope": "metadata_and_verified_delimited_headers_only",
        "biological_outcome_read": False,
        "biological_fit": False,
        "protected_data_access": False,
        "rights_cleared": False,
        "source_support_established": False,
        "sources": {},
    }
    sources = receipt["sources"]
    page = {"project_id": 120921, "articles": [], "errors": []}
    sources["page_nicholson"] = page
    try:
        ids = []
        for i in range(1, 4):
            items = metadata(f"projects/120921/articles?page={i}&page_size=100")
            if not isinstance(items, list):
                raise ValueError("unexpected project listing")
            ids.extend(int(x["id"]) for x in items)
            if len(items) < 100:
                break
        else:
            page["listing_truncated"] = True
        page["article_ids"] = sorted(set(ids))
        for article_id in page["article_ids"]:
            try:
                page["articles"].append(article_receipt(article_id))
            except Exception as exc:
                page["errors"].append({"article_id": article_id, "type": type(exc).__name__})
        page["status"] = "catalogued" if ids and not page["errors"] and not page.get("listing_truncated") else "incomplete"
    except Exception as exc:
        page["status"] = "unavailable"
        page["errors"].append({"type": type(exc).__name__})
    rodger = {"article_id": 14607882}
    sources["rodger"] = rodger
    try:
        rodger["article"] = article_receipt(14607882)
        rodger["status"] = "catalogued"
    except Exception as exc:
        rodger["status"] = "unavailable"
        rodger["error_type"] = type(exc).__name__
    return receipt


def self_test() -> None:
    assert header_only(b"species,site,measurement\nsecret_taxon,secret_site,12345\n", "a.csv") == [
        "species", "site", "measurement"
    ]
    assert header_only(b"species\tstudy\nsecret_taxon\tsecret_study\n", "a.tsv") == ["species", "study"]
    fixture = {"id": 1, "name": "a.csv", "size": 30, "computed_md5": "x"}
    assert file_receipt(fixture, "unknown")["header_status"] == "metadata_only"
    assert file_receipt(fixture, "CC BY 4.0", False)["header_status"] == "metadata_only"
    assert file_receipt({**fixture, "size": MAX_TABLE + 1}, "CC BY 4.0")["header_status"] == "size_or_checksum_or_link_gate"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.self_test:
        self_test()
        print("synthetic header and gate tests passed")
        return
    if args.out is None:
        parser.error("--out is required")
    receipt = run()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({name: value["status"] for name, value in receipt["sources"].items()}))


if __name__ == "__main__":
    main()
