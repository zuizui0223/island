"""Recover the unchanged public DoPI v2 file with verified HTTP ranges.

This helper reads no island-project input. It diagnoses transport first and
admits a file only after the original byte count, MD5 and SHA256 all match.
"""
import argparse, concurrent.futures, hashlib, json, re, shutil, subprocess, zipfile
from pathlib import Path

URL = "https://zenodo.org/records/22876365/files/DoPI_dataset_2.0.csv"
SIZE = 384896230
MD5 = "d1c76fc0fd4df6a6828550c5866e4af1"
SHA256 = "b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
PROBE = 1 << 20
CHUNK = 8 << 20

def response_headers(text):
    blocks = re.split(r"\r?\n\r?\n", text.strip())
    blocks = [b for b in blocks if b.startswith("HTTP/")]
    if not blocks:
        raise ValueError("no HTTP response headers")
    return {k.strip().lower(): v.strip() for line in blocks[-1].splitlines()[1:]
            if ":" in line for k, v in [line.split(":", 1)]}

def check_range(status, headers, start, stop, size):
    expected = "bytes %d-%d/%d" % (start, stop, SIZE)
    if status != 206 or headers.get("content-range", "") != expected:
        raise ValueError("server did not return the exact requested byte range")
    if size != stop - start + 1:
        raise ValueError("partial response length mismatch")
    if headers.get("content-encoding", "identity").lower() not in ("", "identity"):
        raise ValueError("encoded response cannot be assembled as raw source bytes")

def fetch_piece(folder, start, stop, permit_full=False):
    part = folder / ("%012d.part" % start)
    head = folder / ("%012d.headers" % start)
    cap = SIZE if permit_full else stop - start + 1
    cmd = ["curl", "--silent", "--show-error", "--fail", "--location",
           "--connect-timeout", "15", "--max-time", "120",
           "--header", "Accept-Encoding: identity", "--range", "%d-%d" % (start, stop),
           "--max-filesize", str(cap), "--dump-header", str(head),
           "--output", str(part), "--write-out", "%{http_code}", URL]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=135)
    status = int(r.stdout.strip()) if r.stdout.strip().isdigit() else 0
    headers = response_headers(head.read_text()) if head.exists() and head.stat().st_size else {}
    info = {"range_start": start, "range_end": stop, "http_status": status,
            "curl_exit": r.returncode, "received_bytes": part.stat().st_size if part.exists() else 0,
            "content_range": headers.get("content-range", ""),
            "accept_ranges": headers.get("accept-ranges", "")}
    if r.returncode:
        return None, info
    if permit_full and status == 200 and part.stat().st_size == SIZE:
        return part, info
    check_range(status, headers, start, stop, part.stat().st_size)
    return part, info

def authenticate(path):
    m = hashlib.md5()
    s = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            m.update(b)
            s.update(b)
    actual = {"bytes": path.stat().st_size, "md5": m.hexdigest(), "sha256": s.hexdigest()}
    if actual != {"bytes": SIZE, "md5": MD5, "sha256": SHA256}:
        raise ValueError("assembled public source does not match all three original pins")
    return actual

def run(output, receipt):
    output.parent.mkdir(parents=True, exist_ok=True)
    receipt.parent.mkdir(parents=True, exist_ok=True)
    folder = output.parent / "range_parts"
    folder.mkdir(exist_ok=False)
    audit = {"public_source_url": URL, "protected_inputs_accessed": False,
             "expected": {"bytes": SIZE, "md5": MD5, "sha256": SHA256},
             "range_probe": {}, "completed_ranges": 0, "authenticated": False}
    try:
        part, info = fetch_piece(folder, 0, PROBE - 1, permit_full=True)
        audit["range_probe"] = info
        print(json.dumps({"public_range_probe": info}), flush=True)
        if part is None:
            raise RuntimeError("public range probe failed; repeated full-file retries stopped")
        if info["http_status"] == 200:
            part.replace(output)
            audit["transport"] = "server_returned_complete_file_to_range_probe"
        else:
            spans = [(i, min(SIZE - 1, i + CHUNK - 1)) for i in range(PROBE, SIZE, CHUNK)]
            audit["transport"] = "exact_206_ranges"
            parts = {0: part}
            pool = concurrent.futures.ThreadPoolExecutor(max_workers=3)
            futures = {pool.submit(fetch_piece, folder, a, b): a for a, b in spans}
            try:
                for future in concurrent.futures.as_completed(futures):
                    p, item = future.result()
                    if p is None:
                        audit["failed_range"] = item
                        raise RuntimeError("public range retrieval failed")
                    parts[futures[future]] = p
                    audit["completed_ranges"] += 1
                    if audit["completed_ranges"] % 8 == 0:
                        print("Verified public source ranges: %d/%d" % (audit["completed_ranges"], len(spans)), flush=True)
            except Exception:
                for future in futures:
                    future.cancel()
                raise
            finally:
                pool.shutdown(wait=True, cancel_futures=True)
            with output.open("xb") as f:
                for start in sorted(parts):
                    with parts[start].open("rb") as p:
                        for b in iter(lambda: p.read(1 << 20), b""):
                            f.write(b)
        audit["actual"] = authenticate(output)
        audit["authenticated"] = True
        (output.parent / "SOURCE_ATTRIBUTION.txt").write_text(
            "Public unmodified DoPI v2 publisher file. Balfour, Edwards, Green & Castellanos (2026), "
            "https://doi.org/10.5281/zenodo.22876365. CC BY 4.0, "
            "https://creativecommons.org/licenses/by/4.0/. "
            "No project data, selected rows, or private cohort identifiers.\n")
        print("Public DoPI v2 file authenticated: bytes, MD5, SHA256", flush=True)
    except Exception as e:
        audit["failure_type"] = type(e).__name__
        raise
    finally:
        receipt.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")

CACHE = "https://depot.globalbioticinteractions.org/reviews/globalbioticinteractions/dopi/"

def cached_public_source(output, receipt):
    """Require provenance for the exact v2 hash before opening a public archive."""
    output.parent.mkdir(parents=True, exist_ok=True)
    receipt.parent.mkdir(parents=True, exist_ok=True)
    audit = {"public_source_url": URL, "protected_inputs_accessed": False,
             "expected": {"bytes": SIZE, "md5": MD5, "sha256": SHA256},
             "transport": "globi_unmodified_public_source_archive",
             "authenticated": False, "public_metadata": {}}
    try:
        texts = {}
        for name in ("README.txt", "HEAD", "prov.nq"):
            dest = receipt.parent / name
            r = subprocess.run(
                ["curl", "--silent", "--show-error", "--fail", "--location",
                 "--connect-timeout", "15", "--max-time", "45",
                 "--max-filesize", str(8 << 20), "--output", str(dest),
                 "--write-out", "%{http_code}", CACHE + name],
                capture_output=True, text=True, timeout=55)
            raw = dest.read_bytes() if dest.exists() else b""
            audit["public_metadata"][name] = {
                "http_status": int(r.stdout) if r.stdout.isdigit() else 0,
                "curl_exit": r.returncode, "bytes": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest() if raw else None}
            if r.returncode == 0:
                texts[name] = raw.decode("utf-8")
        prov = texts.get("prov.nq", "")
        source_lines = [line for line in prov.splitlines()
                        if "zenodo.org" in line or "DoPI_dataset" in line]
        audit["public_source_version_lines"] = source_lines
        exact = [line for line in source_lines
                 if ("22876365/files/DoPI_dataset_2.0.csv" in line
                     and (SHA256 in line or MD5 in line))]
        audit["exact_source_hash_provenance_lines"] = exact
        print(json.dumps({"public_cache_metadata": audit["public_metadata"],
                          "source_version_lines": source_lines}), flush=True)
        if not exact:
            raise RuntimeError("public cache has no verified provenance for the fixed v2 hash")
        archive = output.parent / "globi_public_source_data.zip"
        r = subprocess.run(
            ["curl", "--silent", "--show-error", "--fail", "--location",
             "--connect-timeout", "15", "--max-time", "180",
             "--max-filesize", str(512 << 20), "--output", str(archive), CACHE + "data.zip"],
            capture_output=True, text=True, timeout=195)
        if r.returncode:
            audit["archive_curl_exit"] = r.returncode
            raise RuntimeError("verified public cache archive could not be retrieved")
        audit["archive_bytes"] = archive.stat().st_size
        h = hashlib.sha256()
        with archive.open("rb") as f:
            for b in iter(lambda: f.read(1 << 20), b""):
                h.update(b)
        audit["archive_sha256"] = h.hexdigest()
        with zipfile.ZipFile(archive) as z:
            candidates = [i for i in z.infolist() if not i.is_dir() and i.file_size == SIZE]
            audit["members_with_original_byte_length"] = len(candidates)
            if not 1 <= len(candidates) <= 8:
                raise RuntimeError("public cache has no bounded candidate raw file")
            for item in candidates:
                with z.open(item) as source, output.open("wb") as dest:
                    shutil.copyfileobj(source, dest, 1 << 20)
                try:
                    actual = authenticate(output)
                except ValueError:
                    output.unlink()
                    continue
                audit["actual"] = actual
                audit["archive_member"] = item.filename
                audit["authenticated"] = True
                break
        if not audit["authenticated"]:
            raise RuntimeError("no archived raw file matches the immutable v2 pins")
        (output.parent / "SOURCE_ATTRIBUTION.txt").write_text(
            "Unmodified DoPI v2 publisher CSV, recovered from GloBI's complete public source archive. "
            "Balfour, Edwards, Green & Castellanos (2026), https://doi.org/10.5281/zenodo.22876365. "
            "CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. "
            "https://depot.globalbioticinteractions.org/reviews/globalbioticinteractions/dopi/data.zip . "
            "Verified original byte count, MD5 and SHA256; no project data or selected rows.\n")
        print("Cached public DoPI v2 file authenticated: bytes, MD5, SHA256", flush=True)
    except Exception as e:
        audit["failure_type"] = type(e).__name__
        raise
    finally:
        receipt.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")

def fixture():
    headers = response_headers("HTTP/1.1 200 Connection established\r\n\r\n"
                               "HTTP/2 206\r\nContent-Range: bytes 7-10/384896230\r\n\r\n")
    check_range(206, headers, 7, 10, 4)
    for status, h, size in [(200, headers, 4), (206, headers, 3),
                             (206, {"content-range": "bytes 0-3/384896230"}, 4)]:
        try:
            check_range(status, h, 7, 10, size)
        except ValueError:
            continue
        raise AssertionError("invalid response accepted")
    print("Public HTTP range integrity fixtures passed")

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path)
    p.add_argument("--receipt", type=Path)
    p.add_argument("--test-only", action="store_true")
    p.add_argument("--route", choices=("ranges", "globi-cache"), default="ranges")
    a = p.parse_args()
    fixture()
    if not a.test_only:
        (cached_public_source if a.route == "globi-cache" else run)(a.output, a.receipt)
