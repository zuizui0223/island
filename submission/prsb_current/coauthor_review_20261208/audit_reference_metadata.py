"""Read-only DOI metadata audit for the Article A coauthor reading copy.

Run on public DOI metadata only, never on the protected species ledger.
No automatic reference rewriting or claim-context certification.
"""
from __future__ import annotations

import html
import json
import re
import sys
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path

MS = Path("submission/prsb_current/coauthor_review_20261208/MANUSCRIPT.md")
DATASETS = {"10.5061/dryad.dt437", "10.5281/zenodo.23222636", "10.6084/m9.figshare.20764777.v1"}


def norm(s):
    s = html.unescape(re.sub(r"<[^>]+>", "", str(s or "")))
    return "".join(c for c in unicodedata.normalize("NFKD", s).casefold() if c.isalnum())


def get(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Island Article A citation metadata audit"})
    with urllib.request.urlopen(req, timeout=18) as f:
        return json.load(f)


def read_refs():
    content = MS.read_text()
    block = content.split("## References\n\n", 1)[1].split("## Data and code availability", 1)[0]
    refs = []
    for line in block.splitlines():
        if not line.strip():
            continue
        m = re.fullmatch(r"(\d+)\. (.+?)\s+\(doi:([^\)]+)\)\..*", line.strip())
        if not m:
            raise ValueError("Unparsed reference: " + line)
        n, before, doi = m.groups()
        refs.append((int(n), before, doi.lower()))
    assert [x[0] for x in refs] == list(range(1, 39))
    assert len({x[2] for x in refs}) == 38
    return refs


def check(ref, crossref):
    n, before, doi = ref
    try:
        if doi in DATASETS:
            raw = get("https://api.datacite.org/dois/" + doi)["data"]["attributes"]
            assert raw["doi"].lower() == doi
            title = raw["titles"][0]["title"]
            authors = [{"family": a.get("familyName", a.get("name", "").split(",")[0]), "given": a.get("givenName", "")} for a in raw.get("creators", [])]
            years = [str(raw.get("publicationYear", ""))]
            venue, vol, page = raw.get("publisher", ""), "", ""
            provider = "DataCite"
        else:
            raw = crossref.get(doi)
            if raw is None:
                raise ValueError("Exact DOI missing from Crossref batch; not individually retried")
            assert raw["DOI"].lower() == doi
            title = raw["title"][0]
            authors = [{"family": a.get("family", ""), "given": a.get("given", "")} for a in raw.get("author", [])]
            years = sorted({str(raw[k]["date-parts"][0][0]) for k in ("published", "published-print", "published-online", "issued") if raw.get(k, {}).get("date-parts")})
            venue, vol, page = (raw.get("container-title") or [""])[0], str(raw.get("volume", "")), str(raw.get("page", raw.get("article-number", "")))
            provider = "Crossref"
        # Metadata identity is exact DOI. These simple textual checks flag items
        # for manual examination; they do not substitute for reading the cited work.
        cut = re.search(r"\b(?:19|20)\d{2}\b", before)
        stated_year = cut.group() if cut else ""
        cited_authors = before[:cut.start()] if cut else ""
        cited_rest = before[cut.end():] if cut else before
        cited_title = cited_rest.split("*", 1)[0].strip().rstrip(".")
        problems = []
        if norm(title) not in norm(cited_rest):
            problems.append("title")
        if stated_year not in years:
            problems.append("year")
        if not authors or not norm(cited_authors).startswith(norm(authors[0]["family"])):
            problems.append("first_author")
        if vol and ("*" in cited_rest) and not re.search(r"\b" + re.escape(vol) + r"\b", cited_rest.split("*", 2)[-1]):
            problems.append("volume")
        if page and ("*" in cited_rest) and norm(page) not in norm(cited_rest.split("*", 2)[-1]):
            problems.append("page")
        return {"n": n, "doi": doi, "status": "resolved", "provider": provider,
                "title": title, "authors": authors, "years": years, "venue": venue,
                "volume": vol, "page": page, "cited_title": cited_title,
                "flags": problems}
    except Exception as exc:
        return {"n": n, "doi": doi, "status": "unresolved", "error": type(exc).__name__ + ": " + str(exc)[:250]}


def main():
    refs = read_refs()
    journal_dois = [doi for _, _, doi in refs if doi not in DATASETS]
    query = urllib.parse.urlencode({
        "filter": ",".join("doi:" + doi for doi in journal_dois),
        "rows": len(journal_dois),
        "select": "DOI,title,author,published,published-print,published-online,issued,container-title,volume,page,article-number",
    })
    crossref = {}
    try:
        response = get("https://api.crossref.org/works?" + query)["message"]
        for raw in response["items"]:
            doi = raw["DOI"].lower()
            if doi not in journal_dois or doi in crossref:
                raise ValueError("Unexpected or duplicate DOI in batch")
            crossref[doi] = raw
        print("CROSSREF_BATCH", json.dumps({"requested": len(journal_dois), "returned": len(crossref), "total_results": response.get("total-results")}), flush=True)
    except Exception as exc:
        crossref = {}
        print("CROSSREF_BATCH_UNAVAILABLE", type(exc).__name__, str(exc)[:200], flush=True)
    # A single documented OR-filter request replaces 35 per-record requests.
    # DataCite contains three distinct datasets; query those separately at low concurrency.
    rows = [check(ref, crossref) for ref in refs]
    for row in rows:
        # Public bibliographic fields only.
        print("REFERENCE_METADATA", json.dumps(row, ensure_ascii=True, sort_keys=True), flush=True)
    summary = {"references": len(rows), "resolved": sum(r["status"] == "resolved" for r in rows),
               "flagged": [r["n"] for r in rows if r.get("flags")],
               "unresolved": [r["n"] for r in rows if r["status"] != "resolved"]}
    print("REFERENCE_SUMMARY", json.dumps(summary), flush=True)
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps({"summary": summary, "rows": rows}, ensure_ascii=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
