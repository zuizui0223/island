"""Retrieve the exact publisher supplementary archive; public CC BY source only.

The previous successful workflow 48492482236 verified DOI, CC BY 4.0 JATS
licence and supplement filename. It recovered the inner 233442-byte archive
but did not retain it. The next attempt received a transient HTTP 503.
Do not use a different taxonomy, inferred names, or silently accept a new
supplement version.
"""
import hashlib
import io
import json
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

OUT=Path("taxonomy-preflight")
OUT.mkdir(exist_ok=True)
NAME="insects-17-00540-s001.zip"
EXPECTED_SIZE=233442
MAX_BYTES=35_000_000

# Official links tied to the already verified paper and supplementary identifier.
SOURCES=(
    ("publisher", "https://www.mdpi.com/article/10.3390/insects17060540/s1"),
    ("europe_pmc", "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13300377/supplementaryFiles"),
)

def retrieve(url):
    req=urllib.request.Request(url,headers={"User-Agent":"Island Bombus supplementary audit/1.0"})
    with urllib.request.urlopen(req,timeout=45) as res:
        raw=res.read(MAX_BYTES+1)
    assert len(raw)<=MAX_BYTES
    return raw

result=None
for provider,url in SOURCES:
    try:
        raw=retrieve(url)
        assert zipfile.is_zipfile(io.BytesIO(raw)), "response is not a ZIP"
        with zipfile.ZipFile(io.BytesIO(raw)) as outer:
            assert len(outer.infolist())<500
            if provider=="europe_pmc":
                member=[m for m in outer.infolist() if Path(m.filename).name==NAME]
                assert len(member)==1 and member[0].file_size==EXPECTED_SIZE
                inner=outer.read(member[0])
            else:
                inner=raw
            assert len(inner)==EXPECTED_SIZE,"supplement version-size mismatch"
            with zipfile.ZipFile(io.BytesIO(inner)) as z:
                assert 0<len(z.infolist())<100 and sum(m.file_size for m in z.infolist())<MAX_BYTES
                assert z.testzip() is None
                roster=[{"filename":m.filename,"bytes":m.file_size,"crc":f"{m.CRC:08x}"} for m in z.infolist()]
                result={"provider":provider,"doi":"10.3390/insects17060540","pmc":"PMC13300377","source_url":url,
                        "expected_size_from_prior_verified_intake":EXPECTED_SIZE,"bytes":len(inner),
                        "sha256":hashlib.sha256(inner).hexdigest(),"roster":roster,
                        "licence":"CC BY 4.0 (verified JATS in run 48492482236)",
                        "accepted_taxa_extracted":False}
                (OUT/NAME).write_bytes(inner)
                (OUT/"SUPPLEMENT_RECEIPT.json").write_text(json.dumps(result,indent=2)+"\n")
                print("INNER_SUPPLEMENT_RESULT",json.dumps(result),flush=True)
                break
    except (urllib.error.URLError, TimeoutError, AssertionError, zipfile.BadZipFile) as exc:
        print("OFFICIAL_ROUTE_UNAVAILABLE",provider,type(exc).__name__,str(exc)[:200],flush=True)
assert result is not None,"official supplementary acquisition unresolved; stop"
