"""Owner-local-only recovery of the exact expired source archive.

No Drive IDs, credentials, upload, or network retrieval in this program.
The caller supplies the two owner-only backup parts and manifest in an
authorized local source environment. Only five authenticated members are
extracted into a private temporary directory. Only an aggregate JSON exits.
"""
import argparse
import hashlib
import json
import os
import shutil
import tempfile
import zipfile
from pathlib import Path, PurePosixPath

MANIFEST_SHA = "efda9bf9894c14147cca42b5d2c1d142ae91d0acbe5fe332470206d2fa4fe5b1"
ZIP_SHA = "b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999"
ZIP_SIZE = 105740636
PARTS = [
    ("10058653212-chapter1-progressive-analysis-34232450884.zip.part01", 67108864,
     "eeac1b25389cd99d46915e7df918acce65a4a172c2e4a529a051cd82b0acc28b"),
    ("10058653212-chapter1-progressive-analysis-34232450884.zip.part02", 38631772,
     "f45cc430f265f5cb79b5797384562ab460bb1e1fdde4668f1c5fc1fc43ba0797"),
]
CHAIN_BLOB = "5fe281bdc05b183c894c8919d690c306a849f00f"

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def git_blob(path):
    raw = path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()

def restore(manifest, dest, manifest_sha, archive_sha, archive_size, expected_parts):
    require(sha(manifest)==manifest_sha, "parts manifest digest mismatch")
    data=json.loads(manifest.read_bytes())
    require(data["original_sha256"]==archive_sha and data["original_bytes"]==archive_size,
            "manifest original identity mismatch")
    parts=[(p["name"],p["bytes"],p["sha256"]) for p in data["parts"]]
    require(parts==expected_parts, "part roster mismatch")
    # Check every part before creating a restored archive.
    for name,n,digest in parts:
        require(Path(name).name==name, "invalid part name")
        p=manifest.parent/name
        require(p.stat().st_size==n and sha(p)==digest, "part bytes do not match")
    with dest.open("xb") as out:
        for name,_,_ in parts:
            with (manifest.parent/name).open("rb") as src:
                shutil.copyfileobj(src,out,1024*1024)
    require(dest.stat().st_size==archive_size and sha(dest)==archive_sha,
            "restored archive identity mismatch")

def extract_verified(archive, directory, inputs):
    with zipfile.ZipFile(archive) as z:
        names=z.namelist()
        require(len(names)==len(set(names)), "duplicate ZIP member")
        require(all(not PurePosixPath(n).is_absolute() and ".." not in PurePosixPath(n).parts for n in names),
                "unsafe ZIP path")
        require(z.testzip() is None, "ZIP CRC failed")
        for name,digest in inputs.items():
            require(name in names and not z.getinfo(name).is_dir(), "required member missing")
            dest=directory/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            with z.open(name) as src,dest.open("xb") as out:
                shutil.copyfileobj(src,out,1024*1024)
            require(sha(dest)==digest, "required input hash mismatch")

def offline_chain(receipt,historical,package):
    require(git_blob(receipt)==CHAIN_BLOB,"historical chain receipt blob mismatch")
    data=json.loads(receipt.read_bytes())
    require(data["source_run"]==47761715052 and data["source_commit"]=="c38cec5701e4056d5bd7c5c0a29e36ecbe892bee",
            "prior receipt identity mismatch")
    result=data["result"]
    chain=result["workflow_head_chain"]; bound=result["chain_boundary"]
    require(len(chain)==12 and chain[0]["run"]==32702160934 and bound["run"]==31666705636,
            "historical chain boundary mismatch")
    for i,x in enumerate(chain):
        require(x["prior"]==(chain[i+1]["run"] if i+1<len(chain) else bound["run"]),"chain discontinuity")
        for p in x["pairs"]:
            require(p["both_match"] and len(p["fields"])==2,"prior input pair mismatch")
            for field in p["fields"]:
                rel=field["path"]
                require(package.path_safe(rel) and field["current_matches"],"unsafe or unverified prior input")
                require(git_blob(historical/rel)==field["run_head_blob"],"historical input blob mismatch")
    require(sum(len(x["pairs"]) for x in chain)==13,"pair roster mismatch")
    return chain,bound

def fixture():
    with tempfile.TemporaryDirectory() as temp:
        d=Path(temp); source=d/"source.zip"
        raw=b"synthetic bytes only\n"
        with zipfile.ZipFile(source,"w") as z:
            z.writestr("fixed/example.txt",raw)
        bs=source.read_bytes(); cut=len(bs)//2
        parts=[]
        for name,b in (("part01",bs[:cut]),("part02",bs[cut:])):
            p=d/name;p.write_bytes(b);parts.append((name,len(b),sha(p)))
        m=d/"parts.json"
        m.write_text(json.dumps({"original_sha256":sha(source),"original_bytes":len(bs),
            "parts":[{"name":n,"bytes":size,"sha256":h} for n,size,h in parts]}))
        restored=d/"restored.zip"
        restore(m,restored,sha(m),sha(source),len(bs),parts)
        extract_verified(restored,d/"extracted",{"fixed/example.txt":hashlib.sha256(raw).hexdigest()})
        require((d/"extracted/fixed/example.txt").read_bytes()==raw,"fixture member mismatch")
        # A corrupt part must fail before any reconstruction is written.
        (d/"part02").write_bytes(b"x"*parts[1][1])
        try:
            restore(m,d/"rejected.zip",sha(m),sha(source),len(bs),parts)
        except ValueError:
            require(not (d/"rejected.zip").exists(),"corrupt restore created output")
        else:
            raise AssertionError("corrupt part accepted")
        # An unauthenticated member must never pass the extracted-input gate.
        try:
            extract_verified(restored,d/"bad",{"fixed/example.txt":"0"*64})
        except ValueError:
            pass
        else:
            raise AssertionError("incorrect member digest accepted")
    print("Offline synthetic restore, CRC, input digest and corrupt-part fixtures passed")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--test-only",action="store_true")
    p.add_argument("--parts-manifest",type=Path)
    p.add_argument("--historical",type=Path)
    p.add_argument("--chain-receipt",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    fixture()
    if a.test_only:return
    require(all((a.parts_manifest,a.historical,a.chain_receipt,a.output)),"four local paths required")
    require(not a.output.exists(),"aggregate output already exists")
    from run_b_trait_evidence_tier_overlap_20261209 import run,package,budget
    historical=a.historical.resolve()
    chain,bound=offline_chain(a.chain_receipt,historical,package)
    # The prior source receipt is Git-blob pinned and each recorded pair
    # is reauthenticated locally. No repeated historical API requests.
    package.workflow_chain=lambda h: (chain,bound)
    os.umask(0o077)
    with tempfile.TemporaryDirectory(prefix="island-b-owner-only-") as tmp:
        root=Path(tmp);archive=root/"original.zip"
        restore(a.parts_manifest,archive,MANIFEST_SHA,ZIP_SHA,ZIP_SIZE,PARTS)
        extract_verified(archive,root/"input",budget.INPUTS)
        result=run(root/"input",historical)
    result.update(offline_exact_archive_restored=True,original_archive_sha256=ZIP_SHA,
                  original_archive_crc_verified=True,offline_chain_receipt_git_blob=CHAIN_BLOB,
                  no_historical_api_requests=True)
    # Aggregate only; never write the restored archive or protected keys to
    # an output directory, network service, or Git working tree.
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
    print("B_TRAIT_TIER_OVERLAP "+json.dumps(result,sort_keys=True,allow_nan=False))

if __name__=="__main__":
    main()
