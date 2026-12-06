"""Narrow user-authorized DoPI citation/DOI review access, 6 December 2026.

Only two bibliography fields are encrypted to the chat's ephemeral public key.
Taxa, coordinates, event years, group membership and raw traits stay in source
custody. This does not invoke or change the owner-private full-queue guard.
"""
import argparse,base64,collections,hashlib,json,os
from pathlib import Path
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding,rsa
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from run_island_b_dopi_candidate_source_review import admitted,select
from run_island_b_dopi_rare_evidence_intake import stream,clean,colkey,identity
from run_island_b_flower_visitor_overlap import traits

COHORT="1a0b36f5aa03a8fff554ed7bcb04bd042724a534d10965fa06e9b16f7cf085e5"
SOURCE="b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
RECIPIENT="447bf1c2c839f605109ee52d1ae44846beef76d5baada296167a6d350eb3bd53"
AAD=b"DoPI citation-and-DOI-only review; user-authorized 2026-12-06; schema 1"
PADDED_SIZE=65536

def validate_payload(payload,expected=20):
    assert set(payload)=={"schema_version","scope","source_sha256","fixed_cohort_digest","bibliography"}
    assert payload["schema_version"]==1 and payload["scope"]=="publication_citation_and_doi_only"
    assert payload["source_sha256"]==SOURCE and payload["fixed_cohort_digest"]==COHORT
    rows=payload["bibliography"]
    assert isinstance(rows,list) and len(rows)==expected
    for row in rows:
        assert set(row)=={"citation","doi"}
        assert isinstance(row["citation"],list) and all(isinstance(c,str) and c for c in row["citation"])
        assert row["citation"]==sorted(set(row["citation"]))
        assert isinstance(row["doi"],str)
        # A URL-only source remains an empty two-field row; ArticleURL is not authorized.

def extract(root,v1,source):
    tab,_=traits(root,v1)
    it,pins=stream(source,"v2")
    assert pins["sha256"]==SOURCE and pins["bytes"]==384896230
    groups=collections.defaultdict(set);citations=collections.defaultdict(set)
    raw=0;strict=0;tuples=set()
    for frame in it:
        frame.columns=[colkey(c) for c in frame.columns]
        raw+=len(frame)
        for r in frame.to_dict("records"):
            ref=identity(r);citation=clean(r.get("publication",""))
            if ref and citation:citations[ref].add(citation)
            z=admitted(r)
            if z is None:continue
            strict+=1;tuples.add(z)
            plant,visitor,ref,_,cls,coord,event_year,_=z
            if cls not in ("1","2","3") or coord is None or event_year is None:continue
            groups[(ref,coord,event_year)].add((plant,visitor))
    assert raw==676900 and strict==532935 and len(tuples)==200374
    fixed=select(groups,tab)
    digest=hashlib.sha256(json.dumps(sorted(fixed),separators=(",",":")).encode()).hexdigest()
    assert len(fixed)==37 and digest==COHORT
    refs=sorted({k[0] for k in fixed})
    assert len(refs)==20
    rows=[{"citation":sorted(citations[ref]),"doi":ref[4:] if ref.startswith("doi:") else ""} for ref in refs]
    payload={"schema_version":1,"scope":"publication_citation_and_doi_only",
             "source_sha256":SOURCE,"fixed_cohort_digest":COHORT,"bibliography":rows}
    validate_payload(payload)
    return payload

def seal(payload,public_pem):
    public=serialization.load_pem_public_key(public_pem)
    assert isinstance(public,rsa.RSAPublicKey) and public.key_size>=3072
    raw=json.dumps(payload,ensure_ascii=False,separators=(",",":")).encode()
    assert len(raw)+8<PADDED_SIZE
    padded=len(raw).to_bytes(8,"big")+raw+os.urandom(PADDED_SIZE-8-len(raw))
    secret=AESGCM.generate_key(bit_length=256);nonce=os.urandom(12)
    cipher=AESGCM(secret).encrypt(nonce,padded,AAD)
    wrapped=public.encrypt(secret,padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=AAD))
    return {"schema_version":1,"algorithm":"RSA-OAEP-SHA256+A256GCM",
            "recipient_sha256":hashlib.sha256(public_pem).hexdigest(),
            "aad_b64":base64.b64encode(AAD).decode(),"nonce_b64":base64.b64encode(nonce).decode(),
            "wrapped_key_b64":base64.b64encode(wrapped).decode(),"ciphertext_b64":base64.b64encode(cipher).decode()}

def fixture():
    row={"citation":["Public synthetic citation A","Public synthetic citation B"],"doi":""}
    payload={"schema_version":1,"scope":"publication_citation_and_doi_only",
             "source_sha256":SOURCE,"fixed_cohort_digest":COHORT,"bibliography":[row]}
    validate_payload(payload,expected=1)
    missing=json.loads(json.dumps(payload));missing["bibliography"][0]={"citation":[],"doi":""}
    validate_payload(missing,expected=1)
    bad=json.loads(json.dumps(payload));bad["bibliography"][0]["coordinates"]=[1,2]
    try:validate_payload(bad,expected=1)
    except AssertionError:pass
    else:raise AssertionError("unexpected record field accepted")
    private=rsa.generate_private_key(public_exponent=65537,key_size=3072)
    public=private.public_key().public_bytes(serialization.Encoding.PEM,serialization.PublicFormat.SubjectPublicKeyInfo)
    envelope=seal(payload,public)
    key=private.decrypt(base64.b64decode(envelope["wrapped_key_b64"]),
        padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=AAD))
    cipher=base64.b64decode(envelope["ciphertext_b64"]);nonce=base64.b64decode(envelope["nonce_b64"])
    padded=AESGCM(key).decrypt(nonce,cipher,AAD)
    assert len(padded)==PADDED_SIZE
    assert json.loads(padded[8:8+int.from_bytes(padded[:8],"big")])==payload
    try:AESGCM(key).decrypt(nonce,bytes([cipher[0]^1])+cipher[1:],AAD)
    except Exception:pass
    else:raise AssertionError("modified ciphertext accepted")
    print("Bibliography-only schema, missing DOI, citation variants and authenticated encryption fixtures passed")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ("root","v1","source","recipient_public_key","output_dir"):p.add_argument("--"+name.replace("_","-"),type=Path)
    p.add_argument("--authorized-bibliography-only",action="store_true")
    p.add_argument("--test-only",action="store_true");a=p.parse_args()
    try:
        fixture()
        if not a.test_only:
            assert a.authorized_bibliography_only
            public=a.recipient_public_key.read_bytes()
            assert hashlib.sha256(public).hexdigest()==RECIPIENT
            payload=extract(a.root,a.v1,a.source)
            validate_payload(payload)
            envelope=seal(payload,public)
            a.output_dir.mkdir(parents=True,mode=0o700,exist_ok=False)
            text=json.dumps(envelope,sort_keys=True,indent=2)+"\n"
            (a.output_dir/"envelope.json").write_text(text)
            receipt={"schema_version":1,"authorized_scope":"publication_citation_and_doi_only",
                "fixed_candidate_groups":37,"reference_keys":20,"source_sha256":SOURCE,
                "fixed_cohort_digest":COHORT,"recipient_sha256":RECIPIENT,
                "envelope_sha256":hashlib.sha256(text.encode()).hexdigest(),
                "plaintext_identifiers_logged_or_uploaded":False,
                "project_taxon_lists_coordinates_event_years_membership_or_traits_exported":False,
                "unlocatable_bibliography_rows":sum(not r["citation"] and not r["doi"] for r in payload["bibliography"]),
                "biological_effects_estimated":0}
            (a.output_dir/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
            print(json.dumps(receipt,sort_keys=True))
    except Exception as e:
        raise SystemExit("Bibliography-only extraction stopped: "+type(e).__name__) from None
