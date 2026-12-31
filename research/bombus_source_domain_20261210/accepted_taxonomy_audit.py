"""Exact-name audit of the published range matrix against Williams et al. (2026).

No synonym imputation, native absence assignment, island geometry overlay, or plant fit.
The reference includes possibly extinct B. franklini as in the published Table S1.
"""
import collections
import csv
import hashlib
import io
import json
import re
import subprocess
import tempfile
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import fitz

OUT=Path("accepted-name-audit")
OUT.mkdir(exist_ok=True)

def pinned(path, sha):
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==sha, path
    return raw

inner=pinned("taxonomy-source/insects-17-00540-s001.zip","e1bbcb1cf07290fb936d274c6bef7909556b875e33e55f51d43a388f59035f13")
with zipfile.ZipFile(io.BytesIO(inner)) as z:
    assert z.testzip() is None
    raw=z.read("Supplementary Table S1.pdf")
assert hashlib.sha256(raw).hexdigest()=="4ab60814f8cf18737a261a8010ffa5bb81f1f6d6884618c6632d8ce45f39cb75"

# Column bounds taken from the actual seven-page typeset table, not free text.
rows=[]
with fitz.open(stream=raw,filetype="pdf") as doc:
    assert len(doc)==7
    assert "first three entries are outgroups" in " ".join(unicodedata.normalize("NFKC", doc[0].get_text()).split())
    for i,page in enumerate(doc,1):
        spans=[s for b in page.get_text("dict")["blocks"] for line in b.get("lines",[]) for s in line["spans"]]
        col=sorted((s for s in spans if 134.5<s["bbox"][0]<135.5 and "Italic" in s["font"] and s["text"].strip()),key=lambda s:s["bbox"][1])
        for s in col:
            epi=s["text"].strip()
            assert re.fullmatch("[a-z-]+",epi),epi
            rows.append({"page":i,"epithet":epi,"y_pt":round(s["bbox"][1],2)})
assert len(rows)==292 and len({r["epithet"] for r in rows})==292
assert [r["epithet"] for r in rows[:3]]==["boliviensis","thoracica","frontalis"]
assert [sum(r["page"]==i for r in rows) for i in range(1,8)]==[38,49,44,52,51,47,11]

# Independent Poppler coordinate extraction; dagger on franklini is a note.
with tempfile.TemporaryDirectory() as t:
    pdf=Path(t)/"s1.pdf"
    xml=Path(t)/"s1.html"
    pdf.write_bytes(raw)
    subprocess.run(["pdftotext","-bbox",str(pdf),str(xml)],check=True)
    root=ET.parse(xml).getroot()
    alt=[]
    for page in (x for x in root.iter() if x.tag.split("}")[-1]=="page"):
        words=[]
        for w in page.iter():
            if w.tag.split("}")[-1]!="word":continue
            value=(w.text or "").removesuffix("†")
            if 134.3<float(w.attrib["xMin"])<135.5 and re.fullmatch("[a-z-]+",value):
                words.append((float(w.attrib["yMin"]),value))
        alt.extend(value for _,value in sorted(words))
assert alt==[r["epithet"] for r in rows], "independent PDF parser disagreement"
ref={"bombus "+r["epithet"] for r in rows[3:]}
assert len(ref)==289 and "bombus franklini" in ref

def csvread(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))

pairs=csvread(pinned("range-source/bombus_model_positive_pairs.csv","650c27ba25512e9a186a3ca517439d9ed72dfd97c5f939c6911274fcad895ae1"))
grid=csvread(pinned("centre-source/bombus_grid_source_centres.csv","9a3fd0ffb8438fc5b32d300f568d30a7e9da9adf8201b34b2fd8e9c54e812b96"))
allpairs={(p["siteid"],p["normalized_model_taxon"]) for p in pairs}
assert len(allpairs)==len(pairs)==7838
labels={t for _,t in allpairs}
assert len(labels)==171
assert len(grid)==7035 and len({r["siteid"] for r in grid})==7035
assert {s for s,_ in allpairs}<={r["siteid"] for r in grid}
orig=collections.Counter(s for s,t in allpairs)
keep={(s,t) for s,t in allpairs if t in ref}
new=collections.Counter(s for s,t in keep)
for row in grid:
    assert orig[row["siteid"]]==int(row["modelled_Bombus_species_count"])
assert len(orig)==1981
regions=[]
for band in ["northern_high","northern_midlatitude","tropical","southern_extratropical"]:
    ids=[r["siteid"] for r in grid if r["centre_band"]==band]
    regions.append({"latitude_band":band,"matrix_cells":len(ids),
                    "raw_positive":sum(orig[s]>0 for s in ids),
                    "accepted_exact_positive":sum(new[s]>0 for s in ids),
                    "unmatched_only_positive":sum(orig[s]>0 and new[s]==0 for s in ids),
                    "raw_pairs":sum(orig[s] for s in ids),"accepted_exact_pairs":sum(new[s] for s in ids)})
assert sum(r["matrix_cells"] for r in regions)==7035
assert sum(r["accepted_exact_positive"] for r in regions)==len(new)
with (OUT/"accepted_bombus_reference.csv").open("w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["normalized_species","source_page","source_y_pt","exact_model_label"])
    for row in rows[3:]:
        tax="bombus "+row["epithet"]
        w.writerow([tax,row["page"],row["y_pt"],tax in labels])
with (OUT/"bombus_accepted_exact_pairs.csv").open("w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["siteid","normalized_accepted_species"])
    w.writerows(sorted(keep))
result={
    "reference_doi":"10.3390/insects17060540","reference_table":"S1","reference_species":289,
    "reference_outgroups_excluded":3,"reference_includes_possibly_extinct_franklini":True,
    "independent_pdf_parsers_agree":True,"reference_pdf_sha256":"4ab60814f8cf18737a261a8010ffa5bb81f1f6d6884618c6632d8ce45f39cb75",
    "model_doi":"10.5281/zenodo.20525240","model_labels":171,
    "accepted_exact_labels":len(labels&ref),"unmatched_model_labels":len(labels-ref),
    "accepted_reference_labels_missing_in_matrix":len(ref-labels),
    "exact_name_reference_coverage":len(labels&ref)/len(ref),
    "raw_pairs":len(allpairs),"accepted_exact_pairs":len(keep),
    "excluded_unmatched_pairs":len(allpairs)-len(keep),
    "raw_positive_cells":len(orig),"accepted_exact_positive_cells":len(new),
    "unmatched_only_positive_cells":len(orig)-len(new),"regions":regions,
    "unmatched_model_label_pair_counts":dict(sorted(collections.Counter(t for s,t in allpairs-keep).items())),
    "reference_names_not_exactly_in_matrix":sorted(ref-labels),
    "native_range_classifier":False,"model_zero_is_native_absence":False,"plant_outcomes_opened":False,
    "decision":"Retain positive model context only. Exact name failure is unresolved taxonomy, not automatic synonym or fossil determination. Model coverage is not true range completeness."
}
assert (result["accepted_exact_labels"],result["unmatched_model_labels"],result["accepted_exact_pairs"],result["accepted_exact_positive_cells"])==(148,23,7541,1973)
(OUT/"SUMMARY.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("ACCEPTED_NAME_RESULT",json.dumps(result,allow_nan=False),flush=True)
