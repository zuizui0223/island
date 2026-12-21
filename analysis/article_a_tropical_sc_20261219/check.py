"""Validate the published aggregate contrasts without private inputs."""
import csv
from collections import defaultdict
def read(name):
    with open(name, newline="") as stream:
        return list(csv.DictReader(stream))
groups = defaultdict(dict)
for row in read("conditional.csv"):
    key = tuple(row[k] for k in "scope target ref depth origin minimum".split())
    assert row["contrast"] not in groups[key]
    groups[key][row["contrast"]] = row
    assert 0 < float(row["perm_p"]) <= 1
    assert abs(float(row["obs"]) - float(row["expected"]) - float(row["excess"])) < 2e-6
for key, data in groups.items():
    assert len({r["islands"] for r in data.values()}) == 1
    for metric in ("obs", "expected", "excess"):
        a,b,c = [float(data[k][metric]) for k in ("filtered","broad","change")]
        assert abs(a-b-c) < 2e-6
for scope in ("all","direct"):
    for target in ("SC","known","exclude_flagged","SC_coverage","SI"):
        test = groups[scope,target,"world","20","noIntro","1"]
        sample = next(r for r in read("sample.csv") if r["scope"]==scope and r["target"]==target)
        assert int(test["broad"]["islands"]) <= int(sample["islands"])
        if target=="SC":
            assert test["broad"]["species"] == sample["species"]
            assert test["broad"]["islands"] == sample["islands"]
print("Verified",len(groups),"paired panels")
