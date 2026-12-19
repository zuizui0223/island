import csv

def read(name):
    with open(name, newline="") as stream:
        return list(csv.DictReader(stream))

def close(x,y):
    assert abs(float(x)-float(y)) < 0.00001, (x,y)

def key(row):
    return tuple(row[k] for k in "scope target depth origin minimum".split())

rows=read("regions.csv")
regions={key(r)+(r["region"],):r for r in rows}
assert len(regions)==len(rows)
assert len(set(r["common_sd"] for r in rows))==1
for r in rows:
    close(float(r["obs"])-float(r["expected"]),r["excess"])
    close(float(r["local_excess"])*float(r["common_sd"])/float(r["local_sd"]),r["excess"])
for r in read("conditional.csv"):
    if r["ref"]=="world" and r["contrast"]=="filtered" and r["target"]!="SI" and (r["target"]=="SC" or r["depth"]=="20"):
        t=regions[key(r)+("T",)]
        close(r["excess"],t["local_excess"])
        close(r["perm_p"],t["perm_p"])
        assert r["islands"]==t["islands"]
panels={}
for row in read("contrasts.csv"):
    a,b=[regions[key(row)+(k,)] for k in row["pair"]]
    close(float(a["excess"])-float(b["excess"]),row["excess_diff"])
    assert 0 < float(row["perm_p"]) <= float(row["maxT_p"]) <= 1
    panels.setdefault(key(row),[]).append(row)
for panel in panels.values():
    assert set(r["pair"] for r in panel)=={"NT","NS","ST"}
    for row in panel:
        close(row["omnibus_p"],min(float(r["maxT_p"]) for r in panel))
assert len(read("deletion.csv"))==6
print(len(regions),"estimates and",len(panels),"regional panels checked")
