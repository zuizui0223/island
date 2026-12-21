import requests, hashlib, pathlib, json, pandas as pd
from h4eff_prepare import prep
out=pathlib.Path("public_audit");out.mkdir(exist_ok=True)
def acquire(article,name,sha):
    r=requests.get(f"https://api.figshare.com/v2/articles/{article}",timeout=40);r.raise_for_status()
    f=next(x for x in r.json()["files"] if x["name"]==name)
    r=requests.get(f["download_url"],timeout=60);r.raise_for_status()
    assert hashlib.sha256(r.content).hexdigest()==sha
    p=out/name;p.write_bytes(r.content);return p
page=acquire(16160265,"PageNicholson2021_SVE-visit-regression_data.csv","e28ebe99e0dfb27b73fbe6638e568bf98fa95b92c920e1d3d981e8eaea27519a")
rod=acquire(14607882,"S3_pc_publish.csv","38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a")
_,contexts,_=prep(page);strict=contexts[contexts["mode"].eq("strict")];r=pd.read_csv(rod,encoding="latin1");r=r[r.alien.eq("native")]
p=set(strict.plant);q=set(r["genus.species"].str.replace("_"," ").str.strip().str.lower())
audit={"strict_contexts":len(strict),"strict_plants":len(p),"strict_studies":strict.study.nunique(),"native_rodger_species":len(q),"public_exact_overlap":len(p&q)}
(out/"public_counts.json").write_text(json.dumps(audit,indent=2));print(audit)
# Raw public input remains local to runner, only audit output is uploaded.
