"""Live Europe PMC discovery prioritized by unresolved reproductive traits. No automatic promotion."""
import pathlib,sys,json,collections,time,requests
import pandas as pd
out=pathlib.Path(sys.argv[1]);work=pathlib.Path(sys.argv[2])
states=pd.DataFrame(json.loads((work/"states.json").read_text()))
master=pd.read_csv("data/v2/staging/gbif/collected/island_taxa.csv",dtype=str)
names=set(master.accepted_species.dropna())
covered=set(states[states.trait_name.eq("self_incompatibility")].accepted_species)&set(states[states.trait_name.eq("autonomous_selfing_capacity")].accepted_species)
genera=collections.Counter(n.split()[0] for n in names-covered if n.split())
records={};errors=[]
for genus,n in genera.most_common(60):
    try:
        r=requests.get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",params={"query":genus+' AND ("self compatibility" OR "self incompatibility" OR "autonomous selfing" OR "pollinator exclusion" OR "bagging experiment") AND OPEN_ACCESS:Y',"format":"json","pageSize":60},timeout=(10,30))
        r.raise_for_status()
        for x in r.json()["resultList"]["result"]:
            key=x.get("doi") or x.get("pmcid") or x.get("id")
            if key:
                a=records.setdefault(key,{"doi":x.get("doi"),"pmcid":x.get("pmcid"),"title":x.get("title"),"year":x.get("pubYear"),"genera":[]})
                a["genera"].append(genus)
    except Exception as e:errors.append({"genus":genus,"error":str(e)[:180]})
    time.sleep(.25)
(out/"reproductive_web_discovery.json").write_text(json.dumps({"status":"review_queue_only","queries":60,"unique_articles":len(records),"errors":errors,"records":list(records.values())},indent=2)+"\n")
print("REPRODUCTIVE_DISCOVERY",len(records),"articles",len(errors),"query failures",flush=True)
