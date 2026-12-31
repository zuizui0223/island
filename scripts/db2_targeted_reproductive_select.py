"""Select high-occurrence public taxon names for targeted literature collection."""
import json, pandas as pd, pathlib as P,sys
b,a,f,roster,out=map(P.Path,sys.argv[1:])
d=pd.read_csv(b,dtype=str).fillna('')
blank=set(d.loc[(d.axis=='reproductive_assurance')&(d.quality==''),'accepted_species'])
known={x['accepted_species'] for x in json.loads(a.read_text()) if x['trait_name'] in {'self_incompatibility','autonomous_selfing_capacity','mating_system'}}
f=pd.read_csv(f,usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(set(roster.read_text().splitlines()))];assert f.island_id.nunique()==4379
counts=f.groupby('species').island_id.nunique().sort_values(ascending=False)
q=[(n,int(v)) for n,v in counts.items() if n in blank and n not in known and len(n.split())==2 and n.replace(' ','').replace('-','').isalpha()]
# Only taxon names are public; no private DB labels or counts sent to the runner.
out.write_text('\n'.join(n for n,v in q[:500])+'\n')
print('eligible',len(q),'selected',min(500,len(q)),'summed island-species pairs',sum(v for _,v in q[:500]))
