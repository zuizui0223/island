"""Merge reviewed exact-species evidence without overwriting original DB1."""
import collections as C,json,pathlib as P,sys,pandas as pd
axis,prior,targets,reviewed,flora,roster,work,receipt=map(P.Path,sys.argv[1:])
db=pd.read_csv(axis,dtype=str).fillna('')
blank=set(db.loc[db.axis.eq('reproductive_assurance')&db.quality.eq(''),'accepted_species'])
target=set(targets.read_text().splitlines())
r=pd.read_csv(reviewed,sep='\t',dtype=str).fillna('')
assert set(r.species)<=target<=blank and not r.duplicated(['species','trait','source']).any()
allowed={'self_incompatibility':{'SC','SI','mixed_or_variable'},'autonomous_selfing_capacity':{'autonomous','absent','delayed'},'mating_system':{'predominantly_selfing','predominantly_outcrossing','mixed_mating','obligate_selfing'}}
d=json.loads(prior.read_text());by={(x['species'],x['trait']):x for x in d}
for row in r.itertuples():
 assert row.value in allowed[row.trait] and row.source.startswith('https://') and row.review_basis
 k=(row.species,row.trait)
 x=by.setdefault(k,dict(species=row.species,trait=row.trait,sets=[],sources=[]))
 if [row.value] not in x['sets']:x['sets'].append([row.value])
 if 'targeted_species_review_20261231' not in x['sources']:x['sources'].append('targeted_species_review_20261231')
(work/'source_sets_web.json').write_text(json.dumps(sorted(by.values(),key=lambda x:(x['species'],x['trait']))))
f=pd.read_csv(flora,usecols=['island_id','species'],dtype=str);f=f[f.island_id.isin(set(roster.read_text().splitlines()))];assert f.island_id.nunique()==4379
m=f[f.species.isin(set(r.species))]
report={'reviewed_species':r.species.nunique(),'reviewed_atomic_records':len(r),'new_original_reproductive_blank_species':len(set(r.species)&blank),'island_species_pairs':len(m),'islands_with_at_least_one_reviewed_species':m.island_id.nunique(),'by_trait':r.groupby('trait').species.nunique().to_dict(),'evidence_policy':'Species-level positive or negative observations; source/population retained; no genetic SI from lack of bagged fruit; no apomixis interpreted as sexual selfing; no inferred species from genus.'}
(receipt/'targeted_review_receipt.json').write_text(json.dumps(report,indent=2));print(report)
