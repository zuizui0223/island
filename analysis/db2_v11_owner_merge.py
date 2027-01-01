import pathlib as P, pandas as pd,json,collections as C,numpy as np
p=P.Path('run21');base=json.load(open('run20/work/source_sets_web.json'));by={(r['species'],r['trait']):r for r in base}
old=pd.read_csv('private-db1/species_axis_coverage.csv.gz',usecols=['accepted_species','axis','quality']).fillna('')
names=set(old.accepted_species);priority=set(P.Path('run18/target1000.txt').read_text().splitlines())
prev={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open('run20/work/owner_all_candidate.json'))}
dirs={(r['accepted_species'],r['trait_name']):r['canonical_signature'] for r in json.load(open('run20/work/owner_direct_plus_source.json'))}
src={'balsam_A2':'Lozada_Gobilard_MSc_Table_A2','balsam_A5':'Lozada_Gobilard_MSc_Table_A5','bawa':'10.1111/j.1558-5646.1974.tb00729.x_Table1','lachenalia':'UCT_Lachenalia_thesis_Table2','werauhia':'10.1093/aobpla/plae011_Table2','sincoraea':'Plants_2026_15_2184_Table2','razan':'10.1038/ncomms13313_Supplementary_Data1'}
maps={}
if (p/'taxon_matches.json').exists():
 for r in json.load(open(p/'taxon_matches.json')):
  m=r.get('match',{});a=r.get('accepted',{});n=r['source_name'];t=a.get('canonicalName')
  if m.get('matchType')=='EXACT' and m.get('confidence')==100 and m.get('canonicalName')==n and m.get('rank')=='SPECIES' and m.get('status')=='SYNONYM' and a.get('rank')=='SPECIES' and a.get('taxonomicStatus')=='ACCEPTED' and a.get('kingdom')=='Plantae' and t in names:maps[n]=t
def match(n):return n if n in names else maps.get(n,'')
m=pd.read_csv(p/'manual.tsv',sep='\t').fillna('');b=pd.read_csv(p/'balsam_A5.tsv',sep='\t').fillna('')
m=pd.concat([m,b],ignore_index=True).fillna('')
m['accepted_species']=m.species.map(match)
# taxonomic scope: no unidentified or cf. names; only exact names and strict synonyms.
ledger=[]; cand=C.defaultdict(list); counts=C.defaultdict(C.Counter)
def row(srcid,n,t,state,raw,target):
 rec=dict(source=srcid,source_species=n,accepted_species=target,trait=t,state=state,experiment=raw,priority=target in priority)
 ledger.append(rec)
 if not target:rec['disposition']='unmatched'
 elif not state:rec['disposition']='quantitative_only'
 else:cand[(target,t)].append(rec)
for _,r in m.iterrows():
 for t,col in [('self_incompatibility','sc_state'),('autonomous_selfing_capacity','auto_state')]:
  row(r.source,r.species,t,r[col],r.to_dict(),r.accepted_species)
# Published experimental index compilation: group by mapped species AND trait before coding. 
# High >=0.8 across all measurements supports class; zero only for absence; low SC not SI.
z=pd.read_excel(p/'acq/private_sources/razan.bin',sheet_name='Razanajatovo_etal_data')
assert len(z)==1890
z['species']=z.Species.str.replace('_',' ',regex=False);z['accepted_species']=z.species.map(match)
z.to_csv(p/'razan_quantitative.csv.gz',index=False)
for (_,target),g in z.groupby(['species','accepted_species'],dropna=False):
 for t,cols in [('self_incompatibility',['Self-compatibility_index_FS','Self-compatibility_index_SFL']),('autonomous_selfing_capacity',['Autofertility_index_FS','Autofertility_index_SFL'])]:
  vals=g[cols].to_numpy().flatten();vals=vals[np.isfinite(vals)]
  if not len(vals):continue
  state='SC' if t=='self_incompatibility' and np.all(vals>=.8) else ('autonomous' if t=='autonomous_selfing_capacity' and np.all(vals>=.8) else ('absent' if t=='autonomous_selfing_capacity' and np.all(vals==0) else ''))
  row('razan',g.species.iloc[0],t,state,json.loads(g.to_json(orient='records')),target)
# Flag conflicts across any candidate sources, and don't change original; exact agreement supports provenance.
new=[]
for k,rr in cand.items():
 target,t=k;states={r['state'] for r in rr};before=prev.get(k);direct=dirs.get(k)
 if len(states)>1:disp='conflicting_new_sources_retained'
 else:
  v=next(iter(states))
  if before and before!=v:disp='conflict_existing_retained'
  elif k in by and by[k]['sets']!=[[v]]:disp='conflict_source_sets_retained'
  else:
   disp='new_atomic' if not before else ('corroborates_direct' if direct==v else 'corroborates_non_direct')
   citations=sorted({src[r['source']]+('_GBIF_exact_synonym' if r['source_species']!=target else '') for r in rr})
   if k not in by:
    obj=dict(species=target,trait=t,sets=[[v]],sources=citations);base.append(obj);by[k]=obj
   else:by[k]['sources']=sorted(set(by[k]['sources'])|set(citations))
   if not before:new.append((target,t,v))
 for r in rr:r['disposition']=disp;r['previous']=before;r['previous_direct']=direct
for r in ledger:counts[r['source']][r['disposition']]+=1
(p/'work/source_sets_web.json').write_text(json.dumps(base))
(p/'receipt/new_table_ledger.json').write_text(json.dumps(ledger,indent=2,default=str))
stats={'primary_table_rows':len(m),'primary_table_named_matched_species':len(set(m.accepted_species)-{''}),'balsam_A5_rows':len(b),'balsam_A5_valid_auto':int((b.auto!='').sum()),'balsam_A5_valid_self':int((b['self']!='').sum()),'balsam_A5_unique_named':int(b[b.exact_name==True].species.nunique()),'razan_rows':len(z),'razan_species':int(z.species.nunique()),'razan_matched_rows':int((z.accepted_species!='').sum()),'razan_matched_species':int(z[z.accepted_species!=''].accepted_species.nunique()),'all_matched_species':len({r['accepted_species'] for r in ledger if r['accepted_species']}),'new_atomic':len(new),'new_species':len({r[0] for r in new}),'outside_priority':len({r[0] for r in new if r[0] not in priority}),'new_by_trait':dict(C.Counter(r[1] for r in new)),'synonyms':len(maps),'source_decisions':{s:dict(v) for s,v in counts.items()}}
flora=pd.read_csv('run15/repo/data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str);islands=set(P.Path('run15/repo/config/db2_frozen_h1_islands.txt').read_text().splitlines());present=flora[flora.island_id.isin(islands)&flora.species.isin({r[0] for r in new})]
stats.update(new_species_in_fixed_flora=present.species.nunique(),new_species_island_pairs=len(present),islands_with_new_species=present.island_id.nunique())
(p/'receipt/multispecies_summary.json').write_text(json.dumps(stats,indent=2));print(json.dumps(stats,indent=2))
