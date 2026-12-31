"""Exact-roster quantitative reproductive evidence; never infer compatibility from t_m.
Arguments: baseline axis, prior candidate JSON, raw source directory, Lanuza workbook, work, receipt.
"""
import collections as C, json, pathlib as P, sys
import pandas as pd
axis,prior,raw,lanuza,work,receipt=map(P.Path,sys.argv[1:])
work.mkdir(exist_ok=True,parents=True);receipt.mkdir(exist_ok=True,parents=True)
base=pd.read_csv(axis,dtype=str).fillna('')
roster=set(base.accepted_species);blank=set(base.loc[(base.axis=='reproductive_assurance')&(base.quality==''),'accepted_species'])
assert len(roster)==106295
rows=[]
def add(src,n,metric,v,record,reference='',elig=True):
    n=' '.join(str(n).split())
    if not n or n=='nan':return
    x=pd.to_numeric(v,errors='coerce')
    if pd.isna(x):return
    rows.append(dict(source=src,species=n,metric=metric,value=float(x),record=str(record),reference=str(reference),exact_master=n in roster,valid_for_classification=bool(elig and 0<=x<=1)))
d=pd.read_excel(raw/'meyer_0_Input_Data_MS.xlsx',sheet_name='Data from large reviews')
for _,r in d.iterrows():
    ref=str(r['ref']).strip(); note=str(r['notes ']).strip().lower();quant=str(r['quant ']).strip().lower()
    if note=='quant = tm' and ref in ['Moeller et al 2017','Prior and Busch']:
        add('Meyer:'+ref,r.genus_species,'multilocus_outcrossing',r['quant '],r['index'],str(r['citation '])+' '+str(r['Unnamed: 7']))
    elif quant=='quant = tm' and ref=='Whitehead et al':
        add('Meyer:'+ref,r.genus_species,'multilocus_outcrossing',r.mating_system,r['index'])
    elif ref=='Razanajatovo' and not (raw/'razanajatovo_2016.xlsx').exists():
        # Metadata does not define which ratio is which; archive with source-column labels only.
        for c in ['mating_system','quant ']:
            add('Meyer:Razanajatovo',r.genus_species,'unresolved_source_column:'+c.strip(),r[c],r['index'],elig=False)
if (raw/'razanajatovo_2016.xlsx').exists():
    import hashlib
    assert hashlib.sha256((raw/'razanajatovo_2016.xlsx').read_bytes()).hexdigest()=='cb17009ae65c4f6cb2d28b21239714782600d0904effa77c5635249d28e62fc0'
    d=pd.read_excel(raw/'razanajatovo_2016.xlsx',sheet_name='Razanajatovo_etal_data')
    assert len(d)==1890
    for i,r in d.iterrows():
        for c in ['Self-compatibility_index_FS','Self-compatibility_index_SFL','Autofertility_index_FS','Autofertility_index_SFL']:
            add('Razanajatovo_2016',r.Species.replace('_',' '),c,r[c],i+2,r.Data_source,elig=False)
d=pd.read_csv(raw/'mixed_mating_outcrossing_rate_database_normalized.csv',dtype=str).fillna('')
for _,r in d.iterrows():
    if r['PopType (0=natural, 1= experimental, 2=seed orchard, 3=agricultural)']=='0':
        add('Goodwillie_2005',r['Genus species'],'multilocus_outcrossing',r['Mean-tm'],r.source_row_number,r['Reference.1'])
d=pd.read_csv(raw/'S3_pc_publish.csv',encoding='latin1',low_memory=False)
for _,r in d.iterrows():
    for c in d.columns:
        if c.startswith(('auto.','open.','pc.')) and c.endswith(('.x','.r')):
            add('Rodger_2021',r['genus.species'].replace('_',' '),c,r[c],r['pc.unique.number'],r.study,elig=False)
d=pd.read_excel(lanuza)
for _,r in d.iterrows():
    if str(r['Autonomous_selfing_level_data_type']).lower()!='quantitative':continue
    for c in ['Autonomous_selfing_level_fruit_set','Autonomous_selfing_level_seed_set']:
        add('Lanuza_2023',r.Species_all,c,r[c],r.Row_id,r.Self_compatible_selfing_level_doi,elig=False)
df=pd.DataFrame(rows)
df.to_csv(work/'quantitative_reproductive_evidence.csv.gz',index=False,compression='gzip')
m=df[df.exact_master];t=m[(m.metric=='multilocus_outcrossing')&m.valid_for_classification]
# Source-wise means, never pool overlapping review populations or references.
# Require all observed values in a source to fall in the same existing class;
# otherwise retain quantitative variation only. This avoids claiming uniform
# species-level mating strategy on the basis of heterogeneous populations.
def cls(x):return 'predominantly_selfing' if x<=.2 else 'predominantly_outcrossing' if x>=.8 else 'mixed_mating'
accepted=[];hetero=0
for (src,n),g in t.groupby(['source','species']):
    classes={cls(x) for x in g.value}
    if len(classes)!=1:hetero+=1;continue
    accepted.append((src,n,next(iter(classes))))
old=json.loads(prior.read_text());by={(x['species'],x['trait']):x for x in old}
added=C.Counter()
for src,n,state in accepted:
    key=(n,'mating_system');x=by.get(key)
    if x is None:
        x=dict(species=n,trait='mating_system',sets=[],sources=[]);by[key]=x;added['new_candidate_keys']+=1
    if [state] not in x['sets']:x['sets'].append([state])
    label='quantitative_'+src
    if label not in x['sources']:x['sources'].append(label)
added['source_species_class_candidates']=len(accepted)
added['source_species_heterogeneous']=hetero
(work/'source_sets_web.json').write_text(json.dumps(sorted(by.values(),key=lambda x:(x['species'],x['trait']))))
report={'roster_species':len(roster),'records':len(df),'matched_records':len(m),'matched_species':m.species.nunique(),'matched_species_original_reproductive_blank':len(set(m.species)&blank),'sources':{},'classification':dict(added),'note':'Numeric source rows, not unique biological experiments; reviews overlap. Source columns with unclear semantic definitions remain unresolved. Exact matches only. Source-wise class candidates require homogeneous valid values and preserve conflicts.'}
for src,g in df.groupby('source'):
    h=g[g.exact_master];report['sources'][src]={'numeric_records':len(g),'matched_records':len(h),'matched_species':h.species.nunique(),'matched_species_original_reproductive_blank':len(set(h.species)&blank),'valid_tm_records':int((h.metric.eq('multilocus_outcrossing')&h.valid_for_classification).sum()),'unique_valid_tm_species':h.loc[h.metric.eq('multilocus_outcrossing')&h.valid_for_classification,'species'].nunique()}
(receipt/'quantitative_integration_receipt.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
