"""Resolve Page/Nicholson raw paired data; retain study/plant/metric context.
Do not infer unspecified taxa or treat missing effectiveness as zero.
"""
import pandas as pd,numpy as np,hashlib,json
from pathlib import Path
G=['Bombus','butterfly','nectar_bird','other_bee','hoverfly','hawkmoth']
HOVER=set('allograpta bacchini betasyrphus episyrphus eristalini eristalinus eristalis eupeodes melangyna melanostoma metasyrphus paragus scaeva sphaerophoria syritta syrphidae syrphini syrphus toxomerus volucella'.split())
BIRDS=set('aglaiocercus anthracothorax atthis chalcomitra chlorostilbon cinnyris colibri doryfera eugenes hylocharis lampornis nectariniidae ocreatus oreotrochilus phaethornis ramphodon selasphorus thalurania'.split())
MOTH=set('hemaris hyles macroglossum sphingidae'.split())
BUT=set('battus danaus epargyreus gonepteryx melanargia pachliopta papilio pararge pieris pyronia satyrus thymelicus udaspes vanessa'.split())
def classify(row):
    g=row['pollinator.group'];a=row['pollinator.taxon'].lower().split()[0]
    if a in MOTH and g in ['moth','butterfly','butterfly/moth']:return 'hawkmoth'
    if a in BUT and g in ['moth','butterfly','butterfly/moth']:return 'butterfly'
    if g=='bee':
        if a=='bombus':return 'Bombus'
        if a not in ['apoidea','bee','bees','apidae','anthophila']:return 'other_bee'
    if g=='fly' and a in HOVER:return 'hoverfly'
    if g=='bird' and a in BIRDS:return 'nectar_bird'
    return 'other_or_unresolved'
def prep(path):
    p=pd.read_csv(path,encoding='utf-8-sig')
    p['plant']=p['plant.species'].str.replace('_',' ').str.strip().str.lower()
    p['guild']=p.apply(classify,axis=1)
    p['lat']=pd.to_numeric(p.latitude,errors='coerce');p['lon']=pd.to_numeric(p.longitude,errors='coerce')
    p['v']=pd.to_numeric(p['visit.value'],errors='coerce');p['e']=pd.to_numeric(p['effectiveness.average'],errors='coerce')
    p['study']=p.studyID.str.replace(r'_\d+$','',regex=True)
    p['valid']=p.v.ge(0)&p.e.ge(0)&p.v.notna()&p.e.notna()
    p['frequency']=p['visit.metric'].isin(['number of visits per unit time per unit area','number of flowers visited per unit time per unit area'])
    p['pollen']=p['effectiveness.metric'].eq('number of conspecific pollen grains')
    p['native']=p['plant.native.status'].eq('native');p['noncrop']=p.crop.eq('no')
    # Context-specific normalization keeps different outcome/visit metrics separate.
    keys=['studyID','study.year','lat','lon','plant','effectiveness.metric','visit.metric']
    out=[];support=[]
    for name,sel in [('strict',p.valid&p.frequency&p.pollen&p.native&p.noncrop),('native_pollen',p.valid&p.frequency&p.pollen&p.native),('native_any_endpoint',p.valid&p.frequency&p.native),('all_frequency',p.valid&p.frequency)]:
        x=p[sel]
        for k,h in x.groupby(keys,dropna=False):
            # Exclude overlapping records of exact same reported visitor label by mean;
            # only use contexts with at least two reported taxa and positive denominators.
            h=h.groupby(['pollinator.taxon','guild'],as_index=False)[['v','e']].mean()
            if len(h)<2 or h.v.sum()<=0 or (h.v*h.e).sum()<=0:continue
            h['pi']=h.v*h.e
            a=h.groupby('guild')[['v','pi']].sum().reindex(G+['other_or_unresolved'],fill_value=0)
            # Visitation shares and importance shares have the identical taxon denominator.
            a=a/a.sum(axis=0)
            row=dict(mode=name,studyID=k[0],study=k[0].rsplit('_',1)[0] if k[0].rsplit('_',1)[-1].isdigit() else k[0],year=k[1],lat=k[2],lon=k[3],plant=k[4],endpoint=k[5],metric=k[6],n_taxa=len(h))
            for g in G+['other_or_unresolved']:
                row['v_'+g]=a.loc[g,'v'];row['pi_'+g]=a.loc[g,'pi']
            out.append(row)
        support.append(dict(mode=name,rows=len(x),plants=x.plant.nunique(),studies=x.study.nunique()))
    z=pd.DataFrame(out)
    return p,z,pd.DataFrame(support)
if __name__=='__main__':
 p,z,s=prep('h4eff_public/PageNicholson2021_SVE-visit-regression_data.csv')
 print(s.to_string(index=False))
 print(p.groupby('guild').agg(rows=('guild','size'),plants=('plant','nunique'),studies=('study','nunique')).to_string())
 print(z.groupby('mode').agg(contexts=('plant','size'),plants=('plant','nunique'),studies=('study','nunique')).to_string())
 z.to_csv('h4eff_public/paired_contexts.csv',index=False)
 p.groupby(['pollinator.group','pollinator.taxon','guild']).size().rename('n').reset_index().to_csv('h4eff_public/taxon_audit.csv',index=False)
 print('SHA256',hashlib.sha256(Path('h4eff_public/PageNicholson2021_SVE-visit-regression_data.csv').read_bytes()).hexdigest())

