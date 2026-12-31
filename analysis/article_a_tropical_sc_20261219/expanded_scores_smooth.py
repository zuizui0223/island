"""Page & Nicholson normalized per-visit and visitation-weighted contributions, with shared mouthpart draws."""
import numpy as np,pandas as pd,json,collections,re,zipfile,hashlib
import shapely as sh
from coast_records import land
from pathlib import Path
from scipy.special import expit
rng=np.random.default_rng(20261221); B=500
p=np.load('private_reach_expanded.npz')
names=np.concatenate([p['names_'+k] for k in ['apidae','fly','moth']])
ln=np.concatenate([p['primary_'+k] for k in ['apidae','fly','moth']],axis=1)
ix={s.lower():i for i,s in enumerate(names)}
gen=collections.defaultdict(list)
for i,name in enumerate(names):
 if re.fullmatch(r'[A-Z][a-z-]+ [a-z-]+',name) and not name.endswith((' sp',' spp')):gen[name.split()[0].lower()].append(i)
bee=pd.read_csv('bee.csv',sep=';',decimal=',')
nonfocal=set(bee.loc[bee.family.ne('Apidae'),'genus'].str.lower())
nonfocal|=set('andrena anthidium augochloropsis chalicodoma coelioxys colletes dufourea halictus halictidae heriades hylaeus lasioglossum lipotriches megachile megachilidae nomia osmia pseudapis scrapter sphecodes bombyliidae bombylius calliphoridae fannia gymnosoma muscidae muscina rhamphomyia sarcophagidae stomorhina stratiomyidae'.split())
exclude=set('acherontia laothoe mimas smerinthus marumba'.split())
_cache={}
def match(tax,group):
    key=(tax,group)
    if key in _cache:return _cache[key]
    w=tax.lower().strip().replace('_',' ').split()
    genus=w[0] if w else ''
    sp=' '.join(w[:2])
    if sp in ix and genus not in exclude:
        a=ln[:,ix[sp]];kind='species'
    elif genus in gen and len(gen[genus])>=2 and genus not in exclude:
        # genus draws sample one congener each replicate; cached across studies.
        ix0=rng.choice(gen[genus],B)
        a=ln[np.arange(B),ix0];kind='genus'
    elif genus in nonfocal or group in ['bird','ant','beetle','wasp','bug'] or (group=='butterfly' and genus not in ['lepidoptera','macroglossum']):
        a=np.full(B,-np.inf);kind='nonfocal'
    else:
        a=np.full(B,np.nan);kind='unknown'
    _cache[key]=(a,kind);return a,kind
records=json.load(open('expanded_page_records.json'))
polys=[p for c,p in land()]
by=collections.defaultdict(lambda:collections.defaultdict(list));audit=[]
for rec in records:
    main=any(sh.contains_xy(p,rec['lon'],rec['lat']) for p in polys)
    plant=rec['plant'];typ='pollen' if rec['metric']=='number of conspecific pollen grains' else 'fitness'
    arr,kinds=zip(*(match(x[0],x[1]) for x in rec['weights']))
    arr=np.column_stack(arr);kinds=np.array(kinds)
    for metric,j in [('sve',2),('importance',3)]:
        if any(x[j] is None for x in rec['weights']):continue
        w=np.array([x[j] for x in rec['weights']]);w/=w.sum()
        resolved=kinds!='unknown';coverage=w[resolved].sum()
        if coverage<.8 or resolved.sum()<2:continue
        for mm in [10,20]:
            numer=expit((arr[:,resolved]-np.log(mm))/.25)@w[resolved]
            # Conditional share of experimentally observed contributions resolved to focal or known nonfocal.
            val=numer/coverage
            for scope in (['main','allnh'] if main else ['allnh']):
                for crops in (['native','wild'] if rec['crop']=='no' else ['native']):
                    # Keep pollen and fitness endpoints separate; all is a declared mixed-endpoint sensitivity.
                    for endpoint in [typ,'all']:
                        tag=f'page_{scope}_{crops}_{metric}_{endpoint}_{mm}'
                        by[tag][plant].append((rec['study'],val,1-coverage))
            audit.append(dict(plant=plant,study=rec['study'],mainland=main,crop=rec['crop'],endpoint=typ,metric=metric,threshold=mm,coverage=coverage,score=val.mean(),zero_lower=numer.mean(),upper=numer.mean()+1-coverage,species_weight=w[kinds=='species'].sum(),genus_weight=w[kinds=='genus'].sum(),nonfocal_weight=w[kinds=='nonfocal'].sum()))
# Reuse public prior WCVP name map and same 276 mainland native candidate pools.
names=pd.read_csv('private_mainland_name_map.csv.gz').set_index('name').accepted
r=pd.read_csv('private_mainland_checklist.csv.gz')
regions=pd.read_csv('private_mainland_regions.csv')
ids=np.load('private_detect.npz')['ids']
bypool={k:set(g.species) for k,g in r.groupby('area_code_l3')}
pools={i:set.union(*(bypool[j] for j in regions.loc[regions.id.eq(i),'tdwg'] if j in bypool)) for i in ids}
totals=np.array([len(pools[i]) for i in ids])
cov=pd.read_csv('results/geography_20260924/corrected_geography_covariates.csv').set_index('island_id').loc[ids]
def prep(data):
    v={}
    for plant,obs in data.items():
        name=names.get(plant.lower())
        if pd.isna(name):continue
        # Equal studies, average site/endpoint within study, bootstrap studies when >1.
        g=collections.defaultdict(list)
        for st,x,gap in obs:g[st].append(x)
        a=np.column_stack([np.mean(i,axis=0) for i in g.values()])
        draw=rng.integers(a.shape[1],size=a.shape)
        val=a[np.arange(B)[:,None],draw].mean(1)
        v.setdefault(name,[]).append(val)
    return {k:np.mean(x,axis=0) for k,x in v.items()}
def pack(tag,data):
    if not data:return
    sp=list(data);v=np.column_stack(list(data.values()));W=np.array([[s in pools[i] for s in sp] for i in ids],float)
    n=W.sum(1);hit=n>0
    if not hit.any():return
    score=np.full((B,len(ids)),np.nan);score[:,hit]=v@(W[hit]/n[hit,None]).T
    fs[tag]=score
    ns[tag]=n
    for k in range(len(ids)):coverage_rows.append([tag,k,n[k],totals[k],n[k]/totals[k],score[:,k].mean()])
    for s,a,w in zip(sp,v.T,W.T):
        if w.any():species_rows.append([tag,s,a.mean(),np.quantile(a,.025),np.quantile(a,.975),int(w.sum())])
    support.append([tag,len(ids),hit.sum(),int((W.sum(0)>0).sum()),cov.loc[hit,'spatial_block'].nunique(),np.median(n[hit]),np.median(n[hit]/totals[hit]),np.std(score[:,hit].mean(0)),len(np.unique(W[hit],axis=0))])
fs={};ns={};support=[];species_rows=[];coverage_rows=[]
for tag,dat in sorted(by.items()):pack(tag,prep(dat))
# Rodger et al 2021: experimental open vs complete exclusion pollinator contribution.
# Product of species-level PC and measured contribution share is an additive,
# cross-study proxy, not a selective long-tongue exclusion causal estimate.
assert hashlib.sha256(Path('expanded_rodger_data.zip').read_bytes()).hexdigest()=='e7b2caacbf17fb9dc710218d69daed16f2b5b54b6b764f4b19a388f25a1ca8db'
z=zipfile.ZipFile('expanded_rodger_data.zip')
R=pd.read_csv(z.open('for_publishing/S3_pc_publish.csv'),encoding='latin-1')
R=R[(R.alien=='native')&(R.latitude>0)].copy()
R['accepted']=names.reindex(R['genus.species'].str.replace('_',' ').str.lower()).values
R['mainland']=False
for p0 in polys:R['mainland']|=sh.contains_xy(p0,R.longitude.fillna(999).values,R.latitude.fillna(999).values)
for scope in ['main','allnh']:
    rr=R[R.mainland] if scope=='main' else R
    pc={}
    for nm,g in rr.dropna(subset=['accepted','pc.comb.r']).groupby('accepted'):
        a=g.groupby('study')['pc.comb.r'].mean().values
        pc[nm]=rng.choice(a,(B,len(a)),replace=True).mean(1)
    for crop in ['wild','native']:
        for mm in [10,20]:
            tag=f'page_{scope}_{crop}_importance_all_{mm}'
            if tag not in by:continue
            v=prep(by[tag]); data={k:v[k]*pc[k] for k in v if k in pc}
            pack(f'pc_{scope}_{crop}_{mm}',data)
# Additional source-verified nocturnal hawkmoth-dominated guild exclusion: Guettarda scabra.
# Combine fruit-set endpoint with prior Castilleja species, no merging pollen and reproductive outcomes.
a=pd.read_csv('direct_diel.csv').query("study_ID=='Koptur_2021'").set_index('treatment_condition')
o,dy=[np.clip(rng.normal(a.loc[k,'effectiveness_value'],a.loc[k,'effect_error'],B),0,1) for k in ['open pollination','day pollination']]
old=pd.read_csv('direct_species_scores.csv');v=np.load('direct_features.npz')['hawkmoth_fruit'];j=np.flatnonzero(np.isfinite(v[0]))[0]
pack('confirmed_hawkmoth_fruit',{'castilleja sessiliflora':v[:,j],'guettarda scabra':o-dy})
# Seed-set evidence from Luculia remains separate; additional Guettarda has no seed experiment.
pd.DataFrame(audit).to_csv('smooth_experiment_audit.csv',index=False)
pd.DataFrame(support,columns=['tag','target_islands','assessed_islands','assessed_species','blocks','median_species','median_fraction','modifier_sd','compositions']).to_csv('smooth_support.csv',index=False)
pd.DataFrame(species_rows,columns=['tag','species','mean','lo','hi','n_islands']).to_csv('smooth_species_scores.csv',index=False)
pd.DataFrame(coverage_rows,columns=['score','island_index','assessed','pool','fraction','modifier']).to_csv('smooth_coverage.csv',index=False)
np.savez_compressed('smooth_features.npz',**fs)
print(pd.read_csv('smooth_support.csv').query("tag.str.contains('main_wild_importance|main_native_importance|allnh_wild_importance|confirmed')",engine='python').to_string(index=False))
