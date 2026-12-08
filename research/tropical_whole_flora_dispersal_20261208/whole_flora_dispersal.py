"""Owner-only tropical GIFT source-relative composition; aggregate outputs only."""
from __future__ import annotations
import argparse, hashlib, json, os, re, sys
from collections import Counter
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t
from scipy import sparse

PINS = {
    'chapter1_status_flora.csv.gz': '6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
    'direct_only_trait_ledger.csv.gz': '9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
    'geography.csv': '08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7',
    'mainland_flora.csv.gz': '3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef',
    'source_assignments.csv.gz': '8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
    'external_dispersal_full_index.tsv': '831b30fcd4a94b956f1675cb6ea659ea8dfe18e2e40c1f62760499212a7a380b',
}
CATS = ('Zoochory', 'Anemochory', 'Hydrochory', 'Autochory')
MODES = ('geo_k5', 'geo50_climate10')
SCOPES = ('native_nonendemic', 'all_recorded')
COHORTS = ('whole', 's8', 'whole_nonpaired', 's8_nonpaired')
DIST = 'log_distance_to_continent_km'
COV = ['log_island_area_km2', 'climate_pc1', 'climate_pc2', 'climate_pc3', 'climate_pc4']
COLS = [DIST, *COV, 'log_known_target', 'target_coverage', 'source_coverage']

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(x): return ' '.join(str(x).strip().lower().split())
def holm(p):
    p = np.asarray(p); idx = np.argsort(p); out = np.empty(len(p))
    out[idx] = np.minimum(1, np.maximum.accumulate(p[idx]*(len(p)-np.arange(len(p)))))
    return out

def summary(b, s, g):
    se = float(np.linalg.norm(s)); c = t.ppf(.975, g-1)
    return {'beta':float(b),'se':se,'ci':[float(b-c*se),float(b+c*se)],'p':float(2*t.sf(abs(b/se),g-1)) if se>1e-14 else 1.0}

def fit(X,Y,blocks,j):
    n,k=X.shape; g=len(set(blocks))
    if n<50 or g<10 or g<=k or n<=k or np.linalg.matrix_rank(X)!=k: return None
    B=np.linalg.lstsq(X,Y,rcond=None)[0]; E=Y-X@B
    w=X@np.linalg.solve(X.T@X,np.eye(k)[j]); U=w[:,None]*E
    S=np.stack([U[blocks==b].sum(0) for b in sorted(set(blocks))])*np.sqrt(g/(g-1)*(n-1)/(n-k))
    res=[summary(b,s,g) for b,s in zip(B[j],S.T)]
    for a,p in zip(res,holm([a['p'] for a in res])): a['holm_p']=float(p)
    return dict(zip(CATS,res))

def group_sens(Y,g):
    vals=np.stack([Y[g==z].mean(0) for z in sorted(set(g))]); n=len(vals)
    mu=vals.mean(0); loo=(vals.sum(0)-vals)/(n-1) if n>1 else np.full_like(vals,np.nan)
    return {'groups':n,'equal_group_mean':mu.tolist(),'leave_one_group_out_mean_range':np.stack([loo.min(0),loo.max(0)],1).tolist() if n>1 else None}

def matrix(df):
    a=df[COLS].to_numpy(float); sd=a.std(0)
    if np.any(sd<=1e-12) or not np.isfinite(a).all(): return None
    a=(a-a.mean(0))/sd; a[:,0]*=sd[0]
    return np.column_stack([np.ones(len(a)),a])

def panel(rows):
    out={'eligible_islands':len(rows),'status':'insufficient_support'}
    if not rows:return out
    df=pd.DataFrame(rows).sort_values('island_id'); blocks=df.spatial_block.to_numpy(str)
    out['blocks']=len(set(blocks))
    for k in ['target_total','source_total','target_known','source_known','effective','target_coverage','source_coverage','source_listed_share']:
        out[k+'_median']=float(df[k].median())
    if len(df)<50 or out['blocks']<10:return out
    Y=np.stack(df.matched); raw=np.stack(df.raw)
    assert np.allclose(Y.sum(1),0,atol=1e-12) and np.allclose(raw.sum(1),0,atol=1e-12)
    out['status']='fit';out['raw_mean']=fit(np.ones((len(df),1)),raw,blocks,0);out['breadth_matched_mean']=fit(np.ones((len(df),1)),Y,blocks,0)
    out['spatial_group_sensitivity']=group_sens(Y,blocks);out['first_source_group_sensitivity']=group_sens(Y,df.first_source.to_numpy(str))
    X=matrix(df);out['gradient']=fit(X,Y,blocks,1) if X is not None else None
    out['gradient_status']='fit' if out['gradient'] is not None else 'insufficient_rank_or_cluster_support'
    return out

def pair_roster(f,ledger,geo):
    z=ledger.loc[ledger.trait_name.isin(['floral_symmetry','tube_depth_class'])&ledger.evidence_scope.eq('species_direct')&ledger.evidence_quality.isin(['high','medium'])&ledger.normalized_value.notna(),['accepted_species','trait_name','normalized_value']].copy()
    z.normalized_value=z.normalized_value.str.strip();z=z[(z.trait_name.eq('floral_symmetry')&z.normalized_value.isin(['actinomorphic','zygomorphic']))|(z.trait_name.eq('tube_depth_class')&z.normalized_value.isin(['absent_or_open','shallow','deep']))]
    assert not z.duplicated(['accepted_species','trait_name']).any()
    v=z.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=['floral_symmetry','tube_depth_class']);v=v.loc[v.index.to_series().str.match(r'^[A-Z][A-Za-z-]+\s+[a-z][A-Za-z-]+')]
    A=v.floral_symmetry.eq('actinomorphic').to_numpy(int); O=v.tube_depth_class.isin(['absent_or_open','shallow']).to_numpy(int); C=np.column_stack([A*(1-O),(1-A)*(1-O),A*O,(1-A)*O]).astype(float)
    q=f.merge(pd.Series(np.arange(len(v)),index=v.index,name='si'),left_on='accepted_species',right_index=True,validate='many_to_one'); ids=sorted(q.island_id.unique());ix=pd.Series(np.arange(len(ids)),index=ids)
    M=sparse.csr_matrix((np.ones(len(q)),(q.island_id.map(ix),q.si)),shape=(len(ids),len(v)));assert M.nnz==len(q) and np.all(M.data==1)
    c=np.asarray(M@C); d=pd.DataFrame({'island_id':ids,'mi':np.arange(len(ids)),'carrier_n':c.sum(1),'deep_n':c[:,:2].sum(1),'shallow_n':c[:,2:].sum(1)});d['coverage']=d.carrier_n/d.island_id.map(f.groupby('island_id').size());d['log_carriers']=np.log(d.carrier_n)
    cols=[DIST,*COV,'log_carriers','coverage'];d=d.merge(geo[['island_id','analysis_regime','spatial_block',DIST,*COV]],on='island_id',validate='one_to_one');d[cols]=d[cols].apply(pd.to_numeric,errors='coerce');d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*cols,'spatial_block','analysis_regime']);d=d.loc[d.analysis_regime.eq('tropical')&d.spatial_block.astype(str).str.strip().ne('')&d.carrier_n.ge(10)&d.deep_n.ge(5)&d.shallow_n.ge(5)].sort_values('mi')
    c=c[d.mi.to_numpy(int)];y=c[:,0]/c[:,:2].sum(1)-c[:,2]/c[:,2:].sum(1);x=d[cols].to_numpy(float);sd=x.std(0);x=(x-x.mean(0))/sd;x[:,0]*=sd[0];b=float(np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0][1]);assert len(d)==257 and d.spatial_block.nunique()==66 and abs(b-.02762020672544175)<1e-10
    present=np.asarray(M[d.mi.to_numpy(int)].sum(0)).ravel()>0;assert present.sum()==718
    return set(d.island_id),set(map(norm,v.index)),set(map(norm,v.index[present])),b

def counts(ids,mode,breadth):
    ids=np.fromiter(ids,dtype=np.int64,count=len(ids)); valid=mode[ids]>=0
    ids=ids[valid];return np.bincount(4*breadth[ids]+mode[ids],minlength=20).reshape(5,4)

def compare(target,source,mode,breadth):
    assert not target&source
    a,b=counts(target,mode,breadth),counts(source,mode,breadth)
    n=a.sum(1);m=b.sum(1);w=np.minimum(n,m);k=w.sum()
    if n.sum()<10 or m.sum()<10 or k<10:return None
    used=w>0; matched=np.sum(w[used,None]*(a[used]/n[used,None]-b[used]/m[used,None]),0)/k
    return {'target_total':len(target),'source_total':len(source),'target_known':int(n.sum()),'source_known':int(m.sum()),'effective':int(k),'target_coverage':float(n.sum()/len(target)),'source_coverage':float(m.sum()/len(source)),'log_known_target':float(np.log(n.sum())),'raw':a.sum(0)/n.sum()-b.sum(0)/m.sum(),'matched':matched}

def run(root):
    for p,h in PINS.items():assert sha(root/p)==h,p
    f=pd.read_csv(root/'chapter1_status_flora.csv.gz',dtype=str); ledger=pd.read_csv(root/'direct_only_trait_ledger.csv.gz',dtype=str);geo=pd.read_csv(root/'geography.csv',dtype={'island_id':str,'spatial_block':str});mainland=pd.read_csv(root/'mainland_flora.csv.gz',dtype=str,usecols=['entity_ID','work_species']); assign=pd.read_csv(root/'source_assignments.csv.gz',dtype=str)
    assert len(f)==1039757 and f.island_id.nunique()==4505 and not f.duplicated(['island_id','accepted_species']).any() and len(geo)==8264 and geo.island_id.is_unique
    assert len(mainland)==1666186 and mainland.entity_ID.nunique()==748 and not assign.duplicated(['island_id','source_mode','source_rank']).any()
    s8,paired,paired718,parent=pair_roster(f,ledger,geo)
    ext=pd.read_csv(root/'external_dispersal_full_index.tsv',sep='\t',header=None,names=['name','category'],dtype={'name':str,'category':int});assert len(ext)==35131 and ext.category.isin(range(4)).all() and ext.name.map(norm).eq(ext.name).all()
    ext=ext[ext.name.str.fullmatch(r'[^\s]+ [^\s]+')]; clash=set(ext.groupby('name').category.nunique().loc[lambda x:x>1].index);ext=ext[~ext.name.isin(clash)].drop_duplicates('name'); e=ext.set_index('name').category.to_dict()
    prior=set(e)&paired718;assert len(prior)==270
    # Keep all flora names in denominator; only exact binomial category matches enter analysis.
    f['name']=f.accepted_species.map(norm); mainland['name']=mainland.work_species.map(norm)
    dup_f=int(f.duplicated(['island_id','name']).sum()); dup_m=int(mainland.duplicated(['entity_ID','name']).sum())
    main=mainland[['entity_ID','name']].drop_duplicates(); universe=sorted(set(f.name)|set(main.name)); lookup={s:i for i,s in enumerate(universe)}
    f['id']=f.name.map(lookup);main=main.assign(id=main.name.map(lookup)); mode=np.array([e.get(s,-1) for s in universe],dtype=np.int8)
    breadth=np.zeros(len(universe),dtype=np.int8); bc=main.groupby('id').entity_ID.nunique(); breadth[bc.index]=np.searchsorted([1,3,10,30],bc.to_numpy(),side='left')
    paired_ids={lookup[s] for s in paired if s in lookup}; source_sets={k:set(v.id) for k,v in main.groupby('entity_ID')};
    @lru_cache(maxsize=512)
    def pool(entities):return set().union(*(source_sets.get(z,set()) for z in entities))
    AA=assign[assign.source_mode.isin(MODES)].copy();AA.source_rank=AA.source_rank.astype(int); sources={k:(tuple(v.sort_values('source_rank').entity_ID),v.sort_values('source_rank').entity_ID.iloc[0]) for k,v in AA.groupby(['island_id','source_mode'])}
    gg=geo.loc[geo.analysis_regime.eq('tropical'),['island_id','spatial_block',DIST,*COV]].copy();gg[[DIST,*COV]]=gg[[DIST,*COV]].apply(pd.to_numeric,errors='coerce');gg=gg.replace([np.inf,-np.inf],np.nan).dropna();gg=gg.loc[gg.spatial_block.astype(str).str.strip().ne('')].set_index('island_id')
    keys=[(m,s,c) for m in MODES for s in SCOPES for c in COHORTS]; results={k:[] for k in keys}; reasons={k:Counter() for k in keys}; total_tropical=0
    for i,v in f.groupby('island_id',sort=True):
        if i not in gg.index:continue
        total_tropical+=1;allnames=set(v.id); valid=v.origin_status.eq('native')&v.endemic_status.eq('nonendemic')&v.floristic_status.eq('native_nonendemic'); native=set(v.loc[valid,'id'])-set(v.loc[~valid,'id']); gd=gg.loc[i].to_dict()
        for m in MODES:
            asg=sources.get((i,m));
            for s in SCOPES:
                roster=native if s=='native_nonendemic' else allnames
                for c in COHORTS:
                    if c.startswith('s8') and i not in s8:continue
                    k=(m,s,c);r=roster-paired_ids if c.endswith('nonpaired') else roster
                    if asg is None:reasons[k]['no_source_assignment']+=1;continue
                    entities,first=asg;expected=5 if m=='geo_k5' else 10
                    if len(entities)!=expected or any(z not in source_sets for z in entities):reasons[k]['incomplete_source_assignment']+=1;continue
                    p=pool(tuple(sorted(entities)));tar=r&p;don=p-allnames
                    if c.endswith('nonpaired'):don=don-paired_ids
                    z=compare(tar,don,mode,breadth)
                    if z is None:reasons[k]['trait_or_breadth_support_failed']+=1;continue
                    results[k].append({'island_id':i,'first_source':first,**gd,**z,'source_listed_share':len(tar)/len(r)})
    out={'protocol_commit':'ba616a492602b31f5b45a70e57eea47cbc0c0c2e','inputs':PINS,'runtime':{'python':sys.version.split()[0],'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__},'source_index':{'rows':35131,'unique_exact_binomial_nonconflicting_names':len(e),'conflicting_names':len(clash),'source_duplicate_normalized_entity_names':dup_m,'island_duplicate_normalized_names':dup_f,'exact_s8_718_matches':len(prior)},'s8_replay':{'islands':len(s8),'slope':parent,'all_eligible_pair_names':len(paired)},'tropical_islands_with_complete_geography':total_tropical,'panels':{},'common_source_mode_panels':{},'protected_rows_released':False,'manuscript_changed':False}
    for k in keys:
        z=panel(results[k]);z['planned_islands']=len(s8) if k[2].startswith('s8') else total_tropical;z['failed_gates']=dict(reasons[k]);assert z['planned_islands']==len(results[k])+sum(reasons[k].values());out['panels']['/'.join(k)]=z
    for s in SCOPES:
        for c in COHORTS:
            a=results[(MODES[0],s,c)];b=results[(MODES[1],s,c)];common={x['island_id'] for x in a}&{x['island_id'] for x in b};out['common_source_mode_panels'][s+'/'+c]={m:panel([x for x in results[(m,s,c)] if x['island_id'] in common]) for m in MODES}
    return out

def main():
    p=argparse.ArgumentParser(__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();os.umask(0o077)
    # Synthetic two-bin composition closure and exact breadth conditioning.
    m=np.array([0,0,1,1,0,0,1,1]);b=np.array([0,0,0,0,1,1,1,1]);q=counts({0,1,4,6},m,b);assert q.sum()==4 and q[0,0]==2 and q[1,0]==1 and q[1,1]==1
    out=run(a.inputs);a.output.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    for k,v in out['panels'].items():
        print(k,v['eligible_islands'],v['blocks'] if 'blocks' in v else 0,v['status'],flush=True)
        if v['status']=='fit':print('mean',[(j,round(x['beta'],6),round(x['holm_p'],6)) for j,x in v['breadth_matched_mean'].items()],'slope',[(j,round(x['beta'],6),round(x['holm_p'],6)) for j,x in (v['gradient'] or {}).items()],flush=True)
    print('COMPLETE',a.output.stat().st_size,sha(a.output))

if __name__=='__main__': main()
