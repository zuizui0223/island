"""Source-relative life-history composition, excluding focal floral carriers where specified."""
import argparse, hashlib, json, os, sys
from collections import Counter
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from parent import ROOT, COLS, norm, prep, PINS
from coverage import load_life, CATS, PIN
from models import fit, stat, scaled, contrast, compare_models, add_holm, self_test

MODES=('geo_k5','geo50_climate10')
SCOPES=('native_nonendemic','all_recorded')
COHORTS=('whole','s8','whole_nonpaired','s8_nonpaired')
GEO=COLS[:6]

def count(ids,code,breadth):
    a=np.fromiter(ids,dtype=np.int64,count=len(ids));a=a[code[a]>=0];return np.bincount(3*breadth[a]+code[a],minlength=15).reshape(5,3)

def compare(target,source,code,breadth):
    assert not target&source
    return compare_counts(count(target,code,breadth),count(source,code,breadth),len(target),len(source))

def compare_counts(a,b,target_total,source_total):
    assert np.all(a>=0) and np.all(b>=0)
    n=a.sum(1);m=b.sum(1);w=np.minimum(n,m);k=w.sum()
    if n.sum()<10 or m.sum()<10 or k<10:return None
    used=w>0;delta=np.sum(w[used,None]*(a[used]/n[used,None]-b[used]/m[used,None]),0)/k;raw=a.sum(0)/n.sum()-b.sum(0)/m.sum();assert abs(delta.sum())<1e-12 and abs(raw.sum())<1e-12
    return dict(target_total=target_total,source_total=source_total,target_known=int(n.sum()),source_known=int(m.sum()),effective=int(k),target_coverage=float(n.sum()/target_total),source_coverage=float(m.sum()/source_total),log_known_target=float(np.log(n.sum())),raw=raw,matched=delta)

def source_panel(rows):
    n=len(rows);r={'eligible_islands':n,'status':'insufficient_support'}
    if not n:return r
    df=pd.DataFrame(rows).sort_values('island_id');b=df.spatial_block.to_numpy(str);g=len(set(b));r['blocks']=g
    for k in ['target_total','source_total','target_known','source_known','effective','target_coverage','source_coverage','source_listed_share']:r[k+'_median']=float(df[k].median())
    if n<50 or g<10:return r
    Y=np.stack(df.matched);raw=np.stack(df.raw);r['status']='fit'
    for name,y in [('matched_mean',Y),('raw_mean',raw)]:
        beta,s=fit(np.ones((n,1)),y,b);r[name]=add_holm({k:stat(beta[0,i],s[:,0,i],g) for i,k in enumerate(CATS)})
    z=df[[*GEO,'log_known_target','target_coverage','source_coverage']].to_numpy(float);sd=z.std(0)
    if np.any(sd<=1e-12):r['gradient_status']='constant_predictor';return r
    z=(z-z.mean(0))/sd;z[:,0]*=sd[0];X=np.column_stack([np.ones(n),z])
    if g<=X.shape[1] or np.linalg.matrix_rank(X)!=X.shape[1]:r['gradient_status']='rank_or_cluster';return r
    beta,s=fit(X,Y,b);r['gradient']=add_holm({k:stat(beta[1,i],s[:,1,i],g) for i,k in enumerate(CATS)});r['gradient_status']='fit'
    for col in ['spatial_block','first_source']:
        labels=df[col].to_numpy(str);vals=np.stack([Y[labels==u].mean(0) for u in sorted(set(labels))]);m=len(vals);r[col+'_equal_mean']=dict(zip(CATS,vals.mean(0).tolist()));r[col+'_groups']=m
        if m>1:
            loo=(vals.sum(0)-vals)/(m-1);r[col+'_delete_range']=dict(zip(CATS,np.stack([loo.min(0),loo.max(0)],1).tolist()))
    return r

def whole_flora(root,fl,geo,d,paired,maps):
    mainland=pd.read_csv(root/'mainland.csv.gz',dtype=str,usecols=['entity_ID','work_species']);assign=pd.read_csv(root/'assign.csv.gz',dtype=str)
    assert len(mainland)==1666186 and mainland.entity_ID.nunique()==748 and not assign.duplicated(['island_id','source_mode','source_rank']).any()
    f=fl.copy();f['name']=f.accepted_species.map(norm);mainland['name']=mainland.work_species.map(norm);dup_f=int(f.duplicated(['island_id','name']).sum());dup_m=int(mainland.duplicated(['entity_ID','name']).sum());main=mainland[['entity_ID','name']].drop_duplicates();universe=sorted(set(f.name)|set(main.name));lookup={s:i for i,s in enumerate(universe)};f['id']=f.name.map(lookup);main=main.assign(id=main.name.map(lookup));e=maps['joint'].map({k:i for i,k in enumerate(CATS)}).to_dict();code=np.array([e.get(s,-1) for s in universe],dtype=np.int8)
    breadth=np.zeros(len(universe),dtype=np.int8);bc=main.groupby('id').entity_ID.nunique();breadth[bc.index]=np.searchsorted([1,3,10,30],bc.to_numpy(),side='left');paired_ids={lookup[s] for s in paired if s in lookup};source_sets={k:set(v.id) for k,v in main.groupby('entity_ID')}
    @lru_cache(maxsize=512)
    def pool(entities):
        p=set().union(*(source_sets[z] for z in entities));q=p-paired_ids
        return p,q,count(p,code,breadth),count(q,code,breadth)
    aa=assign[assign.source_mode.isin(MODES)].copy();aa.source_rank=aa.source_rank.astype(int);sources={k:(tuple(v.sort_values('source_rank').entity_ID),v.sort_values('source_rank').entity_ID.iloc[0]) for k,v in aa.groupby(['island_id','source_mode'])}
    gg=geo.loc[geo.analysis_regime.eq('tropical'),['island_id','spatial_block',*GEO]].copy();gg[GEO]=gg[GEO].apply(pd.to_numeric,errors='coerce');gg=gg.replace([np.inf,-np.inf],np.nan).dropna();gg=gg.loc[gg.spatial_block.astype(str).str.strip().ne('')].set_index('island_id');s8=set(d.island_id)
    keys=[(mode,scope,cohort) for mode in MODES for scope in SCOPES for cohort in COHORTS];rows={k:[] for k in keys};reasons={k:Counter() for k in keys};total=0
    for i,v in f.groupby('island_id',sort=True):
        if i not in gg.index:continue
        total+=1;allnames=set(v.id);valid=v.origin_status.eq('native')&v.endemic_status.eq('nonendemic')&v.floristic_status.eq('native_nonendemic');native=set(v.loc[valid,'id'])-set(v.loc[~valid,'id']);gd=gg.loc[i].to_dict()
        for mode in MODES:
            asg=sources.get((i,mode));failure=None
            if asg is None:failure='no_assignment'
            else:
                ents,first=asg
                if len(ents)!=(5 if mode=='geo_k5' else 10) or any(z not in source_sets for z in ents):failure='incomplete_assignment'
            if failure:
                for scope in SCOPES:
                    for cohort in COHORTS:
                        if not cohort.startswith('s8') or i in s8:reasons[(mode,scope,cohort)][failure]+=1
                continue
            p,q,pc,qc=pool(tuple(sorted(ents)))
            for nonpaired,ps,cs in [(False,p,pc),(True,q,qc)]:
                # The full candidate-only count is cached candidate counts minus the exact all-flora intersection.
                observed=allnames&ps;dc=cs-count(observed,code,breadth);dn=len(ps)-len(observed)
                for scope in SCOPES:
                    roster=native if scope=='native_nonendemic' else allnames
                    r=roster-paired_ids if nonpaired else roster;tar=r&ps
                    z=compare_counts(count(tar,code,breadth),dc,len(tar),dn)
                    # Check exact equality to the original direct set-difference method on early islands.
                    if total<=5:
                        old=compare(tar,ps-allnames,code,breadth)
                        assert (z is None)==(old is None)
                        if z is not None:
                            assert all(np.allclose(z[k],old[k],atol=1e-12,rtol=0) for k in z)
                    for cohort in (('whole_nonpaired','s8_nonpaired') if nonpaired else ('whole','s8')):
                        if cohort.startswith('s8') and i not in s8:continue
                        k=(mode,scope,cohort)
                        if z is None:reasons[k]['support_failed']+=1;continue
                        rows[k].append(dict(island_id=i,first_source=first,**gd,**z,source_listed_share=len(tar)/len(r)))
        if total%250==0:print('PREPARED',total,'tropical islands',flush=True)
    panels={};common_rows={};common={}
    for k in keys:
        r=source_panel(rows[k]);r['planned_islands']=len(s8) if k[2].startswith('s8') else total;r['failed_gates']=dict(reasons[k]);assert r['planned_islands']==len(rows[k])+sum(reasons[k].values());panels['/'.join(k)]=r
        print('SOURCE','/'.join(k),r['eligible_islands'],r.get('blocks'),{j:(v['beta'],v['holm_p']) for j,v in r.get('matched_mean',{}).items()},'gradient',{j:(v['beta'],v['holm_p']) for j,v in r.get('gradient',{}).items()},flush=True)
    for scope in SCOPES:
        for cohort in COHORTS:
            a=rows[(MODES[0],scope,cohort)];b=rows[(MODES[1],scope,cohort)];ids={v['island_id'] for v in a}&{v['island_id'] for v in b}
            for mode in MODES:
                k=(mode,scope,cohort);common_rows[k]=[v for v in rows[k] if v['island_id'] in ids];common['/'.join(k)]=source_panel(common_rows[k])
    return {'tropical_islands':total,'normalized_duplicate_records':[dup_f,dup_m],'panels':panels,'common':common},common_rows

def bridge_panels(common,d,m,C,X):
    yall=contrast(np.asarray(m@C));index={v:i for i,v in enumerate(d.island_id)};out={}
    for scope in ('all_recorded','native_nonendemic'):
        for mode in MODES:
            key='/'.join((scope,mode));rows=common[(mode,scope,'s8_nonpaired')];n=len(rows);r=dict(islands=n,status='insufficient_support')
            if not rows:out[key]=r;continue
            df=pd.DataFrame(rows).sort_values('island_id');blocks=df.spatial_block.to_numpy(str);g=len(set(blocks));r['blocks']=g
            if n<50 or g<10:out[key]=r;continue
            idx=np.array([index[i] for i in df.island_id]);assert np.array_equal(blocks,d.iloc[idx].spatial_block.to_numpy(str));y=yall[idx];xx=X[idx];z=np.stack(df.matched);assert np.allclose(z.sum(1),0,atol=1e-12)
            base=np.column_stack([xx,scaled(df[['log_known_target','target_coverage','source_coverage','source_listed_share']])]);adj=np.column_stack([base,scaled(z[:,[0,2]])])
            if g<=adj.shape[1] or np.linalg.matrix_rank(adj)!=adj.shape[1]:r['status']='rank_or_cluster';out[key]=r;continue
            r.update(compare_models(base,adj,y,blocks,('annual_herb','woody_perennial')));b,s=fit(xx,y,blocks);r['original_same_islands']=stat(b[1,0],s[:,1,0],g);r['median_target_coverage']=float(df.target_coverage.median());r['median_source_coverage']=float(df.source_coverage.median());r['status']='fit';out[key]=r;print('BRIDGE',key,json.dumps(r,allow_nan=False),flush=True)
    return out

def main():
    p=argparse.ArgumentParser(__doc__);p.add_argument('--inputs',type=Path,default=ROOT);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();os.umask(0o077);self_test()
    fl,geo,d,v,m,C,X,beta,paired=prep(a.inputs);maps,source=load_life(a.inputs);whole,common=whole_flora(a.inputs,fl,geo,d,paired,maps);bridge=bridge_panels(common,d,m,C,X)
    result={'protocol_commit':'c68990c2ed8e5ceb0a07f71fed26b49f7cac7f28','inputs':PINS|{'life.csv':PIN},'runtime':dict(python=sys.version.split()[0],numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),'parent_slope':beta,'source':source,'whole_flora':whole,'bridge':bridge,'protected_rows_released':False,'scientific_selector_changed':False,'manuscript_changed':False}
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('COMPLETE',a.output.stat().st_size,hashlib.sha256(a.output.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
