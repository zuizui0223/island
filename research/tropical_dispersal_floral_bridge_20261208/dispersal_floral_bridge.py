"""Private fixed nonpaired dispersal/floral bridge; no protected rows exported."""
from __future__ import annotations
import argparse, hashlib, importlib.util, json, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(path,name,blob):
    raw=path.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==blob
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def fit(X,y,blocks):
    n,k=X.shape;g=len(set(blocks));assert n>=50 and g>=10 and g>k and np.linalg.matrix_rank(X)==k
    beta=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@beta;W=X@np.linalg.inv(X.T@X);U=W*e[:,None]
    S=np.stack([U[blocks==b].sum(0) for b in sorted(set(blocks))])*np.sqrt(g/(g-1)*(n-1)/(n-k))
    return beta,S

def summary(b,s,g):
    se=float(np.linalg.norm(s));c=t.ppf(.975,g-1)
    return {'beta':float(b),'se':se,'ci':[float(b-c*se),float(b+c*se)],'p':float(2*t.sf(abs(b/se),g-1)) if se>1e-14 else 1.}

def scaled(a):
    a=np.asarray(a,float);sd=a.std(0);assert np.isfinite(a).all() and np.all(sd>1e-12);return (a-a.mean(0))/sd

def main():
    p=argparse.ArgumentParser(__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--whole-script',type=Path,required=True);p.add_argument('--pair-script',type=Path,required=True);p.add_argument('--previous',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();os.umask(0o077)
    w=load(a.whole_script,'whole','887804a2eea7324bd19845721e645807e3385e22');c=load(a.pair_script,'paired','0c61d82431b8bc79aed8361c526a4aa03fe865a7');c.ROOT=a.inputs
    assert sha(a.previous)=='b2aa621ab106db7cba42d6c2f46ebf9e2af95a805ce34e4d06472a929e6268c9';prev=json.loads(a.previous.read_text())
    # Capture the original in-memory eligible rows on the common-mode panels.
    records=[];original=w.panel
    def capture(rows):
        records.append(rows);return original(rows)
    w.panel=capture;check=w.run(a.inputs);assert len(records)==32
    # Verify all previous numeric fields with unchanged scope and tolerance.
    def equal(x,y):
        if isinstance(y,dict):assert x.keys()==y.keys();[equal(x[k],v) for k,v in y.items()]
        elif isinstance(y,list):assert len(x)==len(y);[equal(i,j) for i,j in zip(x,y)]
        elif isinstance(y,float):assert np.isclose(x,y,rtol=0,atol=1e-10),(x,y)
        else:assert x==y,(x,y)
    equal(check['panels'],prev['panels']);equal(check['common_source_mode_panels'],prev['common_source_mode_panels'])
    print('Parent whole-flora panels reproduced',flush=True)
    fl,d,v,m,C,X,beta=c.prep();yall=np.asarray(m@C);yall=yall[:,0]/yall[:,:2].sum(1)-yall[:,2]/yall[:,2:].sum(1)
    assert len(d)==257 and d.island_id.is_unique and abs(beta-.02762020672544175)<1e-10
    by={k:i for i,k in enumerate(d.island_id)};out=[]
    for scope,expected,blocks_expected in [('all_recorded',256,66),('native_nonendemic',78,33)]:
        # run() appends common-mode panels in SCOPES, COHORTS, MODES order.
        pos=16+(w.SCOPES.index(scope)*len(w.COHORTS)+w.COHORTS.index('s8_nonpaired'))*len(w.MODES)
        for mi,mode in enumerate(w.MODES):
            df=pd.DataFrame(records[pos+mi]).sort_values('island_id');assert len(df)==expected and df.island_id.is_unique
            idx=np.array([by[i] for i in df.island_id]);blocks=df.spatial_block.to_numpy(str);g=len(set(blocks));assert g==blocks_expected and np.array_equal(blocks,d.iloc[idx].spatial_block.to_numpy(str))
            y=yall[idx];xx=X[idx];z=np.stack(df.matched);assert np.allclose(z.sum(1),0,atol=1e-12)
            base=np.column_stack([xx,scaled(df[['log_known_target','target_coverage','source_coverage','source_listed_share']])]);adj=np.column_stack([base,scaled(z[:,1:])]);ob,oscore=fit(xx,y,blocks);b,s=fit(base,y,blocks);bb,ss=fit(adj,y,blocks)
            tests={name:summary(bb[-3+i],ss[:,-3+i],g) for i,name in enumerate(w.CATS[1:])};tests['distance_change']=summary(bb[1]-b[1],ss[:,1]-s[:,1],g)
            for rr,pp in zip(tests.values(),w.holm([r['p'] for r in tests.values()])):rr['holm_p']=float(pp)
            rec={'scope':scope,'source_mode':mode,'islands':len(df),'blocks':g,'original_s8':summary(ob[1],oscore[:,1],g),'support_adjusted_baseline':summary(b[1],s[:,1],g),'dispersal_adjusted':summary(bb[1],ss[:,1],g),'tests':tests,'mode_predictor_sd':dict(zip(w.CATS,z.std(0).tolist())),'median_target_coverage':float(df.target_coverage.median()),'median_source_coverage':float(df.source_coverage.median()),'median_source_listed_share':float(df.source_listed_share.median()),'condition_numbers':[float(np.linalg.cond(x)) for x in [xx,base,adj]]}
            out.append(rec);print(json.dumps(rec,allow_nan=False),flush=True)
    result={'protocol_commit':'b84fbbd4b1dd833c9acf2b10d2bf27db9d896a3b','all_prior_32_panels_reproduced':True,'s8_parent_beta':beta,'panels':out,'protected_rows_released':False,'manuscript_changed':False}
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print('COMPLETE',sha(a.output),flush=True)
if __name__=='__main__':main()
