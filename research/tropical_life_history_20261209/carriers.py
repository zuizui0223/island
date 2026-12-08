"""Fixed life-history conditioning; no row-level outputs."""
import argparse,json,hashlib,os
from pathlib import Path
import numpy as np
from parent import ROOT, norm, design, prep
from coverage import load_life
from models import fit,stat,scaled,contrast,compare_models,add_holm,self_test

def run(root):
    fl,geo,d,v,m,C,X,beta,paired=prep(root);maps,source=load_life(root)
    results={};allc=np.asarray(m@C);all_y=contrast(allc);denom=fl.groupby('island_id').size()
    for key,levels,expected in [('joint',('annual_herb','woody_perennial'),(192,59,544)),('Woodiness',('Woody',),(226,63,572)),('LifeCycle',('Annual',),(205,61,593))]:
        code=v.index.to_series().map(norm).map(maps[key]);known=code.notna().to_numpy();counts=np.asarray(m@(C*known[:,None]));mask=(counts[:,:2].sum(1)>=5)&(counts[:,2:].sum(1)>=5);df=d.loc[mask].copy();blocks=df.spatial_block.to_numpy(str);g=len(set(blocks));present=np.asarray(m[mask].sum(0)).ravel()>0;assert (len(df),g,int((known&present).sum()))==expected
        kc=counts[mask];Y=contrast(kc);oldX=X[mask];df['carrier_n']=kc.sum(1);df['log_carriers']=np.log(df.carrier_n);df['coverage']=df.carrier_n/df.island_id.map(denom);base=design(df)
        z=[];labels=[];support={}
        for depth,ix in [('deep',slice(0,2)),('shallow',slice(2,4))]:
            for cat in levels:
                u=code.eq(cat).to_numpy();ct=np.asarray(m[mask]@(C*u[:,None]));name=depth+'_'+cat;z.append(ct[:,ix].sum(1)/kc[:,ix].sum(1));labels.append(name);support[name]={'species':int(C[present&u,ix].sum()),'islands':int((ct[:,ix].sum(1)>0).sum())}
        z=np.column_stack(z);adj=np.column_stack([base,scaled(z)]);r=compare_models(base,adj,Y,blocks,labels)
        b,s=fit(oldX,all_y[mask],blocks);r['original_same_islands']=stat(b[1,0],s[:,1,0],g);b,s=fit(oldX,Y,blocks);r['known_same_original_X']=stat(b[1,0],s[:,1,0],g)
        b,s=fit(base,z,blocks);r['composition_slopes']=add_holm({name:stat(b[1,i],s[:,1,i],g) for i,name in enumerate(labels)});r.update(islands=len(df),blocks=g,known_species=int((present&known).sum()),category_support=support,mean_shares=dict(zip(labels,z.mean(0).tolist())))
        results[key]=r;print('CARRIER',key,json.dumps(r,allow_nan=False),flush=True)
    return {'parent_slope':beta,'source':source,'carriers':results,'new_primary_result':False}

if __name__=='__main__':
    p=argparse.ArgumentParser(__doc__);p.add_argument('--inputs',type=Path,default=ROOT);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert not a.output.exists();os.umask(0o077);self_test();r=run(a.inputs);a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print('COMPLETE',hashlib.sha256(a.output.read_bytes()).hexdigest(),flush=True)
