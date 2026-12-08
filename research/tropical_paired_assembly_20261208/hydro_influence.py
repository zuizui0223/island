"""Fixed post-hoc hydrochory influence diagnostic; aggregate output only."""
import hashlib
import json
import numpy as np
import pandas as pd
from coverage import ROOT, CATEGORIES, norm, prep
from dispersal_analysis import design, contrast, fit, summary


def main():
    fl,d,v,m,C,X,parent=prep()
    p=ROOT/'public_matches.tsv'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='9a544f1f72de9034a8812ad7c942bbb25f03cabdaccc3fda6565833d623ea139'
    source=pd.read_csv(p,sep='\t',header=None,names=['name','category'])
    cats=v.index.to_series().map(norm).map(source.set_index('name').category)
    known=cats.notna().to_numpy()
    counts=np.asarray(m@(C*known[:,None]));mask=(counts[:,:2].sum(1)>=5)&(counts[:,2:].sum(1)>=5)
    assert known.sum()==270 and mask.sum()==176 and d.loc[mask,'spatial_block'].nunique()==62
    mm=m[mask];d=d.loc[mask].copy();kc=counts[mask];blocks=d.spatial_block.to_numpy(str)
    d['carrier_n']=kc.sum(1);d['log_carriers']=np.log(d.carrier_n);d['coverage']=d.carrier_n/d.island_id.map(fl.groupby('island_id').size())
    X=design(d);hydro=np.flatnonzero(cats.eq('Hydrochory').to_numpy()&(np.asarray(mm.sum(0)).ravel()>0))
    assert len(hydro)==6
    def cc(keep):
        return {a:np.asarray(mm@(C*(cats.eq(a).to_numpy()&keep)[:,None])) for a in CATEGORIES}
    def response(c,mask,exclude_hydro=False):
        kc=sum(c.values())[mask]
        y=contrast(kc);shares=[]
        for ix in (slice(0,2),slice(2,4)):
            for a in CATEGORIES[1:]:
                if exclude_hydro and a=='Hydrochory':continue
                shares.append(c[a][mask,ix].sum(1)/kc[:,ix].sum(1))
        z=np.column_stack(shares);sd=z.std(0)
        assert np.all(sd>1e-12)
        Z=np.column_stack([X[mask],(z-z.mean(0))/sd]);b=blocks[mask]
        bas,ib=fit(X[mask],y,b);adj,ia=fit(Z,y,b)
        return bas,adj,ib,ia
    def hydro_slopes(c,mask):
        kc=sum(c.values())[mask]
        return {depth:fit(X[mask],c['Hydrochory'][mask,ix].sum(1)/kc[:,ix].sum(1),blocks[mask])[0] for depth,ix in [('deep',slice(0,2)),('shallow',slice(2,4))]}
    orig=cc(known);base,adj,*_=response(orig,np.ones(len(d),bool))
    assert abs(base['beta']-.03422195607634601)<1e-10 and abs(adj['beta']-.02545680661853359)<1e-10
    rows=[]
    for j,remove in enumerate([np.array([h]) for h in hydro]+[hydro]):
        keep=known.copy();keep[remove]=False;new=cc(keep);nn=sum(new.values());ok=(nn[:,:2].sum(1)>=5)&(nn[:,2:].sum(1)>=5)
        row={'slot':j+1,'removed_species':len(remove),'islands':int(ok.sum()),'blocks':len(set(blocks[ok]))}
        if row['islands']<50 or row['blocks']<10 or row['blocks']<=X.shape[1]+6:
            rows.append(row|{'status':'insufficient_support'});continue
        try:
            b0,a0,ib0,ia0=response(orig,ok);b1,a1,ib1,ia1=response(new,ok,j==6);g=row['blocks']
            row.update(status='fit',matched_baseline=b0,matched_adjusted=a0,deleted_baseline=b1,deleted_adjusted=a1,deleted_minus_matched_adjusted=summary(a1['beta']-a0['beta'],ia1-ia0,g))
            if j!=6:row['hydrochory_slopes']=hydro_slopes(new,ok)
            else:row['hydrochory_slopes']='structural_zero_not_tested'
        except (AssertionError,np.linalg.LinAlgError) as exc:row.update(status='rank_or_support_failure',reason=type(exc).__name__)
        rows.append(row)
    out={'parent_islands':176,'parent_blocks':62,'original_baseline':base,'original_adjusted':adj,'species_deletions':rows,'no_causal_claim':True,'protected_names_exported':False}
    (ROOT/'hydro_influence_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2,allow_nan=False))

if __name__=='__main__':main()
