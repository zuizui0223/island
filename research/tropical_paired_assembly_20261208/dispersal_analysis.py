"""Fixed tropical S8 dispersal-category diagnostic; local, aggregate only."""
from coverage import *
from scipy.stats import t

def design(d):
    x=d[COLS].to_numpy(float);sd=x.std(0);assert np.all(sd>1e-12)
    x=(x-x.mean(0))/sd;x[:,0]*=sd[0]
    return np.column_stack([np.ones(len(x)),x])

def contrast(c):return c[:,0]/c[:,:2].sum(1)-c[:,2]/c[:,2:].sum(1)

def fit(x,y,blocks):
    n,k=x.shape;g=len(set(blocks));assert n>=50 and g>=10 and g>k and np.linalg.matrix_rank(x)==k
    b=np.linalg.lstsq(x,y,rcond=None)[0];e=y-x@b
    w=np.linalg.solve(x.T@x,np.eye(k)[1])
    u=(x@w)*e
    s=np.array([u[blocks==z].sum() for z in sorted(set(blocks))])*np.sqrt(g/(g-1)*(n-1)/(n-k))
    return summary(b[1],s,g),s

def summary(b,s,g):
    se=float(np.linalg.norm(s));critical=t.ppf(.975,g-1)
    return dict(beta=float(b),se=se,ci=[float(b-critical*se),float(b+critical*se)],p=float(2*t.sf(abs(b/se),g-1)) if se>0 else None)

def holm(ps):
    p=np.asarray(ps);idx=np.argsort(p);out=np.empty(len(p));out[idx]=np.minimum(1,np.maximum.accumulate(p[idx]*(len(p)-np.arange(len(p)))))
    return out

def main():
    fl,d,v,m,C,X,parent=prep();s=pd.read_csv(ROOT/'public_matches.tsv',sep='\t',header=None,names=['name','category']);assert len(s)==270 and s.name.is_unique and s.category.isin(CATEGORIES).all()
    assert fnv32('\n'.join(sorted('\t'.join(r) for r in s.to_numpy())))=='028743ef'
    cats=v.index.to_series().map(norm).map(s.set_index('name').category);known=cats.notna().to_numpy();assert known.sum()==270
    all_counts=np.asarray(m@C);known_counts=np.asarray(m@(C*known[:,None]));mask=(known_counts[:,:2].sum(1)>=5)&(known_counts[:,2:].sum(1)>=5)
    assert mask.sum()==176 and d.loc[mask,'spatial_block'].nunique()==62
    mm=m[mask];present=np.asarray(mm.sum(0)).ravel()>0;assert int((present&known).sum())==265
    kc=known_counts[mask];ac=all_counts[mask];blocks=d.loc[mask,'spatial_block'].to_numpy(str);g=len(set(blocks));oldX=X[mask];dnew=d.loc[mask].copy();dnew['carrier_n']=kc.sum(1);dnew['log_carriers']=np.log(dnew.carrier_n);dnew['coverage']=dnew.carrier_n/dnew.island_id.map(fl.groupby('island_id').size());newX=design(dnew)
    y=contrast(kc);all_y=contrast(ac);models={}
    for label,xx,yy in [('all_paired_same_islands',oldX,all_y),('dispersal_known_same_X',oldX,y),('dispersal_known_reaggregated',newX,y)]:models[label]=fit(xx,yy,blocks)[0]
    shares=[];labels=[];support={};cat_matrix={}
    for label in CATEGORIES:
        k=cats.eq(label).to_numpy();ct=np.asarray(mm@(C*k[:,None]));cat_matrix[label]=ct
        support[label]={'distinct_species':int((present&k).sum()),'deep_species':int((C[present&k,:2].sum())), 'shallow_species':int((C[present&k,2:].sum())), 'deep_islands':int((ct[:,:2].sum(1)>0).sum()),'shallow_islands':int((ct[:,2:].sum(1)>0).sum())}
    assert np.allclose(sum(cat_matrix.values()),kc)
    for ix,depth in [(slice(0,2),'deep'),(slice(2,4),'shallow')]:
        for label in CATEGORIES[1:]:
            shares.append(cat_matrix[label][:,ix].sum(1)/kc[:,ix].sum(1));labels.append(depth+'_'+label)
    z=np.column_stack(shares)
    # Scaling for numerical conditioning only; no change of coefficient on log distance.
    assert np.all(z.std(0)>1e-12);z=(z-z.mean(0))/z.std(0)
    adjustedX=np.column_stack([newX,z]);adjustedOldX=np.column_stack([oldX,z]);
    base,u=fit(newX,y,blocks);adj,w=fit(adjustedX,y,blocks);oldbase,ou=fit(oldX,y,blocks);oldadj,ow=fit(adjustedOldX,y,blocks)
    slopes=[fit(newX,y0,blocks)[0] for y0 in shares];ps=holm([a['p'] for a in slopes]);tests={k:dict(a,holm_p=float(p)) for k,a,p in zip(labels,slopes,ps)}
    out={'status':'retrospective_diagnostic','parent_beta':parent,'islands':int(mask.sum()),'blocks':g,'models':models,'adjusted':adj,'adjusted_minus_baseline':summary(adj['beta']-base['beta'],w-u,g),'fixed_original_covariates_sensitivity':{'adjusted':oldadj,'difference':summary(oldadj['beta']-oldbase['beta'],ow-ou,g)},'mode_depth_associations':tests,'mode_depth_support':support,'design_condition_numbers':{'baseline':float(np.linalg.cond(newX)),'adjusted':float(np.linalg.cond(adjustedX))},'no_causal_claim':True,'primary_manuscript_changed':False}
    (ROOT/'dispersal_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2,allow_nan=False))

if __name__=='__main__':main()
