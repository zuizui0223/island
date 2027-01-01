"""Refit anonymized H1 likelihood designs and H2-H4 aggregate normal equations."""
import json,pathlib,sys,numpy as np
from scipy.stats import norm,t
from island_v2.chapter1_all_data_probability import _fit_single_beta_binomial
from island_v2.chapter1_h1_traitwise import cluster_inference
p=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
h1=[]
for f in sorted(p.glob('h1__*.npz')):
    z=np.load(f);X=np.column_stack([np.ones(len(z['y'])),z['X']]);names=['intercept']+['nuisance_'+str(i) for i in range(X.shape[1]-2)]+['isolation']
    fit=_fit_single_beta_binomial(z['y'],z['n'],X,names,max_iter=1500)
    if not fit['success']:fit=_fit_single_beta_binomial(z['y'],z['n'],X,names,max_iter=5000)
    assert fit['success'],f.name
    slope=len(names)-1; labels=z['c']; influences=np.array([fit['bread'][slope]@fit['score'][labels==g].sum(axis=0) for g in np.unique(labels)])
    r=cluster_inference(float(fit['theta'][slope]),influences,len(labels),len(fit['theta']))
    h1.append(dict(label=f.stem,n_islands=len(labels),n_species_trials=int(z['n'].sum()),**r))
    print(f.stem,r['estimate'],r['p_two_sided'],flush=True)
models=[]
for l in (p/'moments.jsonl').open():
    d=json.loads(l);A=np.array(d['A']);b=np.array(d['b']);n=d['n'];g=d['g'];k=len(b)
    bread=np.linalg.inv(A) if d['kind']=='wls' else np.linalg.pinv(A)
    beta=bread@b;assert np.allclose(beta,d['score_evaluation_beta'],atol=1e-8,rtol=1e-8),d['label']
    meat=np.array(d['cluster_score_meat_at_beta']);V=bread@meat@bread*g/(g-1)*(n-1)/(n-k)
    se=np.sqrt(np.maximum(np.diag(V),0));dist=t(g-1) if d['kind']=='ols_t' else norm
    with np.errstate(divide='ignore',invalid='ignore'):pv=2*dist.sf(np.abs(beta/se))
    rows={name:dict(estimate=float(b),se=float(s),p=float(pv)) for name,b,s,pv in zip(d['names'],beta,se,pv)}
    models.append(dict(label=d['label'],n=n,g=g,coefficients=rows,extra=d['extra']))
assert len(h1)==16 and len(models)==41
(out/'h1.json').write_text(json.dumps(h1,indent=2)+'\n');(out/'h2_h3_h4.json').write_text(json.dumps(models,indent=2)+'\n')
