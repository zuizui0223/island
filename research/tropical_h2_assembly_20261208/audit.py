"""Private tropical S8 genus accounting and fixed October ocean-species diagnostic.
No species/island-level outputs in aggregate receipt. Named genus summary private only.
Reconstructs S8 from original source hashes and checks fixed parent estimates.
"""
from pathlib import Path
import argparse, hashlib, json, os
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import t

LOCK = {"flora.csv.gz":"6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a",
        "ledger.csv.gz":"9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745",
        "geo.csv":"08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7"}
OCEAN_BLOB = "216942e28b56cde4530b761002164a4d489c86cc"
DIST = "log_distance_to_continent_km"
COLS = [DIST,"log_island_area_km2", "climate_pc1", "climate_pc2", "climate_pc3", "climate_pc4", "log_carriers", "coverage"]
PARENTS = [(False,10,257,66,718,.02762020672544175), (False,30,122,49,684,.023451866728747193), (True,10,62,30,134,-.0007223441697008538)]

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def genus(names): return names.str.extract(r"^([A-Z][A-Za-z-]+)\s+[a-z][A-Za-z-]+",expand=False)

def pair_data(flora, ledger, geo, high):
    traits = ["floral_symmetry", "tube_depth_class"]
    z = ledger.loc[ledger.trait_name.isin(traits)&ledger.evidence_scope.eq("species_direct")&ledger.evidence_quality.isin(["high"] if high else ["high","medium"])&ledger.normalized_value.notna(),["accepted_species","trait_name","normalized_value"]].copy()
    z.normalized_value = z.normalized_value.str.strip()
    z = z[(z.trait_name.eq(traits[0])&z.normalized_value.isin(["actinomorphic","zygomorphic"]))|(z.trait_name.eq(traits[1])&z.normalized_value.isin(["absent_or_open","shallow","deep"]))]
    assert not z.duplicated(["accepted_species","trait_name"]).any()
    v = z.pivot(index="accepted_species",columns="trait_name",values="normalized_value").dropna(subset=traits)
    g = genus(v.index.to_series()); v=v.loc[g.notna()].copy();v["genus"]=g.loc[g.notna()]
    A = v[traits[0]].eq("actinomorphic").to_numpy(int); O = v[traits[1]].isin(["absent_or_open","shallow"]).to_numpy(int)
    C = np.column_stack([A*(1-O),(1-A)*(1-O),A*O,(1-A)*O]).astype(float)
    q = flora.merge(pd.Series(np.arange(len(v)),index=v.index,name="si"),left_on="accepted_species",right_index=True,validate="many_to_one")
    ids = sorted(q.island_id.unique()); ix = pd.Series(np.arange(len(ids)),index=ids)
    M = sparse.csr_matrix((np.ones(len(q)),(q.island_id.map(ix),q.si)),shape=(len(ids),len(v)))
    assert M.nnz==len(q) and np.all(M.data==1)
    counts=np.asarray(M@C);n=counts.sum(1)
    d=pd.DataFrame({"island_id":ids,"mi":np.arange(len(ids)),"carrier_n":n,"deep_n":counts[:,:2].sum(1),"shallow_n":counts[:,2:].sum(1)})
    d["coverage"]=d.carrier_n/d.island_id.map(flora.groupby("island_id").size());d["log_carriers"]=np.log(d.carrier_n)
    d=d.merge(geo[["island_id","analysis_regime","spatial_block",*COLS[:6]]],on="island_id",validate="one_to_one")
    for c in COLS[:6]:d[c]=pd.to_numeric(d[c],errors="coerce")
    d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[*COLS,"spatial_block","analysis_regime"])
    d=d.loc[d.analysis_regime.eq("tropical")&d.spatial_block.astype(str).str.strip().ne("")]
    return v,C,M,d

def design(d):
    a=d[COLS].to_numpy(float);sd=a.std(0);assert np.all(sd>1e-12)
    a=(a-a.mean(0))/sd;a[:,0]*=sd[0];return np.column_stack([np.ones(len(a)),a])
def fit(X,Y,b):
    Y=np.asarray(Y,float);Y=Y[:,None] if Y.ndim==1 else Y
    n,k=X.shape;g=len(set(b));assert n>=50 and g>=10 and g>k and np.linalg.matrix_rank(X)==k
    inv=np.linalg.inv(X.T@X);B=inv@X.T@Y;E=Y-X@B;u=(X@inv[:,1])[:,None]*E
    sums=np.stack([u[b==z].sum(0) for z in sorted(set(b))]);se=np.sqrt(np.sum(sums*sums,axis=0)*g/(g-1)*(n-1)/(n-k));crit=t.ppf(.975,g-1)
    return [dict(beta=float(x),se=float(s),ci=[float(x-crit*s),float(x+crit*s)],p=float(2*t.sf(abs(x/s),g-1)) if s>1e-14 else None) for x,s in zip(B[1],se)]
def contrast(c):return c[:,0]/c[:,:2].sum(1)-c[:,2]/c[:,2:].sum(1)
def holm(x):
    vals=[1 if v is None else v for v in x];order=np.argsort(vals);a=np.empty(len(vals));prev=0.
    for i,j in enumerate(order):prev=max(prev,min(1.,vals[j]*(len(vals)-i)));a[j]=prev
    return a.tolist()

def panel(flora,v,C,M,d,ocean,high,nmin,expected):
    n,g,sp,beta=expected
    d=d.loc[d.carrier_n.ge(nmin)&d.deep_n.ge(5)&d.shallow_n.ge(5)].sort_values("mi").copy()
    X=design(d);b=d.spatial_block.to_numpy(str);m=M[d.mi.to_numpy(int)];c=np.asarray(m@C);D=contrast(c)
    assert len(d)==n and len(set(b))==g and np.count_nonzero(np.asarray(m.sum(0)).ravel())==sp
    orig=fit(X,D,b)[0];assert np.isclose(orig['beta'],beta,rtol=0,atol=1e-10),orig
    observed=np.flatnonzero(np.asarray(m.sum(0)).ravel()>0);genera=np.array(sorted(v.genus.iloc[observed].unique()));gix=pd.Series(np.arange(len(genera)),index=genera)
    ids=np.flatnonzero(v.genus.isin(genera));G=sparse.csr_matrix((np.ones(len(ids)),(ids,v.genus.iloc[ids].map(gix))),shape=(len(v),len(genera)))
    RD=np.asarray(m.multiply(C[:,0])@G.toarray());RS=np.asarray(m.multiply(C[:,2])@G.toarray());contrib=RD/c[:,:2].sum(1)[:,None]-RS/c[:,2:].sum(1)[:,None]
    assert np.allclose(contrib.sum(1),D,atol=1e-12);bs=np.array([a['beta'] for a in fit(X,contrib,b)]);assert np.isclose(bs.sum(),orig['beta'],atol=1e-12)
    fl=flora.loc[flora.island_id.isin(d.island_id)].copy();fl['genus']=genus(fl.accepted_species);fl['paired']=fl.accepted_species.isin(v.index);fl['ocean']=fl.accepted_species.isin(ocean)
    denom=fl.groupby('island_id').size().reindex(d.island_id).to_numpy();non=fl.loc[~fl.paired];dn=non.groupby('island_id').size().reindex(d.island_id,fill_value=0).to_numpy();assert np.all(dn>0)
    def genus_share(f,den):return f.groupby(['island_id','genus']).size().unstack(fill_value=0).reindex(index=d.island_id,columns=genera,fill_value=0).to_numpy()/den[:,None]
    whole=genus_share(fl,denom);other=genus_share(non,dn)
    bw=np.array([r['beta'] for r in fit(X,whole,b)]);bn=np.array([r['beta'] for r in fit(X,other,b)])
    def group_share(f,den):return f.loc[f.ocean].groupby('island_id').size().reindex(d.island_id,fill_value=0).to_numpy()/den
    wf=fit(X,group_share(fl,denom),b)[0];nf=fit(X,group_share(non,dn),b)[0];adjust=holm([wf['p'],nf['p']]);wf['holm_p']=adjust[0];nf['holm_p']=adjust[1]
    oo=v.index.isin(ocean);oc=np.asarray(m@ (C*oo[:,None]));oc_contrib=oc[:,0]/c[:,:2].sum(1)-oc[:,2]/c[:,2:].sum(1)
    o_fit=fit(X,oc_contrib,b)[0];rem=c-oc;mask=(rem[:,:2].sum(1)>=5)&(rem[:,2:].sum(1)>=5)
    # Same original cohort, same X and fixed geographic nuisance columns; original support rechecked.
    excl={"islands":int(mask.sum()),"blocks":len(set(b[mask]))}
    if mask.sum()>=50 and len(set(b[mask]))>X.shape[1]:
        d0=D[mask];d1=contrast(rem[mask]);rr=fit(X[mask],np.column_stack([d0,d1,d1-d0]),b[mask]);excl.update(baseline=rr[0],removed=rr[1],paired_change=rr[2]);dr=d.loc[mask].copy();dr['carrier_n']=rem[mask].sum(1);dr['coverage']=dr.carrier_n/denom[mask];dr['log_carriers']=np.log(dr.carrier_n);excl['recomputed_carrier_covariates']=fit(design(dr),d1,b[mask])[0]
    idx=np.argsort(-bs); positive=bs[bs>0].sum();negative=bs[bs<0].sum();
    private=pd.DataFrame({'genus':genera,'contribution_beta':bs,'all_flora_share_beta':bw,'nonpaired_share_beta':bn,'paired_occurrences':np.asarray(m@G.toarray()).sum(0).astype(int),'island_support':np.count_nonzero(m@G.toarray(),axis=0)})
    private=private.sort_values('contribution_beta',ascending=False)
    summary={"scope":"high_only" if high else "all_recorded","nmin":nmin,"islands":n,"blocks":g,"paired_species":sp,"genera":len(genera),"original":orig,"sum_genus_slopes":float(bs.sum()),"positive_contributions":float(positive),"negative_contributions":float(negative),"positive_genera":int((bs>1e-12).sum()),"negative_genera":int((bs<-1e-12).sum()),"top5_share_positive":float(bs[idx[:5]].sum()/positive),"top10_share_positive":float(bs[idx[:10]].sum()/positive),"top10_positive_full_flora_slopes_positive":int((bw[idx[:10]]>0).sum()),"top10_positive_nonpaired_slopes_positive":int((bn[idx[:10]]>0).sum()),"ocean_full_flora":{"species":int(fl.loc[fl.ocean,'accepted_species'].nunique()),"occurrences":int(fl.ocean.sum()),"all_occurrences":len(fl),"islands_with_group":int(fl.loc[fl.ocean,'island_id'].nunique()),**wf},"ocean_nonpaired_flora":{"species":int(non.loc[non.ocean,'accepted_species'].nunique()),"occurrences":int(non.ocean.sum()),"all_occurrences":len(non),**nf},"ocean_paired":{"species":int((oo & (np.asarray(m.sum(0)).ravel()>0)).sum()),"occurrences":int(oc.sum()),"all_paired_occurrences":int(c.sum()),"four_cells":[int(x) for x in oc.sum(0)],"additive_contribution":o_fit},"exclusion":excl}
    return summary,private

def main():
    p=argparse.ArgumentParser(__doc__);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();os.umask(0o077);a.output.mkdir(mode=0o700,exist_ok=False)
    for name,digest in LOCK.items():assert sha(a.inputs/name)==digest
    fl=pd.read_csv(a.inputs/'flora.csv.gz',dtype=str,usecols=['island_id','accepted_species','origin_status']);le=pd.read_csv(a.inputs/'ledger.csv.gz',dtype=str);geo=pd.read_csv(a.inputs/'geo.csv',dtype={'island_id':str,'spatial_block':str});assert len(fl)==1039757 and fl.island_id.nunique()==4505 and len(geo)==8264 and not fl.duplicated(['island_id','accepted_species']).any()
    raw=(a.inputs/'ocean.csv').read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==OCEAN_BLOB
    ocean=set(pd.read_csv(a.inputs/'ocean.csv').accepted_species);assert len(ocean)==13
    results=[]
    for high in [False,True]:
        v,C,M,d=pair_data(fl,le,geo,high)
        for h,nmin,*expected in PARENTS:
            if h!=high:continue
            out,priv=panel(fl,v,C,M,d,ocean,high,nmin,expected);results.append(out);priv.to_csv(a.output/(f'PRIVATE_{out["scope"]}_{nmin}_genus.csv'),index=False)
    summary={'input_hashes':LOCK,'ocean_config_git_blob':OCEAN_BLOB,'previous_set_outcome_informed':True,'panels':results,'literal_native_parent_gate':'44 islands; not fit','new_primary_result':False,'protected_rows_shared':False,'no_causal_claim':True}
    (a.output/'AGGREGATE.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(json.dumps(summary,indent=2,allow_nan=False))

if __name__=='__main__':main()
