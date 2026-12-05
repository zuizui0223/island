"""Status acquisition lower bound; no effect estimation or new status assignments."""
import argparse, hashlib, itertools, json, math, os
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import lil_matrix
INPUTS={
'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=('flower_primary_color','floral_form','floral_symmetry')
def genera(x):
    s=set()
    for v in x:
        w=str(v).strip().split()
        if len(w)>=2 and w[0][0].isalpha():s.add(w[0])
    return s

def load(root):
    for p,h in INPUTS.items():assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h
    l=pd.read_csv(root/next(iter(INPUTS)),usecols=['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality'])
    x=l[l.trait_name.isin(TRAITS)&l.evidence_scope.eq('species_direct')&l.evidence_quality.isin(['high','medium'])&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains('|',regex=False)]
    assert not x.duplicated(['accepted_species','trait_name']).any()
    tr=x.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=list(TRAITS));assert len(tr)==2234
    names=set(tr.index)
    f=pd.read_csv(root/'fixed/canonical/input/chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status'])
    f=f[f.accepted_species.isin(names)].copy();assert not f.isna().any().any() and not f.duplicated(['island_id','accepted_species']).any()
    counts=f.groupby('island_id').accepted_species.nunique();eligible=set(counts[counts>=30].index);f=f[f.island_id.isin(eligible)]
    assert len(eligible)==928 and f.origin_status.value_counts().to_dict()=={'unresolved':71745,'native':7536,'introduced':2354}
    geo=pd.read_csv(root/'fixed/isolation/results/purpose_shortest_island_data.csv',usecols=['island_id','analysis_regime','spatial_block','island_latitude','island_longitude']).drop_duplicates().set_index('island_id');assert geo.index.is_unique
    s=pd.read_csv(root/'fixed/source/result/island_source_assignments.csv.gz',usecols=['island_id','source_mode','source_rank','entity_ID'])
    s=s[s.island_id.isin(eligible)&s.source_mode.eq('geo_k5')&s.source_rank.between(1,5)];assert not s.duplicated(['island_id','source_rank']).any()
    donors=s.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict()
    m=pd.read_csv(root/'fixed/source/source/gift_native_mainland_flora.csv.gz',usecols=['entity_ID','work_species']);g=m[m.work_species.isin(names)].groupby('entity_ID').work_species.agg(set).to_dict()
    rows=[]
    for i,q in f.groupby('island_id',sort=True):
        ds=donors[i];assert len(ds)==5 and len(set(ds))==5
        donor=set().union(*(g.get(d,set()) for d in ds))-set(q.accepted_species)
        nat=genera(q.loc[q.origin_status.eq('native'),'accepted_species']);pot=genera(q.loc[~q.origin_status.eq('introduced'),'accepted_species'])
        rows.append(dict(key=i,t=len(q),r=int(q.origin_status.isin(['native','introduced']).sum()),g=len(nat),potential=len(pot),donor=len(genera(donor)),region=geo.at[i,'analysis_regime'],block=str(geo.at[i,'spatial_block']),source=int(ds[0]),lat=geo.at[i,'island_latitude'],lon=geo.at[i,'island_longitude']))
    return pd.DataFrame(rows),f

def support(x):return {'islands':len(x),'blocks':int(x.block.nunique()),'sources':int(x.source.nunique())}
def solve(q,n,p,scope):
    q=q[q.donor>=n].copy()
    q=q[q.g.ge(n) if scope=='current_native' else q.potential.ge(n)].copy()
    q['k']=np.maximum(n-q.g,0)
    # p is integer percentage to avoid floating threshold drift.
    q['resolution_deficit']=np.maximum((p*q.t+99)//100-q.r,0)
    q['cost']=np.maximum(q.k,q.resolution_deficit)
    zero=q[q.cost.eq(0)];c=support(zero);assert len(zero)<=30
    result=dict(n=n,resolved_percent=p,scope=scope,currently_qualifying=c,potential=support(q),feasible=False)
    if len(q)<30 or q.block.nunique()<10 or q.source.nunique()<10:return result,None
    bs=sorted(q.block.unique());ss=sorted(q.source.unique());N=len(q);B=len(bs);S=len(ss);dim=N+B+S
    # x islands, b block used, s source used. Enforce used <= sum selected.
    A=lil_matrix((3+B+S,dim),dtype=float);lo=np.full(3+B+S,-np.inf);hi=np.full(3+B+S,np.inf)
    A[0,:N]=1;lo[0]=hi[0]=30
    A[1,N:N+B]=1;lo[1]=10
    A[2,N+B:]=1;lo[2]=10
    for j,b in enumerate(bs):
        A[3+j,np.flatnonzero(q.block.to_numpy()==b)]=-1;A[3+j,N+j]=1;hi[3+j]=0
    for j,s in enumerate(ss):
        A[3+B+j,np.flatnonzero(q.source.to_numpy()==s)]=-1;A[3+B+j,N+B+j]=1;hi[3+B+j]=0
    lower=np.zeros(dim);lower[np.flatnonzero(q.cost.to_numpy()==0)]=1
    # Integer primary label cost, then minimize required novel native genera.
    scale=int(q.k.sum())+1
    obj=np.r_[q.cost.to_numpy()*scale+q.k.to_numpy(),np.zeros(B+S)]
    fit=milp(c=obj,integrality=np.ones(dim),bounds=Bounds(lower,np.ones(dim)),constraints=LinearConstraint(A.tocsr(),lo,hi),options={'mip_rel_gap':0.0,'time_limit':30})
    if fit.status!=0:raise RuntimeError('MILP did not certify optimum: '+str(fit.status))
    z=q.iloc[np.flatnonzero(fit.x[:N]>.5)].copy();sup=support(z)
    assert sup['islands']==30 and sup['blocks']>=10 and sup['sources']>=10 and set(zero.key)<=set(z.key)
    total=int(z.cost.sum());k=int(z.k.sum());assert abs(fit.fun-(total*scale+k))<1e-5 and fit.mip_gap<1e-9
    result.update(feasible=True,minimum_new_labels=total,minimum_new_native_genera_in_selected_optimum=k,selected_support=sup,
        additional_islands=30-len(zero),selected_new_native_eligibility_islands=int(z.k.gt(0).sum()),
        selected_median_label_cost=float(z.loc[z.cost.gt(0),'cost'].median()),selected_max_label_cost=int(z.cost.max()),
        selected_total_existing_complete_carriers=int(z.t.sum()),selected_total_initial_resolved=int(z.r.sum()),
        selected_additional_resolution_only_count=int(z.resolution_deficit.sum()),solver_optimal=True)
    return result,z

def selftest():
    # Exact small fixture: 30 rows required, all groups unique. Positive cost on one island.
    q=pd.DataFrame(dict(key=list(range(30)),t=[30]*30,r=[15]*29+[14],g=[15]*30,potential=[15]*30,donor=[20]*30,block=list(map(str,range(30))),source=list(range(30))))
    a,z=solve(q,15,50,'current_native');assert a['minimum_new_labels']==1
    q.loc[29,'g']=13;q.loc[29,'potential']=15
    a,z=solve(q,15,50,'expandable');assert a['minimum_new_labels']==2 and a['minimum_new_native_genera_in_selected_optimum']==2
    a,z=solve(q,15,50,'current_native');assert not a['feasible']

def verify_primary_exhaustive(t):
    q=t[t.g.ge(15)&t.donor.ge(15)].copy()
    q['cost']=np.maximum((50*q.t+99)//100-q.r,0)
    base=q[q.cost.eq(0)];z=q[q.cost.gt(0)].reset_index(drop=True);need=30-len(base)
    bs=set(base.block);ss=set(base.source);cost=z.cost.to_numpy();blocks=z.block.tolist();sources=z.source.tolist()
    minimum=math.inf;feasible=0;ties=[]
    for idx in itertools.combinations(range(len(z)),need):
        if len(bs|{blocks[i] for i in idx})<10 or len(ss|{sources[i] for i in idx})<10:continue
        v=int(cost[list(idx)].sum());feasible+=1
        if v<minimum:minimum=v;ties=[idx]
        elif v==minimum:ties.append(idx)
    assert ties
    return dict(combinations=math.comb(len(z),need),feasible_combinations=feasible,minimum_labels=int(minimum),
                optimal_sets=len(ties),common_priority_islands=len(set.intersection(*map(set,ties))),
                cheapest_without_group_constraints=int(sum(sorted(cost)[:need])))

def run(root,out,private=None):
    selftest();d,f=load(root);t=d[d.region.eq('tropical')];assert len(t)==106
    p=[];selection={}
    for n,e in [(10,42),(15,36)]:
        assert len(t[t.g.ge(n)&t.donor.ge(n)])==e
        for pct in (50,75):
            for scope in ('current_native','expandable'):
                a,z=solve(t,n,pct,scope);p.append(a)
                if z is not None:selection[(n,pct,scope)]=z
    assert next(x for x in p if x['n']==15 and x['resolved_percent']==50 and x['scope']=='current_native')['currently_qualifying']=={'islands':17,'blocks':8,'sources':9}
    # Count unknown labels and available groups across selected islands without exporting selected identities.
    outdata={'status':'optimistic_acquisition_budget_only','original_parent':928,'tropical_parent':106,'reference_species':2234,'minimum_support':[30,10,10],'results':p,'no_new_origin_labels':True,'no_new_traits':True,'no_new_effect_fit':True}
    proof=verify_primary_exhaustive(t)
    chosen=next(x for x in p if x['n']==15 and x['resolved_percent']==50 and x['scope']=='current_native')
    assert proof['minimum_labels']==chosen['minimum_new_labels']
    outdata['n15_50_exhaustive_check']=proof
    z=selection[(15,50,'current_native')].copy();z=z[z.cost.gt(0)].sort_values(['cost','key'])
    q=f[f.island_id.isin(z.key)&f.origin_status.eq('unresolved')].copy()
    assert len(q)==int((z.t-z.r).sum())
    full=pd.read_csv(root/'fixed/canonical/input/chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','status_conflict','n_status_rows'])
    m=q.merge(full,on=['island_id','accepted_species'],validate='one_to_one')
    carib=z.lat.between(9,25)&z.lon.between(-90,-59)
    outdata['priority_scope']=dict(additional_islands=len(z),all_unresolved_candidate_rows=len(q),
        minimum_quota_histogram={str(k):int(v) for k,v in z.cost.value_counts().sort_index().items()},
        existing_status_source_row=int(m.n_status_rows.notna().sum()),no_existing_status_source_row=int(m.n_status_rows.isna().sum()),
        flagged_status_conflicts=int(m.status_conflict.eq(True).sum()),
        caribbean_coarse_screen_islands=int(carib.sum()),caribbean_coarse_screen_label_quota=int(z.loc[carib,'cost'].sum()))
    if private:
        if os.environ.get('GITHUB_ACTIONS')=='true':raise ValueError('private queue forbidden in public CI')
        private=private.resolve()
        if private.is_relative_to(Path.cwd().resolve()) or private.is_relative_to(out.resolve().parent):
            raise ValueError('choose a private directory outside repo and aggregate output')
        private.mkdir(parents=True,exist_ok=False,mode=0o700)
        # Every unresolved candidate retained, NOT an arbitrary assumed-native selection.
        q=q.merge(z[['key','cost','r','t','g','block','source','lat','lon']],left_on='island_id',right_on='key',validate='many_to_one').drop(columns='key')
        z.to_csv(private/'island_priorities.csv',index=False);q.to_csv(private/'all_unresolved_candidates.csv',index=False)
        for fn in private.iterdir():fn.chmod(0o600)
        outdata['private_queue_generated_local_only']=True
        outdata['selected_priority_islands']=len(z)
        outdata['all_unresolved_candidate_rows_in_queue']=len(q)
        outdata['queue_status_labels_assigned']=0
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(outdata,indent=2,sort_keys=True)+'\n');print(out.read_text())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--private-dir',type=Path);a=p.parse_args();run(a.root,a.output,a.private_dir)
