"""Independent deterministic n15 cohort selection envelope. Anonymous aggregate only."""
import argparse, io, zipfile, hashlib, json, itertools, math
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd

SOURCE_SHA='b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999'
INPUTS={
 'fixed/source/current/evidence/direct_only_trait_ledger.csv.gz':'9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745',
 'fixed/canonical/input/chapter1_status_flora.csv.gz':'6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a',
 'fixed/isolation/results/purpose_shortest_island_data.csv':'9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a',
 'fixed/source/result/island_source_assignments.csv.gz':'8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44',
 'fixed/source/source/gift_native_mainland_flora.csv.gz':'3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef'}
TRAITS=['flower_primary_color','floral_form','floral_symmetry']
ENDPOINTS=[f'{b}_rare_{fr}_{term}' for b in ('species','genera') for fr in ('N','N_minus_B') for term in ('exact','neighbor_increment')]
N=15

def digest(x):return hashlib.sha256(x).hexdigest()
def genus(name):
    s=str(name).strip().split();return s[0] if len(s)>=2 and s[0][0:1].isalpha() else ''
def groups(names):
    d=defaultdict(list)
    for name in sorted(names):
        if genus(name):d[genus(name)].append(name)
    return d

def ec(q,n):
    # E product of q over uniform size-n subsets; scaled symmetric polynomials.
    dp=np.zeros((n+1,q.shape[1]));dp[0]=1
    for m,r in enumerate(q,1):
        for k in range(min(m,n),0,-1):dp[k]=(1-k/m)*dp[k]+k/m*r*dp[k-1]
    return 1-dp[n]

def check_dp():
    q=np.array([[.2,.8],[.3,.4],[.5,.6],[.1,.7]])
    v=np.mean([q[list(x)].prod(axis=0) for x in itertools.combinations(range(len(q)),2)],axis=0)
    np.testing.assert_allclose(ec(q,2),1-v,atol=1e-14,rtol=0)

class Ref:
    def __init__(self,traits):
        self.profiles=sorted(set(map(tuple,traits[TRAITS].astype(str).to_numpy())))
        assert len(self.profiles)==100 and len(traits)==2234
        ix={x:i for i,x in enumerate(self.profiles)}
        self.ids={s:ix[tuple(x)] for s,x in zip(traits.index,traits[TRAITS].astype(str).to_numpy())}
        sc=np.bincount(list(self.ids.values()),minlength=100)
        gc=[set() for _ in range(100)]
        for s,k in self.ids.items():gc[k].add(genus(s))
        self.rare={'species':sc<=2,'genera':np.array([len(g) for g in gc])<=2}
        assert self.rare['species'].sum()==29 and self.rare['genera'].sum()==37
        p=np.array(self.profiles);diff=(p[:,None,:]!=p[None,:,:]).sum(axis=2)
        self.adj=np.concatenate([diff==0,diff<=1],axis=1).astype(float)
    def score(self,g):
        f=np.stack([np.bincount([self.ids[s] for s in g[x]],minlength=100)/len(g[x]) for x in sorted(g)])
        cov=ec(np.clip(1-f@self.adj,0,1),N).reshape(2,100)
        return {(k,term):float(v[m].mean()) for k,m in self.rare.items() for term,v in [('exact',cov[0]),('neighbor_increment',cov[1]-cov[0])]}

def rows(source):
    with zipfile.ZipFile(source) as z:
        assert len(z.namelist())==364 and z.testzip() is None
        def read(p,cols):
            b=z.read(p);assert digest(b)==INPUTS[p]
            return pd.read_csv(io.BytesIO(b),compression='gzip' if p.endswith('.gz') else None,usecols=cols)
        l=read(list(INPUTS)[0],['accepted_species','trait_name','normalized_value','evidence_scope','evidence_quality'])
        g=l[l.trait_name.isin(TRAITS)&l.evidence_scope.eq('species_direct')&l.evidence_quality.isin(['high','medium'])&l.normalized_value.notna()&~l.normalized_value.astype(str).str.contains('|',regex=False)]
        assert not g.duplicated(['accepted_species','trait_name']).any()
        tr=g.pivot(index='accepted_species',columns='trait_name',values='normalized_value').dropna(subset=TRAITS);r=Ref(tr)
        f=read(list(INPUTS)[1],['island_id','accepted_species','origin_status']);f=f[f.accepted_species.isin(tr.index)].copy()
        assert not f.isna().any().any() and not f.duplicated(['island_id','accepted_species']).any()
        cnt=f.groupby('island_id').size();f=f[f.island_id.isin(cnt[cnt>=30].index)].copy()
        assert len(f)==81635 and f.island_id.nunique()==928 and f.origin_status.value_counts().to_dict()=={'unresolved':71745,'native':7536,'introduced':2354}
        geo=read(list(INPUTS)[2],['island_id','analysis_regime','spatial_block']).drop_duplicates().set_index('island_id');assert geo.index.is_unique
        s=read(list(INPUTS)[3],['island_id','source_mode','source_rank','entity_ID']);s=s[s.island_id.isin(f.island_id)&s.source_mode.eq('geo_k5')&s.source_rank.between(1,5)]
        assert not s.duplicated(['island_id','source_rank']).any()
        donors=s.sort_values(['island_id','source_rank']).groupby('island_id').entity_ID.agg(tuple).to_dict()
        gift=read(list(INPUTS)[4],['entity_ID','work_species']);gift=gift[gift.work_species.isin(tr.index)].groupby('entity_ID').work_species.agg(set).to_dict()
        out=[]
        for i,x in f.groupby('island_id',sort=True):
            reg=geo.at[i,'analysis_regime']
            if reg not in ('tropical','northern_midlatitude'):continue
            nat=set(x.loc[x.origin_status.eq('native'),'accepted_species']);ng=groups(nat)
            if len(ng)<N:continue
            ds=donors[i];assert len(ds)==5 and len(set(ds))==5
            all_names=set(x.accepted_species);dg=groups(set().union(*(gift.get(k,set()) for k in ds))-all_names)
            if len(dg)<N:continue
            ns,bs,dd=r.score(ng),r.score(groups(all_names)),r.score(dg)
            row=dict(key=i,region=reg,block=str(geo.at[i,'spatial_block']),source=int(ds[0]),qualified=int(x.origin_status.isin(['native','introduced']).sum())*2>=len(x))
            for b in r.rare:
                for term in ('exact','neighbor_increment'):
                    row[f'{b}_rare_N_{term}']=ns[b,term]-dd[b,term]
                    row[f'{b}_rare_N_minus_B_{term}']=ns[b,term]-bs[b,term]
            out.append(row)
    return pd.DataFrame(out)

def support(q):return dict(islands=len(q),blocks=int(q.block.nunique()),sources=int(q.source.nunique()))
def means(q,g):return q.groupby(g,sort=True)[ENDPOINTS].mean().mean().to_numpy()
def replay(data,prior):
    count=0;maxdiff=0.
    for reg in ('tropical','northern_midlatitude'):
        for scope in ('new','resolved50'):
            q=data[data.region.eq(reg)];q=q[q.qualified] if scope=='resolved50' else q
            p=next(p for p in prior['panels'] if p['n']==15 and p['region']==reg and p['stratum']==scope)
            assert support(q)==p['support']
            if not p['estimable']:continue
            for g in ('block','source'):
                a=means(q,g);v=np.array([p['estimates'][g][k]['estimate'] for k in ENDPOINTS]);err=np.max(abs(a-v));assert err<1e-10
                count+=len(a);maxdiff=max(maxdiff,float(err))
    assert count==48
    return dict(points=count,max_absolute_difference=maxdiff)

def agg(vals):
    # Count signs with numerical tolerance only, no p values.
    return {k:dict(minimum=float(vals[:,j].min()),maximum=float(vals[:,j].max()),negative=int((vals[:,j]<-1e-12).sum()),zero=int((abs(vals[:,j])<=1e-12).sum()),positive=int((vals[:,j]>1e-12).sum())) for j,k in enumerate(ENDPOINTS)}
def run(source,prior_path,out):
    assert digest(source.read_bytes())==SOURCE_SHA;check_dp()
    b=prior_path.read_bytes();assert digest(b)=='7da029efde3ec5e10d29a89279c4d98090f5646930c639bd867508b1d0b65a90';prior=json.loads(b)
    data=rows(source);t=data[data.region.eq('tropical')].reset_index(drop=True);north=data[data.region.eq('northern_midlatitude')];n50=north[north.qualified]
    assert len(t)==36 and int(t.qualified.sum())==17 and len(north)==82 and len(n50)==68
    checked=replay(data,prior)
    # Every size 30–36 including the original 17. Enumerate omitted
    # islands among the other 19. Group weights are recomputed each time.
    can_omit=np.flatnonzero(~t.qualified.to_numpy());v=t[ENDPOINTS].to_numpy()
    mat={g:pd.get_dummies(t[g],dtype=float).to_numpy() for g in ('block','source')}
    panels=[];allvals={g:[] for g in mat};total=0;feasible=0
    for n in range(30,37):
        combos=list(itertools.combinations(can_omit,36-n));X=np.ones((len(combos),36),dtype=float)
        if 36-n:
            X[np.arange(len(combos))[:,None],np.array(combos,dtype=int)]=0
        gc={g:X@m for g,m in mat.items()};ok=(gc['block']>0).sum(axis=1)>=10;ok&=(gc['source']>0).sum(axis=1)>=10
        possible=len(X);total+=possible;feasible+=int(ok.sum());X=X[ok]
        assert len(X)>0 and (X.sum(axis=1)==n).all()
        panel=dict(islands=n,possible_subsets=possible,feasible_subsets=len(X),groupings={})
        for g,m in mat.items():
            counts=gc[g][ok];present=counts>0
            # W[i,j]=inverse of selected members of j's group, then
            # normalize by number of present groups.
            inv=np.divide(1.,counts,out=np.zeros_like(counts),where=present)
            W=X*(inv@m.T)/present.sum(axis=1)[:,None]
            np.testing.assert_allclose(W.sum(axis=1),1,atol=1e-13)
            a=W@v;allvals[g].append(a)
            panel['groupings'][g]={'tropical_only':agg(a),'vs_north_resolved50':agg(a-means(n50,g)),'vs_north_all_eligible':agg(a-means(north,g))}
        panels.append(panel)
    assert total==sum(math.comb(19,k) for k in range(7))
    summary={}
    for g,aa in allvals.items():
        a=np.concatenate(aa,axis=0);assert len(a)==feasible
        summary[g]={'tropical_only':agg(a),'vs_north_resolved50':agg(a-means(n50,g)),'vs_north_all_eligible':agg(a-means(north,g))}
    result=dict(status='deterministic_selection_envelope_not_inference',original_source_sha256=SOURCE_SHA,original_parent=928,reference_species=2234,reference_profiles=100,original_native_tropical=support(t),original_tropical_resolved50=support(t[t.qualified]),original_native_north=support(north),original_north_resolved50=support(n50),historical_point_replay=checked,possible_subsets=total,feasible_subsets=feasible,panels=panels,summary=summary,new_labels=0,new_traits=0,primary_unchanged=True,limitations='Hypothetical unchanged-native subset envelope. Not a CI or p-value; no real availability, label correctness, or ecological assembly inference.')
    txt=json.dumps(result,indent=2,sort_keys=True,allow_nan=False);assert not any('"'+k+'"' in txt for k in ('key','island_id','accepted_species','entity_ID','spatial_block'))
    out.write_text(txt+'\n')
    print(json.dumps({k:result[k] for k in ('historical_point_replay','possible_subsets','feasible_subsets','summary')},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--prior',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.prior,a.out)
