"""Plant-specific weighted functional replacement, private local preparation.
Only anonymous sufficient statistics and aggregate support exported.
PI = visitation * per-visit conspecific pollen deposition, among observed taxa.
Remaining opportunity is not observed behavioral compensation."""
import argparse,json,hashlib
from pathlib import Path
import pandas as pd,numpy as np
from scipy.spatial.distance import cdist
from h4eff_prepare import prep
from selective_refit import G,BEES,BUT,BIRD,TRAITS,FACTORS
from h4_dispersal_fit import scale,covars
from wp import tree,ancestry
EX=G+['other']
def fit(u,l):
    Y=u[l].to_numpy(float);D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u[['old_share','source_mean','source_diff']])])
    ns=['intercept','isolation','tropical','region_slope','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_richness','old_share','source_mean','source_diff']
    keep=np.std(W,axis=0)>1e-10;keep[0]=True;W=W[:,keep];ns=list(np.array(ns)[keep])
    # Model 1: same no-compensation measured contribution loss. Model 2:
    # additional trait-selective rescue attributable to already-retained focal guilds.
    B0=np.column_stack([W,scale(u.loss_mean),scale(u.loss_diff)])
    names0=ns+['loss_mean','loss_diff']
    B1=np.column_stack([B0,scale(u.rescue_diff)])
    names1=names0+['rescue_diff']
    B2=np.column_stack([W,scale(u.net_mean),scale(u.net_diff)])
    names2=ns+['net_mean','net_diff']
    models=[(W,ns),(B0,names0),(B1,names1),(B2,names2)]
    if any(len(Y)<=X.shape[1]+10 or np.linalg.matrix_rank(X)!=X.shape[1] for X,_ in models):return None
    dist=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1)
    K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi)/2
    folds=[]
    for block in u.block.unique():
        te=u.block.eq(block).to_numpy();tr=~te
        if all(tr.sum()>X.shape[1]+5 and np.linalg.matrix_rank(X[tr])==X.shape[1] for X,_ in models):folds.append((tr,te))
    if not folds:return None
    result=[];influences=[]
    for X,names in models:
        H=np.linalg.pinv(X);b=H@Y;e=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        # Private incidence and individual response not exported. Only anonymous
        # partial target cross-products and score covariance / CV errors.
        targets=[k for k in names if k in ['region_slope','loss_diff','rescue_diff','net_diff']]
        ix=[names.index(k) for k in targets];ni=[i for i in range(X.shape[1]) if i not in ix]
        Z=X[:,ix];N=X[:,ni];Z=Z-N@np.linalg.lstsq(N,Z,rcond=None)[0]
        A=Z.T@Z;R=Z.T@Y;score=Z.T*(e/lev);V=score@K@score.T
        influence=np.linalg.solve(A,score)[0]
        assert np.allclose(np.linalg.solve(A,R),b[ix],atol=1e-6)
        cv=[float(np.sum((Y[te]-X[te]@np.linalg.lstsq(X[tr],Y[tr],rcond=None)[0])**2)) for tr,te in folds]
        result.append(dict(names=targets,A=A.tolist(),B=R.tolist(),V=V.tolist(),cv_sse=cv,condition=float(np.linalg.cond(X))))
        influences.append(influence)
    return dict(n=len(u),tropical=int(T.sum()),blocks=u.block.nunique(),models=result,cross=[float(influences[a]@K@influences[b]) for a,b in [(0,1),(0,2),(0,3)]],cv_n=[int(te.sum()) for tr,te in folds])
def cross_guild_rescue(demand,capacity):
    # Maximum bipartite flow from remaining guild h to lost guild g, h != g.
    # For a complete bipartite graph minus its diagonal the only nontrivial
    # Hall cuts beyond total demand and capacity are singleton target guilds.
    demand=np.asarray(demand,float);capacity=np.asarray(capacity,float)
    if demand.shape!=capacity.shape or demand.ndim!=2 or (demand<0).any() or (capacity<0).any():raise ValueError('invalid demand/capacity')
    ld=demand.sum(axis=1);cr=capacity.sum(axis=1)
    cuts=(ld[:,None]-demand)+(cr[:,None]-capacity)
    return np.maximum(0,np.minimum(np.minimum(ld,cr),cuts.min(axis=1)))
def contrast(v,st):
    s=st.reindex(v.index);p=s.eq(1);n=s.eq(0)
    if min(p.sum(),n.sum())<3:return
    a,b=v.loc[p].mean(),v.loc[n].mean()
    return dict(n_pos=int(p.sum()),n_neg=int(n.sum()),**{f'{k}_mean':float((a[k]+b[k])/2) for k in ['loss','source','net','rescue']},**{f'{k}_diff':float(b[k]-a[k]) for k in ['loss','source','net','rescue']},measured=float(v.loc[p|n,'measured'].mean()),mean_dep=float(v.loc[p|n,'dep'].mean()))
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--panel',default='h4_sixguild_panel.csv');p.add_argument('--mapping',default='source_codes.csv');p.add_argument('--network',default='private_functional_network_all.csv.gz');p.add_argument('--page',required=True);p.add_argument('--rodger',required=True);p.add_argument('--out',required=True);a=p.parse_args()
    root=Path(a.archive);out=Path(a.out);out.mkdir(exist_ok=True)
    z=pd.read_csv(a.panel).merge(pd.read_csv(a.mapping),on='id',validate='one_to_one');z=z[z.region.isin(['northern_midlatitude','tropical'])].copy()
    raw=pd.read_csv(root/'work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz')
    rr=raw[raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
    tr=pd.read_csv(root/'work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');tr=tr[tr.resolved_for_primary]
    native=pd.read_csv(root/'work/traitwise/wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz');valid=set(native.accepted_species.str.lower())
    nr=native.dropna(subset=['native_l3_codes']).copy();nr['name']=nr.accepted_species.str.lower();nr['code']=nr.native_l3_codes.str.split('|');nr=nr.explode('code');by={k:set(x.name) for k,x in nr.groupby('code')}
    tips,par=tree('WP');states={}
    for l,trait,pos,neg in TRAITS:
        def code(x):
            k=set(x.split('|'));return 1. if k<=pos else 0. if k<=neg else np.nan
        s=tr[tr.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(code).dropna();s=s[s.index.str.lower().isin(tips)].sort_index()
        ss=pd.Series(s.values,index=s.index.str.lower());ss=ss[~ss.index.duplicated(keep=False)];states[l]=ss
        s=s[s.index.isin(rr.accepted_species)]
        def clade(sp):
            an=ancestry(tips[sp.lower()],par);return max((j for j in an if an[j]<=20),key=an.get)
        grp=pd.factorize(np.array([clade(sp) for sp in s.index]))[0]
        res=s-(np.bincount(grp,weights=s)/np.bincount(grp))[grp]
        h=rr[rr.accepted_species.isin(s.index)].copy();h['res']=h.accepted_species.map(res)
        stat=h.groupby('island_id').res.agg(['mean','size']);z[l]=z.id.map(stat['mean'])*100;z[l+'_n']=z.id.map(stat['size'])
    r=pd.read_csv(a.network);r=r[(r.land=='mainland')&r.resolved&((r.dataset=='WOL')|r.broad)&r.plant.isin(valid)].copy()
    r['g']=np.select([r.visitor.str.startswith('bombus ',na=False),r.family.isin(BUT),r.family.isin(BIRD),r.family.isin(BEES),r.family.eq('syrphidae'),r.family.eq('sphingidae')],G,'other')
    cnt=r.drop_duplicates(['site','plant','visitor','g']).groupby(['site','study','plant','g']).visitor.nunique().unstack(fill_value=0).reindex(columns=EX,fill_value=0).reset_index()
    cnt=cnt[cnt[G].sum(axis=1)>0].copy()
    _,page,_=prep(a.page);page=page[page['mode'].eq('strict')]
    pcols={k:[k+'_'+g for g in G+['other_or_unresolved']] for k in ['v','pi']}
    # equal site/contexts then study then plant; species-level context transfer
    pm={k:page.groupby(['plant','study'])[cols].mean().groupby('plant').mean().rename(columns=dict(zip(cols,EX))) for k,cols in pcols.items()}
    rod=pd.read_csv(a.rodger,encoding='latin1');rod=rod[rod.alien.eq('native')].copy();rod['plant']=rod['genus.species'].str.replace('_',' ').str.strip().str.lower()
    dep=rod.groupby(['plant','study'])['pc.comb.r'].mean().groupby('plant').mean().clip(0,1)
    dep_ng=rod[rod['source.dataset'].ne('glopl')].groupby(['plant','study'])['pc.comb.r'].mean().groupby('plant').mean().clip(0,1)
    # Strict direct Page species run independently of network presence; all hybrid
    # modes share exact same species, and Rodger subset uses exact species only.
    rows=[];support=[];ag={}
    for arow in z.itertuples():
        source=set().union(*(by.get(k,set()) for k in arow.codes.split('|')))
        h=cnt[cnt.plant.isin(source)].copy()
        if h.empty:continue
        S=np.array([getattr(arow,g+'_source') for g in G]);J=np.array([getattr(arow,g+'_shared') for g in G]);A=np.minimum(S,1);R=np.divide(A*J,S,out=np.zeros(6),where=S>0)
        if (R>A+1e-7).any():raise ValueError('retention exceeds source')
        R=np.clip(R,0,A);L=A-R
        for mode in ['taxon','visit_hybrid','pollen_hybrid','direct_visit','direct_pollen','rodger_taxon','rodger_visit','rodger_pollen','rodger_no_glopl_pollen']:
            if mode.startswith('direct'):
                method='v' if mode=='direct_visit' else 'pi'
                w=pm[method][pm[method].index.isin(source)].copy()
                measured=pd.Series(1.,index=w.index);d=pd.Series(1.,index=w.index)
            else:
                method='taxon' if 'taxon' in mode else ('v' if 'visit' in mode else 'pi')
                factor=FACTORS['taxon' if method=='taxon' else ('visit_cal' if method=='v' else 'pollen_cal')]
                hv=h[['plant','study']].copy()
                vv=h[EX].to_numpy(float)*factor;vv/=vv.sum(axis=1,keepdims=True)
                hv[EX]=vv;w=hv.groupby(['plant','study'])[EX].mean().groupby('plant').mean()
                measured=pd.Series(0.,index=w.index)
                if method!='taxon':
                    ix=w.index.intersection(pm[method].index);w.loc[ix]=pm[method].loc[ix];measured.loc[ix]=1.
                d=pd.Series(1.,index=w.index)
                if mode.startswith('rodger'):
                    ds=dep_ng if 'no_glopl' in mode else dep
                    ix=w.index.intersection(ds.dropna().index);w=w.loc[ix];measured=measured.loc[ix];d=ds.loc[ix]
            if w.empty:continue
            assert np.allclose(w.sum(axis=1),1)
            v=pd.DataFrame({'loss':d*(w[G]@L),'source':d*(w[G]@A),'retained':d*(w[G]@R),'measured':measured,'dep':d})
            # rho is hypothetical capacity to expand already-retained function by
            # 50 or 100%. Loss outside the focal guilds is UNKNOWN, never credited.
            for rho in [.5,1.]:
                v['rescue']=cross_guild_rescue(w[G].to_numpy()*L*d.to_numpy()[:,None],rho*w[G].to_numpy()*R*d.to_numpy()[:,None]);v['net']=v.loss-v.rescue
                for l,st in states.items():
                    k=contrast(v,st)
                    if k is not None:rows.append(dict(id=arow.id,mode=mode,rho=rho,trait=l,studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8),**k))
    panel=pd.DataFrame(rows).merge(z,on='id',validate='many_to_one')
    for (mode,rho,l),w in panel.groupby(['mode','rho','trait']):
        for cut in [30]:
            u=w[(w.effort>=cut)&(w[l+'_n']>=3)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
            key=f'{mode}_{rho}_{l}'
            support.append(dict(key=key,n=len(u),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),blocks=u.block.nunique(),median_pos=u.n_pos.median(),median_neg=u.n_neg.median(),median_exact_pi_fraction=u.measured.median(),median_animal_dep=u.mean_dep.median()))
            if len(u)<35 or u.region.value_counts().size<2 or u.region.value_counts().min()<8:continue
            m=fit(u,l)
            if m:ag[key]=m
    # Explicitly include non-estimable zero support (never omit sparse panels).
    existing={r['key'] for r in support}
    for mode in ['taxon','visit_hybrid','pollen_hybrid','direct_visit','direct_pollen','rodger_taxon','rodger_visit','rodger_pollen','rodger_no_glopl_pollen']:
        for rho in [.5,1.]:
            for l,_,_,_ in TRAITS:
                key=f'{mode}_{rho}_{l}'
                if key not in existing:support.append(dict(key=key,n=0,north=0,tropical=0,blocks=0))
    pd.DataFrame(support).to_csv(out/'support.csv',index=False);(out/'moments.json').write_text(json.dumps(ag,separators=(',',':')))
    print(pd.DataFrame(support).query("key.str.contains('0.5')",engine='python').to_string(index=False));print('Fitted:',len(ag))
if __name__=='__main__':
    assert np.allclose(cross_guild_rescue([[1.,0.],[1.,0.],[1.,1.]],[[3.,0.],[0.,.4],[1.,1.]]),[0.,.4,2.])
    main()
