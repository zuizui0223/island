"""Frozen-source morphology-constrained macro analysis. Only anonymous
aggregate sufficient moments are exported. No raw flora or links exported."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
from scipy.spatial.distance import cdist
from h4_replacement import G,BEES,BUT,BIRD,TRAITS,FACTORS,EX,prep,tree,ancestry,scale,covars
from morphology_inputs import parse
from morphology_flow import pair_bounds,evaluate
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--panel',default='h4_sixguild_panel.csv');p.add_argument('--mapping',default='source_codes.csv');p.add_argument('--network',default='private_functional_network_all.csv.gz');p.add_argument('--page',required=True);p.add_argument('--morph',required=True);p.add_argument('--out',required=True);a=p.parse_args()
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
    plants,visitors,count=parse(a.morph)
    # retain independent direct symmetry; if compiled evidence conflicts mark unknown.
    sx=states['radial'];ext=plants.sym
    sym=sx.combine_first(ext)
    conflict=sx.index.intersection(ext.dropna().index);conflict=conflict[sx.loc[conflict].ne(ext.loc[conflict])]
    sym.loc[conflict]=np.nan
    r['visitor']=r.visitor.str.lower()
    edges=pair_bounds(r,plants,visitors,sym)
    # Main source plant weights are frozen as prior; taxon counts and the same
    # strict pollen/visit calibration. Exact measured plant shares replace transfer.
    weights={}
    for mode,factor,method in [('taxon',FACTORS['taxon'],None),('visit',FACTORS['visit_cal'],'v'),('pollen',FACTORS['pollen_cal'],'pi')]:
        hv=cnt[['plant','study']].copy();vv=cnt[EX].to_numpy(float)*factor;vv/=vv.sum(axis=1,keepdims=True);hv[EX]=vv
        w=hv.groupby(['plant','study'])[EX].mean().groupby('plant').mean()
        if method:
            ix=w.index.intersection(pm[method].index);w.loc[ix]=pm[method].loc[ix]
        weights[mode]=w
    count.update({'network_plants':r.plant.nunique(),'network_visitors':r.visitor.nunique(),'network_tube':len(set(r.plant)&set(plants.tube.dropna().index)),'network_mouth':len(set(r.visitor)&set(visitors.mouth.dropna().index)),'network_joint_flower':len(set(r.plant)&set(plants.tube.dropna().index)&set(sym.dropna().index)),'network_joint_visitor':len(set(r.visitor)&set(visitors.index[visitors.mouth.notna()&(visitors.body.notna()|visitors.itd.notna())])),'plants_any_known_pair':sum(x[2].max()>0 for x in edges.values()),'plants_any_complete_pair':sum(x[3].max()>0 for x in edges.values()),'plants_any_compatible_pair':sum(x[0].max()>0 for x in edges.values())})
    print(count,flush=True);(out/'source_counts.json').write_text(json.dumps(count,indent=2,default=int))
    rows=[]
    for arow in z.itertuples():
        source=set().union(*(by.get(k,set()) for k in arow.codes.split('|')))
        h=cnt[cnt.plant.isin(source)]
        if h.empty:continue
        S=np.array([getattr(arow,g+'_source') for g in G]);J=np.array([getattr(arow,g+'_shared') for g in G]);A=np.minimum(S,1);R=np.divide(A*J,S,out=np.zeros(6),where=S>0);R=np.clip(R,0,A);L=A-R
        for mode,w0 in weights.items():
            w=w0[w0.index.isin(source)]
            if w.empty:continue
            m=[edges[p] for p in w.index]
            for rho in [.5,1.]:
                q=w[G].to_numpy();un,lo,hi,known,both=evaluate(q,L,R,rho,m)
                v=pd.DataFrame({'loss':q@L,'source':q@A,'unrestricted':q@L-un,'optimistic':q@L-hi,'conservative':q@L-lo,'known':known,'complete':both},index=w.index)
                for l,st in states.items():
                    for cohort in ['all','complete50']:
                        vv=v if cohort=='all' else v[v.complete.ge(.5)]
                        s=st.reindex(vv.index);P=s.eq(1);N=s.eq(0)
                        if min(P.sum(),N.sum())<3:continue
                        aa,bb=vv.loc[P].mean(),vv.loc[N].mean()
                        row=dict(id=arow.id,mode=mode,rho=rho,trait=l,cohort=cohort,n_pos=int(P.sum()),n_neg=int(N.sum()),studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8))
                        for k in ['loss','source','unrestricted','optimistic','conservative','known','complete']:
                            row[k+'_mean']=(aa[k]+bb[k])/2;row[k+'_diff']=bb[k]-aa[k]
                        rows.append(row)
    panel=pd.DataFrame(rows).merge(z,on='id',validate='many_to_one')
    support=[];ag={}
    for mode in ['taxon','visit','pollen']:
        for rho in [.5,1.]:
            for l,_,_,_ in TRAITS:
                for cohort in ['all','complete50']:
                    key=f'{mode}_{rho}_{l}_{cohort}';w=panel[(panel['mode']==mode)&(panel.rho==rho)&(panel.trait==l)&(panel.cohort==cohort)]
                    u=w[(w.effort>=30)&(w[l+'_n']>=3)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
                    support.append(dict(key=key,n=len(u),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),blocks=u.block.nunique(),median_pos=u.n_pos.median(),median_neg=u.n_neg.median(),median_known_fraction=u.known_mean.median(),median_complete_fraction=u.complete_mean.median(),median_optimistic_added_loss=(u.optimistic_mean-u.unrestricted_mean).median(),median_conservative_added_loss=(u.conservative_mean-u.unrestricted_mean).median()))
                    if len(u)<35 or u.region.value_counts().size<2 or u.region.value_counts().min()<8:continue
                    # same coverage control across models, to prevent ascertainment
                    # variation being mistaken for biological mismatch.
                    model=fit(u,l)
                    if model:ag[key]=model
    pd.DataFrame(support).to_csv(out/'support.csv',index=False)
    (out/'moments.json').write_text(json.dumps(ag,separators=(',',':')))
    print(pd.DataFrame(support).query("key.str.startswith('pollen')",engine='python').to_string(index=False),flush=True);print('fitted',len(ag),flush=True)

def fit(u,l):
    Y=u[l].to_numpy(float);D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u[['old_share','source_mean','source_diff']]),scale(u[['known_mean','known_diff']].fillna(0))])
    ns=['intercept','isolation','tropical','region_slope','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_richness','old_share','source_mean','source_diff','known_mean','known_diff']
    keep=np.std(W,axis=0)>1e-10;keep[0]=True;W=W[:,keep];ns=list(np.array(ns)[keep])
    models=[('base',W,ns)]
    for k in ['loss','unrestricted','optimistic','conservative']:
        X=np.column_stack([W,scale(u[k+'_mean']),scale(u[k+'_diff'])]);models.append((k,X,ns+[k+'_mean',k+'_diff']))
    # Incremental effect of morphology-resolved extra loss beyond unrestricted.
    X0=models[2][1];X=np.column_stack([X0,scale(u.optimistic_diff-u.unrestricted_diff)])
    models.append(('incremental',X,models[2][2]+['morph_diff']))
    if any(len(Y)<=X.shape[1]+10 or np.linalg.matrix_rank(X)!=X.shape[1] for _,X,_ in models):return None
    d=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1);K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(d)-d*np.sqrt(1-d**2))*2/np.pi)/2
    folds=[]
    for block in u.block.unique():
        te=u.block.eq(block).to_numpy();train=~te
        if all(train.sum()>X.shape[1]+5 and np.linalg.matrix_rank(X[train])==X.shape[1] for _,X,_ in models):folds.append((train,te))
    if not folds:return None
    results=[];inf=[]
    for label,X,names in models:
        H=np.linalg.pinv(X);b=H@Y;e=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        targ=['region_slope']+([names[-1]] if label!='base' else [])
        ix=[names.index(k) for k in targ];ni=[i for i in range(X.shape[1]) if i not in ix]
        Z=X[:,ix];N=X[:,ni];Z=Z-N@np.linalg.lstsq(N,Z,rcond=None)[0];A=Z.T@Z;B=Z.T@Y;score=Z.T*(e/lev);V=score@K@score.T
        assert np.allclose(np.linalg.solve(A,B),b[ix],atol=1e-6)
        results.append(dict(label=label,names=targ,A=A.tolist(),B=B.tolist(),V=V.tolist(),cv_sse=[float(np.sum((Y[te]-X[te]@np.linalg.lstsq(X[tr],Y[tr],rcond=None)[0])**2)) for tr,te in folds]))
        inf.append(np.linalg.solve(A,score)[0])
    return dict(n=len(u),tropical=int(T.sum()),blocks=u.block.nunique(),models=results,cross=[float(inf[0]@K@v) for v in inf[1:]],cv_n=[int(te.sum()) for tr,te in folds])
if __name__=='__main__':main()
