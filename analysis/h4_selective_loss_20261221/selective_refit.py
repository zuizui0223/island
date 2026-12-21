"""Private refit: selective floral opportunity loss beyond balanced mean loss.
The frozen six-guild occurrence, source map, mainland links and flora stay separate.
Export only crossproducts/score covariance and anonymous CV summaries.
"""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from wp import tree,ancestry
from h4_dispersal_fit import scale,covars
G=['Bombus','butterfly','nectar_bird','other_bee','hoverfly','hawkmoth']
BEES=['apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae']
BUT=['hesperiidae','papilionidae','pieridae','lycaenidae','riodinidae','nymphalidae']
BIRD=['trochilidae','nectariniidae','meliphagidae']
TRAITS=[('shallow','tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('radial','floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('plain','flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'})]
# Previously published strict per-taxon calibration factors from Page/Nicholson.
# These are transfers, not measured plant-specific pollen shares.
FACTORS={'taxon':np.ones(7),'visit_cal':np.array([1.354,.724,1.102,1.078,.782,1.342,1.]),'pollen_cal':np.array([1.450,.392,1.113,1.128,.595,.172,1.])}
def contrasts(v,s):
    state=s.reindex(v.index)
    pos,neg=state.eq(1),state.eq(0)
    if min(pos.sum(),neg.sum())<3:return None
    p,n=v.loc[pos].mean(),v.loc[neg].mean()
    return dict(n_pos=int(pos.sum()),n_neg=int(neg.sum()),total=(p.loss+n.loss)/2,selective=n.loss-p.loss,source_total_bal=(p.source+n.source)/2,source_selective=n.source-p.source)
def fit(u,l):
    Y=u[l].to_numpy(float);D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u[['old_share','source_total_bal','source_selective']])])
    ns=['intercept','isolation','tropical','isolation_x_tropical','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_richness','old_share','source_opportunity','source_opportunity_contrast']
    keep=np.std(W,axis=0)>1e-10;keep[0]=True
    W=W[:,keep];ns=list(np.array(ns)[keep])
    total=scale(u.total);sel=scale(u.selective)
    Xs=[W,np.column_stack([W,total]),np.column_stack([W,sel]),np.column_stack([W,total,sel]),np.column_stack([W,total,sel,sel*T])]
    names=[ns,ns+['mean_loss'],ns+['selective_loss'],ns+['mean_loss','selective_loss'],ns+['mean_loss','selective_loss','selective_x_tropical']]
    # Make nested comparison on identical support, including regional interaction.
    if any(len(Y)<=X.shape[1]+10 or np.linalg.matrix_rank(X)!=X.shape[1] for X in Xs):return None
    dd=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1)
    K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(dd)-dd*np.sqrt(1-dd**2))*2/np.pi)/2
    folds=[]
    for block in u.block.unique():
        te=u.block.eq(block).to_numpy();tr=~te
        if all(tr.sum()>X.shape[1]+5 and np.linalg.matrix_rank(X[tr])==X.shape[1] for X in Xs):folds.append((tr,te))
    results=[];scores=[];cv=[]
    for X,names_j in zip(Xs,names):
        H=np.linalg.pinv(X);b=H@Y;e=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        sc=X.T*(e/lev);scores.append(sc)
        vals=[float(np.sum((Y[te]-X[te]@np.linalg.lstsq(X[tr],Y[tr],rcond=None)[0])**2)) for tr,te in folds]
        cv.append(vals)
        results.append(dict(names=names_j,A=(X.T@X).tolist(),B=(X.T@Y).tolist(),V=(sc@K@sc.T).tolist(),cv_sse=sum(vals),cv_n=sum(int(te.sum()) for tr,te in folds),condition=float(np.linalg.cond(X))))
    return dict(n=len(u),north=int((T==0).sum()),tropical=int(T.sum()),blocks=u.block.nunique(),YTY=float(Y@Y),models=results,
      cross=[dict(a=i,b=j,C=(scores[i]@K@scores[j].T).tolist()) for i in range(len(scores)) for j in range(i+1,len(scores))],
      cv_fold_sse=cv,cv_fold_n=[int(te.sum()) for tr,te in folds])
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--panel',default='h4_sixguild_panel.csv');p.add_argument('--mapping',default='source_codes.csv');p.add_argument('--network',default='private_functional_network_all.csv.gz');p.add_argument('--out',default='selective');args=p.parse_args()
    root=Path(args.archive);out=Path(args.out);out.mkdir(exist_ok=True)
    z=pd.read_csv(args.panel).merge(pd.read_csv(args.mapping),on='id',validate='one_to_one');z=z[z.region.isin(['northern_midlatitude','tropical'])].copy()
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
    r=pd.read_csv(args.network);r=r[(r.land=='mainland')&r.resolved&((r.dataset=='WOL')|r.broad)&r.plant.isin(valid)].copy()
    r['g']=np.select([r.visitor.str.startswith('bombus ',na=False),r.family.isin(BUT),r.family.isin(BIRD),r.family.isin(BEES),r.family.eq('syrphidae'),r.family.eq('sphingidae')],G,'other')
    cnt=r.drop_duplicates(['site','plant','visitor','g']).groupby(['site','study','lat','lon','plant','g']).visitor.nunique().unstack(fill_value=0).reindex(columns=G+['other'],fill_value=0).reset_index()
    cnt['six_count']=cnt[G].sum(axis=1);cnt['coverage']=cnt.six_count/(cnt.six_count+cnt.other);cnt=cnt[cnt.six_count>0]
    rows=[]
    for a in z.itertuples():
        source=set().union(*(by.get(k,set()) for k in a.codes.split('|')))
        site=cnt[cnt.plant.isin(source)]
        if site.empty:continue
        S=np.array([getattr(a,g+'_source') for g in G]);J=np.array([getattr(a,g+'_shared') for g in G])
        A=np.minimum(1,S);R=np.divide(A*J,S,out=np.zeros(6),where=S>0)
        if (R>A+1e-7).any():raise ValueError('retention exceeds opportunity')
        L=A-np.minimum(R,A)
        for tag,cov in [('all',0),('coverage50',.5)]:
            h=site[site.coverage.ge(cov)].copy()
            if h.empty:continue
            for method,factor in FACTORS.items():
                weights=h[G+['other']].to_numpy(float)*factor
                weights/=weights.sum(axis=1,keepdims=True)
                h['loss']=weights[:,:6]@L
                h['source']=weights[:,:6]@A
                v=h.groupby(['plant','study'])[['loss','source']].mean().groupby('plant').mean()
                for l,s in states.items():
                    q=contrasts(v,s)
                    if q is None:continue
                    rows.append(dict(id=a.id,trait=l,tag=tag,method=method,studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8),**q))
    panel=pd.DataFrame(rows).merge(z,on='id',validate='many_to_one')
    agg={};support=[]
    for (tag,method,l),w in panel.groupby(['tag','method','trait']):
        for cut in [30,10,60]:
            u=w[(w.effort>=cut)&(w[l+'_n']>=3)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
            key=f'{tag}_{method}_{l}_{cut}'
            support.append(dict(key=key,n=len(u),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),blocks=u.block.nunique(),median_pos=u.n_pos.median(),median_neg=u.n_neg.median()))
            if len(u)<35 or u.region.value_counts().size!=2 or u.region.value_counts().min()<8:continue
            m=fit(u,l)
            if m:agg[key]=m
    pd.DataFrame(support).to_csv(out/'support.csv',index=False)
    (out/'aggregate.json').write_text(json.dumps(agg,separators=(',',':')))
    print(pd.DataFrame(support).query("key.str.startswith('all_taxon')",engine='python').to_string(index=False));print('fitted',len(agg))
if __name__=='__main__':main()
