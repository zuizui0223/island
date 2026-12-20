"""Private local refit after six-guild public panel is available.
Compare three vs six guilds on same mainland plant-site sets in actual
source polygons and same island flora. No private inputs committed.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from shapely import from_wkt,contains_xy,make_valid
from shapely.geometry import shape
from shapely.strtree import STRtree
from wp import tree,ancestry
from h4_dispersal_fit import scale,covars
from scipy.spatial.distance import cdist

G=['Bombus','butterfly','nectar_bird','other_bee','hoverfly','hawkmoth']
BEES=['apidae','andrenidae','colletidae','halictidae','megachilidae','melittidae']
BUT=['hesperiidae','papilionidae','pieridae','lycaenidae','riodinidae','nymphalidae']
BIRD=['trochilidae','nectariniidae','meliphagidae']
TRAITS=[('shallow','tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('radial','floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('plain','flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'})]
def pair_models(u,l,compact=False):
    D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float);Y=u[l].to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u.old_share)])
    names=['intercept','isolation','tropical','isolation_x_tropical','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_total','old_share']
    if compact:
        ix=[0,1,2,3,4,5,6,7,8,9,10];W=W[:,ix];names=[names[i] for i in ix]
    keep=np.std(W,axis=0)>1e-10;keep[0]=True
    if not keep[:4].all():return None
    W=W[:,keep];names=list(np.array(names)[keep])
    old=scale(u.visitation);extra=scale(u.increment);six=scale(u.importance)
    models=[(W,names),(np.column_stack([W,old]),names+['visitation']),(np.column_stack([W,old,extra]),names+['visitation','increment']),(np.column_stack([W,six]),names+['importance'])]
    dist=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1)
    K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi)/2
    scores=[];records=[]
    # Same held-out spatial blocks for all models. No predictive ranking if a fold cannot be fitted in all models.
    splits=[]
    for block in u.block.unique():
        test=u.block.eq(block).to_numpy();train=~test
        if all(train.sum()>X.shape[1]+5 and np.linalg.matrix_rank(X[train])==X.shape[1] for X,_ in models):splits.append((train,test))
    for X,ns in models:
        if len(Y)<=X.shape[1]+10 or np.linalg.matrix_rank(X)<X.shape[1]:return None
        H=np.linalg.pinv(X);b=H@Y;e=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        sc=X.T*(e/lev);scores.append(sc)
        cv=sum(float(((Y[test]-X[test]@np.linalg.lstsq(X[train],Y[train],rcond=None)[0])**2).sum()) for train,test in splits)
        records.append(dict(names=ns,A=(X.T@X).tolist(),B=(X.T@Y).tolist(),V=(sc@K@sc.T).tolist(),cv_sse=cv,cv_n=sum(int(te.sum()) for tr,te in splits)))
    cross=[dict(a=i,b=j,C=(scores[i]@K@scores[j].T).tolist()) for i in range(len(scores)) for j in range(i+1,len(scores))]
    return dict(n=len(u),north=int((T==0).sum()),tropical=int(T.sum()),blocks=u.block.nunique(),YTY=float(Y@Y),models=records,cross=cross)
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',default='restored');p.add_argument('--panel',default='h4_sixguild_panel.csv');p.add_argument('--polygons',default='h4_guild_retention_polygons.csv.gz');p.add_argument('--network',default='private_functional_network_all.csv.gz');p.add_argument('--tdwg',default='mainland_tdwg.geojson');p.add_argument('--source-mode',choices=['native_pool','local_site'],default='native_pool');args=p.parse_args()
    root=Path(args.archive);poly=pd.read_csv(args.polygons);z=pd.read_csv(args.panel).merge(poly[['id','mainland']],on='id',validate='one_to_one');z=z[z.region.isin(['northern_midlatitude','tropical'])].copy()
    raw=pd.read_csv(root/'work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz')
    tr=pd.read_csv(root/'work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');tr=tr[tr.resolved_for_primary]
    native=pd.read_csv(root/'work/traitwise/wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz');valid=set(native.accepted_species.str.lower())
    tips,par=tree('WP');states={}
    if args.source_mode=='native_pool':
        t=json.loads(Path(args.tdwg).read_text())['features'];codes=np.array([f['properties']['LEVEL3_COD'] for f in t]);geoms=[make_valid(shape(f['geometry'])) for f in t];index=STRtree(geoms)
        nr=native.dropna(subset=['native_l3_codes']).copy();nr['name']=nr.accepted_species.str.lower();nr['code']=nr.native_l3_codes.str.split('|');nr=nr.explode('code');by={k:set(x.name) for k,x in nr.groupby('code')}
        def source_pool(source):
            # mainland polygon intersection, latitude-weighted approximate area.
            vals=[]
            for j in index.query(source,predicate='intersects'):
                a=source.intersection(geoms[j]);weight=a.area*np.cos(np.radians(a.centroid.y)) if not a.is_empty else 0.
                if weight>0:vals.append((codes[j],weight))
            total=sum(w for k,w in vals);area=source.area*np.cos(np.radians(source.centroid.y))
            if total<=0 or total/max(area,1e-9)<.8:return set()
            return set().union(*(by.get(k,set()) for k,w in vals if w/total>=.01))
    for l,trait,pos,neg in TRAITS:
        def code(x):
            k=set(x.split('|'));return 1. if k<=pos else 0. if k<=neg else np.nan
        s=tr[tr.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(code).dropna()
        s=s[s.index.str.lower().isin(tips)].sort_index()
        ss=pd.Series(s.values,index=s.index.str.lower());ss=ss[~ss.index.duplicated(keep=False)];states[l]=ss
        rr=raw[raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
        s=s[s.index.isin(rr.accepted_species)]
        def clade(sp):
            an=ancestry(tips[sp.lower()],par);return max((j for j in an if an[j]<=20),key=an.get)
        grp=pd.factorize(np.array([clade(sp) for sp in s.index]))[0]
        res=s-(np.bincount(grp,weights=s)/np.bincount(grp))[grp]
        h=rr[rr.accepted_species.isin(s.index)].copy();h['res']=h.accepted_species.map(res)
        stat=h.groupby('island_id').res.agg(['mean','size']);z[l]=z.id.map(stat['mean'])*100;z[l+'_n']=z.id.map(stat['size'])
    from h4eff_prepare import prep
    from h4eff_calibration import calibration,EX
    p,contexts,_=prep('h4eff_public/PageNicholson2021_SVE-visit-regression_data.csv')
    cal=calibration(p)
    r=pd.read_csv(args.network);r=r[(r.land=='mainland')&r.resolved&((r.dataset=='WOL')|r.broad)&r.plant.isin(valid)].copy()
    r['g']=np.select([r.visitor.str.startswith('bombus ',na=False),r.family.isin(BUT),r.family.isin(BIRD),r.family.isin(BEES),r.family.eq('syrphidae'),r.family.eq('sphingidae')],G,'other_or_unresolved')
    cnt=r.drop_duplicates(['site','plant','visitor','g']).groupby(['site','study','lat','lon','plant','g']).visitor.nunique().unstack(fill_value=0).reindex(columns=EX,fill_value=0).reset_index()
    cnt=cnt[cnt[G].sum(axis=1)>0].copy()
    # Precompute per-plant matched network shares on the exact prior source support.
    datasets={}
    for mode,tab in cal.groupby('mode'):
        m=tab.set_index('guild').reindex(EX)
        if m[['v','pi']].isna().any().any():continue
        h=cnt[['plant','study','lat','lon']].copy()
        for k in ['v','pi']:
            w=cnt[EX].to_numpy()*m[k].to_numpy();w=w/w.sum(axis=1,keepdims=True)
            h[[k+'_'+g for g in EX]]=w
        datasets[mode]=h
    rows=[]
    for a in z.itertuples():
        source=from_wkt(a.mainland);pool=source_pool(source)
        S=np.array([getattr(a,g+'_source') for g in G]);J=np.array([getattr(a,g+'_shared') for g in G])
        L=np.minimum(1,S)*(1-np.divide(J,S,out=np.zeros_like(S),where=S>0))
        for mode,h0 in datasets.items():
            h=h0[h0.plant.isin(pool)]
            if h.empty:continue
            cols=[k+'_'+g for k in ['v','pi'] for g in EX]
            v=h.groupby(['plant','study'])[cols].mean().groupby('plant').mean()
            # Hybrid uses empirical same-plant normalized shares wherever available; other plants calibrated.
            ep=contexts[contexts['mode'].eq(mode)].groupby(['plant','study'])[cols].mean().groupby('plant').mean()
            for variant in ['calibrated','hybrid']:
                v2=v.copy();overlap=v2.index.intersection(ep.index)
                if variant=='hybrid':v2.loc[overlap,cols]=ep.loc[overlap,cols]
                scores=pd.DataFrame({'visitation':v2[['v_'+g for g in G]].to_numpy()@L,'importance':v2[['pi_'+g for g in G]].to_numpy()@L},index=v2.index)
                scores['increment']=scores.importance-scores.visitation
                for l,st in states.items():
                    t=st.reindex(v2.index);P=t.eq(1);N=t.eq(0)
                    if min(P.sum(),N.sum())<3:continue
                    d=scores.loc[N].mean()-scores.loc[P].mean()
                    rows.append(dict(id=a.id,trait=l,mode=mode+'_'+variant,n_pos=int(P.sum()),n_neg=int(N.sum()),studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8),measured_fraction=float(np.isin(v2.index[P|N],overlap).mean()),**d.to_dict()))
    panel=pd.DataFrame(rows)
    out={};support=[]
    if not panel.empty:
        panel=panel.merge(z,on='id')
        for (mode,l),w in panel.groupby(['mode','trait']):
            for cut in [30,10,60]:
                for minn in [3]:
                    u=w[(w.effort>=cut)&(w[l+'_n']>=3)&(w.n_pos>=minn)&(w.n_neg>=minn)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
                    n,t=len(u),int(u.region.eq('tropical').sum())
                    support.append(dict(source=args.source_mode,mode=mode,trait=l,cut=cut,min_per_state=minn,n=n,north=n-t,tropical=t,blocks=u.block.nunique(),median_pos=u.n_pos.median(),median_neg=u.n_neg.median(),median_studies=u.studies.median(),median_measured_fraction=u.measured_fraction.median()))
                    if n<35 or min(n-t,t)<8 or u.block.nunique()<8:continue
                    for compact in [False]:
                        m=pair_models(u,l,compact)
                        if m:out[f'{mode}_{l}_{cut}_{minn}_'+('compact' if compact else 'full')]=dict(m,mode=mode,trait=l,cut=cut,min_per_state=minn,compact=compact)
    pd.DataFrame(support).to_csv('h4eff_calibrated_support'+'.csv',index=False)
    Path('h4eff_calibrated_aggregate'+'.json').write_text(json.dumps(out,separators=(',',':')))
    print(pd.DataFrame(support).to_string(index=False));print('Fitted',len(out))
if __name__=='__main__':main()
