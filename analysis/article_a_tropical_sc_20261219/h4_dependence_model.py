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
# Reuse exactly the previous trait/source/plant support; no raw rows exported.
def models(u,l):
    D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float);Y=u[l].to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u.old_share)])
    names=['intercept','isolation','tropical','region_slope','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_total','old_share']
    keep=np.std(W,axis=0)>1e-10;keep[0]=True
    W=W[:,keep];names=list(np.array(names)[keep])
    depraw=u[['dep_'+g for g in G]].to_numpy();dep=scale(depraw)
    # Source-gated loss: never interpret no source record as true source absence.
    S=u[[g+'_source' for g in G]].to_numpy();J=u[[g+'_shared' for g in G]].to_numpy()
    L=np.minimum(S,1)*(1-np.divide(J,S,out=np.zeros_like(S),where=S>0))
    Lraw=L.copy();L=scale(L);I=scale(dep*L)
    dist=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1)
    K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(dist)-dist*np.sqrt(1-dist**2))*2/np.pi)/2
    def design(groups,interaction):
        if groups==['pooled']:
            X=np.column_stack([W,scale(depraw.sum(axis=1)),scale(Lraw.mean(axis=1))])
            ns=names+['dep_pooled','loss_pooled']
            if interaction:X=np.column_stack([X,scale((depraw*Lraw).sum(axis=1))]);ns+=['interaction_pooled']
            return X,ns
        idx=[G.index(g) for g in groups]
        X=np.column_stack([W,dep[:,idx],L[:,idx]])
        ns=names+['dep_'+g for g in groups]+['loss_'+g for g in groups]
        if interaction:X=np.column_stack([X,I[:,idx]]);ns+=['interaction_'+g for g in groups]
        return X,ns
    def fit(X,ns,targets,splits):
        if len(Y)<=X.shape[1]+10 or np.linalg.matrix_rank(X)<X.shape[1]:return None
        H=np.linalg.pinv(X);b=H@Y;e=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        # Partial out nuisance columns; keep exact target Gram, RHS and robust score covariance.
        idx=[ns.index(k) for k in targets];ni=[i for i in range(X.shape[1]) if i not in idx]
        Z=X[:,idx];N=X[:,ni];Z=Z-N@np.linalg.lstsq(N,Z,rcond=None)[0]
        score=Z.T*(e/lev);A=Z.T@Z;B=Z.T@Y;V=score@K@score.T
        assert np.allclose(np.linalg.solve(A,B),b[idx],atol=1e-7)
        cv=sum(float(((Y[test]-X[test]@np.linalg.lstsq(X[train],Y[train],rcond=None)[0])**2).sum()) for train,test in splits)
        d=dict(names=targets,A=A.tolist(),B=B.tolist(),V=V.tolist(),cv_sse=cv,cv_n=sum(int(te.sum()) for tr,te in splits),condition=float(np.linalg.cond(X)),r2=float(1-(e@e)/((Y-Y.mean())@(Y-Y.mean()))))
        influence=np.linalg.solve(A,score)[0]
        return d,influence
    out={}
    for label,groups in [(g,[g]) for g in G]+[('joint',G),('pooled',['pooled'])]:
        X0,n0=design(groups,False);X1,n1=design(groups,True)
        # Common folds for base (no dependency/loss), main-effects only, full interaction.
        ds=[(W,names),(X0,n0),(X1,n1)];splits=[]
        for block in u.block.unique():
            te=u.block.eq(block).to_numpy();train=~te
            if all(train.sum()>X.shape[1]+5 and np.linalg.matrix_rank(X[train])==X.shape[1] for X,_ in ds):splits.append((train,te))
        fits=[fit(X,ns,['region_slope']+([k for k in ns if k.startswith('interaction_')]),splits) for X,ns in ds]
        if not all(f is not None for f in fits):continue
        out[label]=dict(n=len(u),north=int((T==0).sum()),tropical=int(T.sum()),blocks=u.block.nunique(),models=[f[0] for f in fits],cross=[float(fits[a][1]@K@fits[b][1]) for a,b in [(0,1),(0,2),(1,2)]])
    return out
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
    r=pd.read_csv(args.network);r=r[(r.land=='mainland')&r.resolved&((r.dataset=='WOL')|r.broad)&r.plant.isin(valid)].copy()
    r['g']=np.select([r.visitor.str.startswith('bombus ',na=False),r.family.isin(BUT),r.family.isin(BIRD),r.family.isin(BEES),r.family.eq('syrphidae'),r.family.eq('sphingidae')],G,'other')
    cnt=r.drop_duplicates(['site','plant','visitor','g']).groupby(['site','study','lat','lon','plant','g']).visitor.nunique().unstack(fill_value=0).reindex(columns=G+['other'],fill_value=0).reset_index()
    mask=cnt[G].gt(0);cnt['six_count']=cnt[G].sum(axis=1);cnt['coverage']=cnt.six_count/(cnt.six_count+cnt.other);cnt['old_present']=mask.iloc[:,:3].any(axis=1);cnt=cnt[cnt.six_count>0]
    rows=[]
    for a in z.itertuples():
        source=from_wkt(a.mainland)
        if args.source_mode=='local_site':site=cnt[contains_xy(source,cnt.lon.to_numpy(),cnt.lat.to_numpy())]
        else:site=cnt[cnt.plant.isin(source_pool(source))]
        if site.empty:continue
        S=np.array([getattr(a,g+'_source') for g in G]);J=np.array([getattr(a,g+'_shared') for g in G]);A=np.minimum(1,S);R=np.divide(A*J,S,out=np.zeros(6),where=S>0);R=np.clip(R,0,A)
        for tag,cov,common in [('all_six',0,False),('common_three',0,True),('coverage50',.5,False)]:
            h=site[site.coverage.ge(cov)&(site.old_present if common else True)].copy()
            if h.empty:continue
            # Fraction of observed distinct visitor taxa belonging to each guild.
            # Denominator includes visitors outside these six; equal sites/studies/plants.
            denom=h[G+['other']].sum(axis=1)
            share=h[G].div(denom,axis=0)
            exclusive=h[G].gt(0).mul((h[G+['other']].gt(0).sum(axis=1)==1),axis=0).astype(float)
            for proxy,values in [('share',share),('exclusive',exclusive)]:
                if proxy=='exclusive' and tag!='all_six':continue
                hv=h[['plant','study']].copy();hv[G]=values
                v=hv.groupby(['plant','study'])[G].mean().groupby('plant').mean()
                for l,st in states.items():
                    t=st.reindex(v.index);P=t.eq(1);N=t.eq(0)
                    if min(P.sum(),N.sum())<3:continue
                    d=v.loc[N].mean()-v.loc[P].mean()
                    # Positive contrast: negative/specialized floral state relies more on this guild.
                    row=dict(id=a.id,trait=l,tag=tag,proxy=proxy,n_pos=int(P.sum()),n_neg=int(N.sum()),studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8))
                    row.update({'dep_'+g:float(d[g]) for g in G})
                    rows.append(row)
    panel=pd.DataFrame(rows)
    if panel.empty:raise RuntimeError('No eligible source-network trait cells')
    panel=panel.merge(z,on='id')
    out={};support=[]
    for (tag,proxy,l),w in panel.groupby(['tag','proxy','trait']):
        for cut in ([30,10,60] if tag=='all_six' and proxy=='share' else [30]):
            u=w[(w.effort>=cut)&(w[l+'_n']>=3)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
            support.append(dict(tag=tag,proxy=proxy,trait=l,cut=cut,n=len(u),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),blocks=u.block.nunique()))
            if len(u)<35 or u.region.value_counts().size!=2 or u.region.value_counts().min()<8:continue
            m=models(u,l)
            for g,record in m.items():out[f'{tag}_{proxy}_{cut}_{l}_{g}']=dict(record,tag=tag,proxy=proxy,cut=cut,trait=l,guild=g)
    pd.DataFrame(support).to_csv('h4_dependence_support.csv',index=False)
    Path('h4_dependence_aggregate.json').write_text(json.dumps(out,separators=(',',':')))
    Path('h4_dependence_provenance.json').write_text(json.dumps({k:hashlib.sha256(Path(v).read_bytes()).hexdigest() for k,v in [('panel',args.panel),('polygons',args.polygons),('network',args.network),('tdwg',args.tdwg),('flora',root/'work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz'),('traits',root/'work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz')]},indent=2))
    print(pd.DataFrame(support).to_string(index=False));print('Model families:',len(out),flush=True)
if __name__=='__main__':main()
