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
def loss(m,A,R):
    return np.prod(1-m*R,axis=1)-np.prod(1-m*A,axis=1)
def contrasts(m,A,R):
    old=m.copy();old[:,3:]=0
    return np.column_stack([loss(old,A,R),loss(m,A,R)-loss(old,A,R),loss(m,A,R)])
def pair_models(u,l):
    D=scale(u.log_dist);T=u.region.eq('tropical').to_numpy(float);Y=u[l].to_numpy(float)
    W=np.column_stack([np.ones(len(u)),D,T,D*T,covars(u),scale(np.log1p(u[['effort',l+'_n','n_pos','n_neg','studies','source_total']])),scale(u.old_share)])
    names=['intercept','isolation','tropical','isolation_x_tropical','area','climate1','climate2','climate3','climate4','effort','plant_n','source_pos','source_neg','studies','source_total','old_share']
    keep=np.std(W,axis=0)>1e-10;keep[0]=True
    if not keep[:4].all():return None
    W=W[:,keep];names=list(np.array(names)[keep])
    old=scale(u.old);extra=scale(u.extra);six=scale(u.six)
    models=[(W,names),(np.column_stack([W,old]),names+['old']),(np.column_stack([W,old,extra]),names+['old','extra']),(np.column_stack([W,six]),names+['six'])]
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
            m=h[G].gt(0).to_numpy()
            h[['old','extra','six']]=contrasts(m,A,R)
            # Under independent guild opportunities, additional retained channels
            # can cover a loss of formerly available focal-three channels.
            h['rescue']=h.old*(1-np.prod(1-m[:,3:]*R[3:],axis=1))
            v=h.groupby(['plant','study'])[['old','extra','six','rescue']].mean().groupby('plant').mean()
            for l,s in states.items():
                t=s.reindex(v.index);P=t.eq(1);N=t.eq(0)
                if min(P.sum(),N.sum())<3:continue
                d=(v.loc[N].mean()-v.loc[P].mean())[['old','extra','six']]
                absvals=v.loc[P|N].mean()
                absolute={f'abs_{k}':float(absvals[k]) for k in ['old','six','rescue']}
                rows.append(dict(id=a.id,trait=l,tag=args.source_mode+'_'+tag,n_pos=int(P.sum()),n_neg=int(N.sum()),studies=h.study.nunique(),source_total=S.sum(),old_share=S[:3].sum()/max(S.sum(),1e-8),**d.to_dict(),**absolute))
    panel=pd.DataFrame(rows)
    if panel.empty:raise RuntimeError('No eligible source-network trait cells')
    panel=panel.merge(z,on='id')
    out={};support=[];substitution=[]
    for (tag,l),w in panel.groupby(['tag','trait']):
        for cut in [30,10,60]:
            u=w[(w.effort>=cut)&(w[l+'_n']>=3)].dropna(subset=[l,'block','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
            support.append(dict(tag=tag,trait=l,cut=cut,n=len(u),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),blocks=u.block.nunique(),median_pos=u.n_pos.median(),median_neg=u.n_neg.median(),median_studies=u.studies.median()))
            if len(u)<35 or u.region.value_counts().size!=2 or u.region.value_counts().min()<8:continue
            m=pair_models(u,l)
            if m:
                out[f'{tag}_{cut}_{l}']=m
                for region,sub in u.groupby('region'):
                    a=sub[['abs_old','abs_six','abs_rescue']].mean()
                    substitution.append(dict(tag=tag,trait=l,cut=cut,region=region,n=len(sub),**a.to_dict(),rescue_fraction=a.abs_rescue/a.abs_old if a.abs_old>0 else np.nan,net_change=a.abs_six-a.abs_old))
    pd.DataFrame(substitution).to_csv('h4_six_function_substitution.csv',index=False)
    pd.DataFrame(support).to_csv('h4_six_function_support.csv',index=False)
    Path('h4_six_function_aggregate.json').write_text(json.dumps(out,separators=(',',':')))
    Path('h4_six_function_provenance.json').write_text(json.dumps({k:hashlib.sha256(Path(v).read_bytes()).hexdigest() for k,v in [('panel',args.panel),('polygons',args.polygons),('network',args.network),('tdwg',args.tdwg)]},indent=2))
    print(pd.DataFrame(support).to_string(index=False));print('Fitted',list(out),flush=True)
if __name__=='__main__':main()
