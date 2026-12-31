"""H4: explain regional isolation contrasts with three-guild source composition and expected shared richness."""
import json,hashlib,sys
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import hypergeom
from scipy.spatial.distance import cdist
from wp import tree,ancestry
from h4_dispersal_fit import scale
from h4_guild_retention import rare

FACETS=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/h4_retention/h4_guild_retention_facets.json')
p=pd.read_csv('h4_guild_retention_polygons.csv.gz')
f=json.loads(FACETS.read_text());lookup={(x['id'],x['side'],x['guild']):x for x in f['rows']}
guilds=['Bombus','butterfly','nectar_bird']
rows=[]
for a in p.itertuples():
    ss=[[lookup[a.id,side,g] for g in guilds] for side in ['mainland','island']]
    if not all(q['ok'] for s in ss for q in s):continue
    totals=[sum(sum(q['species'].values()) for q in s) for s in ss];n=min(totals)
    if n<10:continue
    row=dict(id=a.id,effort=n,source_records=totals[0],island_records=totals[1])
    for j,g in enumerate(guilds):
        S,I=[s[j]['species'] for s in ss]
        for k,v in zip(['source','island','shared','gain'],rare(S,I,*totals,n)):
            row[g+'_'+k]=v
    rows.append(row)
z=p.drop(columns=['island','mainland']).merge(pd.DataFrame(rows),on='id')
z=z[z.region.isin(['northern_midlatitude','tropical'])].copy()
z['source_total']=z[[g+'_source' for g in guilds]].sum(axis=1)
z=z[z.source_total>0].copy()
for g in guilds:
    z[g+'_share']=z[g+'_source']/z.source_total
    # Contribution to source pool retained = source share times conditional retention.
    # Exactly zero contribution (NOT retention rate) if guild expectation is zero.
    z[g+'_contrib']=z[g+'_shared']/z.source_total
    z[g+'_rate']=np.where(z[g+'_source']>=1,z[g+'_shared']/z[g+'_source'],np.nan)
assert (z[[g+'_contrib' for g in guilds]].sum(axis=1)<=1+1e-10).all()
raw=pd.read_csv('work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz')
a=pd.read_csv('work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');a=a[a.resolved_for_primary]
tips,par=tree('WP')
defs=[('shallow','tube_depth_class',{'shallow','absent_or_open'},{'intermediate','deep'}),('radial','floral_symmetry',{'actinomorphic'},{'zygomorphic'}),('plain','flower_primary_color',{'white','green_brown_inconspicuous'},{'yellow_orange','red_pink','blue_purple'})]
labs=[d[0] for d in defs]
def outcomes(dep,native):
    v=z.copy()
    r=raw[raw.origin_status.eq('native') if native else raw.origin_status.ne('introduced')][['island_id','accepted_species']].drop_duplicates()
    for l,trait,pos,neg in defs:
        def code(x):
            u=set(x.split('|'));return 1. if u<=pos else 0. if u<=neg else np.nan
        s=a[a.trait_name.eq(trait)].set_index('accepted_species').canonical_signature.map(code).dropna()
        s=s[s.index.str.lower().isin(tips)&s.index.isin(r.accepted_species)].sort_index()
        def clade(sp):
            an=ancestry(tips[sp.lower()],par);return max((j for j in an if an[j]<=dep),key=an.get)
        group=pd.factorize(np.array([clade(sp) for sp in s.index]))[0]
        res=s-(np.bincount(group,weights=s)/np.bincount(group))[group]
        h=r[r.accepted_species.isin(s.index)].copy();h['res']=h.accepted_species.map(res)
        stat=h.groupby('island_id').res.agg(['mean','size']);v[l]=v.id.map(stat['mean'])*100;v[l+'_n']=v.id.map(stat['size'])
    return v
def columns(u,interaction=False):
    D=scale(np.log1p(u.distance));T=u.region.eq('tropical').to_numpy(float)
    controls=scale(np.column_stack([np.log1p(u.area),u[['climate_pc1','climate_pc2','climate_pc3','climate_pc4']],np.log1p(u[['effort']+[l+'_n' for l in labs]])]))
    X=np.column_stack([np.ones(len(u)),D,T,D*T,controls])
    names=['intercept','isolation','tropical','isolation_x_tropical','area','climate1','climate2','climate3','climate4','effort']+[l+'_n' for l in labs]
    S=scale(np.column_stack([np.log1p(u.source_total),u[['Bombus_share','nectar_bird_share']]]))
    R=scale(u[[g+'_contrib' for g in guilds]])
    x=[(X,names), (np.column_stack([X,S]),names+['source_total','source_Bombus_share','source_bird_share']), (np.column_stack([X,S,R]),names+['source_total','source_Bombus_share','source_bird_share']+[g+'_retention_contribution' for g in guilds])]
    x.append((np.column_stack([x[-1][0],D[:,None]*S[:,1:]]),x[-1][1]+['isolation_x_source_Bombus_share','isolation_x_source_bird_share']))
    return x
def matrices(u):
    ds=np.clip(cdist(u[['x','y','z']],u[['x','y','z']])*6371.0088/2000,0,1)
    K=(np.equal.outer(u.block.to_numpy(),u.block.to_numpy())+(np.arccos(ds)-ds*np.sqrt(1-ds**2))*2/np.pi)/2
    Y=u[labs].to_numpy();out=[];scores=[]
    for X,names in columns(u):
        if len(u)<=X.shape[1]+10 or np.linalg.matrix_rank(X)<X.shape[1]:return None
        H=np.linalg.pinv(X);b=H@Y;res=Y-X@b;lev=1-np.einsum('ij,ji->i',X,H)
        if lev.min()<1e-7:return None
        S=[X.T*(res[:,j]/lev) for j in range(len(labs))];scores.append(S)
        # Geographic blocks are held out; source overlap can remain across blocks.
        sq=np.zeros(len(labs));ncv=0
        for block in u.block.unique():
            test=u.block.eq(block).to_numpy();train=~test
            # primary CV only; no held-out response enters fit
            if train.sum()<=X.shape[1]+5 or np.linalg.matrix_rank(X[train])<X.shape[1]:continue
            pred=X[test]@np.linalg.lstsq(X[train],Y[train],rcond=None)[0];sq+=((Y[test]-pred)**2).sum(0);ncv+=test.sum()
        out.append(dict(names=names,A=(X.T@X).tolist(),B=(X.T@Y).tolist(),V=[(s@K@s.T).tolist() for s in S],cv_sse=sq.tolist(),cv_n=int(ncv)))
    cross=[]
    for a in range(len(scores)):
        for b in range(a+1,len(scores)):
            cross.append(dict(a=a,b=b,C=[(s@K@q.T).tolist() for s,q in zip(scores[a],scores[b])]))
    return dict(n=len(u),blocks=u.block.nunique(),north=int(u.region.eq('northern_midlatitude').sum()),tropical=int(u.region.eq('tropical').sum()),YTY=(Y.T@Y).tolist(),models=out,cross=cross)
runs={};summ=[]
for dep,native,cut,minplant in [(20,False,30,3),(20,False,10,3),(20,False,60,3),(10,False,30,3),(40,False,30,3),(20,True,30,3),(20,False,30,10)]:
    v=outcomes(dep,native)
    u=v[(v.effort>=cut)&(v[[l+'_n' for l in labs]]>=minplant).all(axis=1)].dropna(subset=labs+['block','climate_pc1','climate_pc2','climate_pc3','climate_pc4']).copy()
    tag=f'clade{dep}_native{int(native)}_effort{cut}_plant{minplant}'
    if len(u)<35 or u.block.nunique()<8 or u.region.value_counts().min()<10:continue
    m=matrices(u)
    if m is None:continue
    runs[tag]=m
    for reg,w in u.groupby('region'):
        for g in guilds:
            summ.append(dict(tag=tag,region=reg,guild=g,n=len(w),source_mean=w[g+'_source'].mean(),source_share=w[g+'_share'].mean(),retained_contribution=w[g+'_contrib'].mean(),conditional_rate=w[g+'_rate'].mean(),conditional_n=w[g+'_rate'].notna().sum()))
    print(tag,m['n'],m['north'],m['tropical'],m['blocks'],flush=True)
assert 'clade20_native0_effort30_plant3' in runs
Path('h4_floral_guild_aggregate.json').write_text(json.dumps(dict(labels=labs,facet_sha256=hashlib.sha256(FACETS.read_bytes()).hexdigest(),runs=runs),separators=(',',':')))
pd.DataFrame(summ).to_csv('h4_floral_guild_baseline.csv',index=False)
