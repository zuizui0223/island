"""Species x island direct empirical transfer. Candidate presence is not colonization.
Native-range intersection uses prior TDWG source mapping. No trait-imputed weights.
"""
import numpy as np,pandas as pd,json
from pathlib import Path
from shapely import from_wkt,make_valid
from shapely.geometry import shape
from shapely.strtree import STRtree
from h4eff_prepare import prep,G
from wp import tree,ancestry
from h4eff_model import TRAITS
from scipy.linalg import qr
from scipy.stats import t
from statsmodels.stats.sandwich_covariance import cov_cluster_2groups
import statsmodels.api as sm
import patsy
root=Path('restored')
native=pd.read_csv(root/'work/traitwise/wcvp/ch1-wcvp/ranges/wcvp_native_range_summary.csv.gz')
native['plant']=native.accepted_species.str.lower()
p,z,_=prep('h4eff_data/PageNicholson2021_SVE-visit-regression_data.csv')
# Strict matched observations only. Regional transfer is assessed from species
# measurements regardless of study location, as in prior source-pool analysis.
cols=[k+'_'+g for k in ['v','pi'] for g in G+['other_or_unresolved']]
z=z[z['mode'].eq('strict')]
v=z.groupby(['plant','study'])[cols].mean().groupby('plant').mean()
nr=native[native.plant.isin(v.index)].dropna(subset=['native_l3_codes']).copy()
nr['code']=nr.native_l3_codes.str.split('|');nr=nr.explode('code')
by={k:set(x.plant) for k,x in nr.groupby('code')}
t0=json.loads(Path('mainland_tdwg.geojson').read_text())['features'];codes=np.array([f['properties']['LEVEL3_COD'] for f in t0]);geoms=[make_valid(shape(f['geometry'])) for f in t0];index=STRtree(geoms)
tips,par=tree('WP')
tr=pd.read_csv(root/'work/traitwise/source/snapshot/chapter1_trait_state_audit_direct.csv.gz');tr=tr[tr.resolved_for_primary]
tr['plant']=tr.accepted_species.str.lower()
states={}
for l,trait,pos,neg in TRAITS:
    s=tr[tr.trait_name.eq(trait)].set_index('plant').canonical_signature.map(lambda x:1 if set(x.split('|'))<=pos else 0 if set(x.split('|'))<=neg else np.nan).dropna()
    states[l]=s[~s.index.duplicated(keep=False)]
raw=pd.read_csv(root/'work/traitwise/source/fixed/canonical/input/chapter1_status_flora.csv.gz')
raw['plant']=raw.accepted_species.str.lower()
# Exclude introduced occurrences from response, and do not count them as native.
present=set(zip(raw[raw.origin_status.ne('introduced')].island_id,raw[raw.origin_status.ne('introduced')].plant))
introduced=set(zip(raw[raw.origin_status.eq('introduced')].island_id,raw[raw.origin_status.eq('introduced')].plant))
panel=pd.read_csv('h4_sixguild_panel.csv').merge(pd.read_csv('h4_guild_retention_polygons.csv.gz')[['id','mainland']],on='id',validate='one_to_one')
panel=panel[panel.region.isin(['northern_midlatitude','tropical']) & (panel.effort>=30)]
rows=[]
for a in panel.itertuples():
    source=from_wkt(a.mainland);vals=[]
    for j in index.query(source,predicate='intersects'):
        b=source.intersection(geoms[j]);weight=b.area*np.cos(np.radians(b.centroid.y)) if not b.is_empty else 0
        if weight>0:vals.append((codes[j],weight))
    total=sum(w for k,w in vals);area=source.area*np.cos(np.radians(source.centroid.y))
    if total<=0 or total/max(area,1e-9)<.8:continue
    pool=set().union(*(by.get(k,set()) for k,w in vals if w/total>=.01))
    S=np.array([getattr(a,g+'_source') for g in G]);J=np.array([getattr(a,g+'_shared') for g in G])
    L=np.minimum(1,S)*(1-np.divide(J,S,out=np.zeros_like(S),where=S>0))
    for sp in sorted(pool & set(v.index) & set(tips)):
        if (a.id,sp) in introduced:continue
        an=ancestry(tips[sp],par);clade=max((j for j in an if an[j]<=20),key=an.get)
        w=v.loc[sp]
        r=dict(island=a.id,block=a.block,plant=sp,clade=clade,T=int(a.region=='tropical'),y=int((a.id,sp) in present),visit=w[['v_'+g for g in G]].to_numpy()@L,imp=w[['pi_'+g for g in G]].to_numpy()@L)
        r['inc']=r['imp']-r['visit']
        for l,st in states.items():r[l]=st.get(sp,np.nan)
        rows.append(r)
d=pd.DataFrame(rows);print('Panel',len(d),d.plant.nunique(),d.island.nunique())
out=[];support=[];aggregate=[]
for l,_,_,_ in TRAITS:
    u=d.dropna(subset=[l]).copy();u['F']=u[l]
    for region,sub in [('both',u),('north',u[u['T'].eq(0)]),('tropics',u[u['T'].eq(1)])]:
        h=sub.copy()
        for (reg,f),j in h.groupby(['T','F']):
            support.append(dict(trait=l,analysis=region,region=int(reg),state=int(f),pairs=len(j),plants=j.plant.nunique(),islands=j.island.nunique(),blocks=j.block.nunique(),recorded=int(j.y.sum()),not_recorded=int((1-j.y).sum()),clades=j.clade.nunique()))
        if h.empty:continue
        cells=h.groupby(['T','F']).agg(plants=('plant','nunique'),islands=('island','nunique'),y=('y','sum'),n=('y','size'))
        # Avoid interpreting underidentified interactions even if numerical fit is possible.
        if len(cells)!=(4 if region=='both' else 2) or (cells.plants<3).any() or (cells.islands<5).any() or (cells.y<3).any() or ((cells.n-cells.y)<3).any() or h.block.nunique()<8 or h.clade.nunique()<8:continue
        if region=='both':
            forms=['visit*F*T','imp*F*T','visit*F*T+inc*F*T']
        else:forms=['visit*F','imp*F','visit*F+inc*F']
        for formula in forms:
            X=patsy.dmatrix('C(island)+C(plant)+'+formula,h,return_type='dataframe')
            # residualize exact species and island FE, retain only identifiable terms
            fe=[k for k in X if k=='Intercept' or k.startswith('C(') or k in ['F','T','F:T']]
            Q,RR,piv=qr(X[fe].to_numpy(),mode='economic',pivoting=True)
            n=(abs(np.diag(RR))>1e-9).sum();Q=Q[:,:n]
            focal=[k for k in X if k not in fe]
            Z=X[focal].to_numpy(copy=True);Z-=Q@(Q.T@Z)
            if np.linalg.matrix_rank(Z)<len(focal):continue
            X2=np.column_stack([Q,Z]);m=sm.OLS(h.y,X2).fit()
            cov,_,_=cov_cluster_2groups(m,pd.factorize(h.block)[0],pd.factorize(h.clade)[0])
            df=min(h.block.nunique(),h.clade.nunique())-1
            aggregate.append(dict(meta=dict(trait=l,analysis=region,model=formula,n=len(h),plants=h.plant.nunique(),islands=h.island.nunique(),blocks=h.block.nunique(),clades=h.clade.nunique()),terms=focal,A=(Z.T@Z).tolist(),B=(Z.T@h.y.to_numpy()).tolist(),meat=((Z.T@Z)@cov[n:,n:]@(Z.T@Z)).tolist(),df=df))
            for j,k in enumerate(focal,start=n):
                se=np.sqrt(cov[j,j]) if cov[j,j]>0 else np.nan;b=m.params.iloc[j]
                out.append(dict(trait=l,analysis=region,model=formula,term=k,n=len(h),plants=h.plant.nunique(),islands=h.island.nunique(),blocks=h.block.nunique(),clades=h.clade.nunique(),beta=b,se=se,lo=b-t.ppf(.975,df)*se,hi=b+t.ppf(.975,df)*se,p=2*t.sf(abs(b)/se,df)))
Path('h4eff_species_aggregate.json').write_text(json.dumps(aggregate))
pd.DataFrame(support).to_csv('h4eff_species_support.csv',index=False)
pd.DataFrame(out).to_csv('h4eff_species_results.csv',index=False)
print(pd.DataFrame(support).to_string(index=False));print(pd.DataFrame(out).to_string(index=False))
