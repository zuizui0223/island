import argparse, hashlib, json, pathlib, math
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.stats import t


PC=[f'climate_pc{i}' for i in range(1,5)]
FOCAL=['area','hetero','inner_gap','outer_gap','bombus']
BASE=FOCAL+PC+['abs_lat','effort','coverage']
TRAIT=['flower_color','flower_shape','pollination_guild','self_incompatibility','mating_system']
def sqdis(x):
    x=np.asarray(x,float)
    return float(2*x.var(axis=0,ddof=1).sum()) if len(x)>1 else np.nan
def mismatch(x):
    c=pd.Series(x).value_counts().to_numpy(float); n=c.sum()
    return float(1-(c*(c-1)).sum()/(n*(n-1))) if n>1 else np.nan
def entropy(c):
    q=np.asarray(c,float); q=q[q>0]; q=q/q.sum()
    return float(-(q*np.log(q)).sum()) if len(q) else np.nan
def xyz(lat,lon):
    a,b=np.radians(lat),np.radians(lon)
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
def km(chord):return 12742*np.arcsin(np.clip(chord/2,0,1))
def cluster_geo(geo,threshold):
    q=geo.copy();u=xyz(q.island_latitude,q.island_longitude)
    q['group']=fcluster(linkage(pdist(u),method='complete'),2*np.sin(threshold/12742),criterion='distance')
    return q
def geography(g):
    q=g.copy()
    required=['island_id','area_km2','island_latitude','island_longitude','distance_to_continent_km','environmental_compatibility_mean','analysis_regime']+PC
    if not set(required)<=set(q):raise ValueError('missing geography columns')
    for c in required[1:]:
        if c!='analysis_regime':q[c]=pd.to_numeric(q[c],errors='coerce')
    q=q.dropna(subset=['island_id','area_km2','island_latitude','island_longitude','distance_to_continent_km']+PC)
    q=q[q.area_km2.gt(0)&q.distance_to_continent_km.ge(0)&q.island_latitude.abs().le(90)&q.island_longitude.abs().le(180)]
    if q.island_id.duplicated().any():raise ValueError('duplicate geographic id')
    assert (q[PC].std()>0).all()
    q[PC]=(q[PC]-q[PC].mean())/q[PC].std(ddof=0)
    return q.sort_values('island_id').reset_index(drop=True)
def geo_groups(q):
    records=[]
    for i,a in q.groupby('group'):
        if len(a)<3:continue
        u=xyz(a.island_latitude,a.island_longitude);D=km(squareform(pdist(u))); np.fill_diagonal(D,np.inf)
        ctr=u.mean(0);lat=np.degrees(np.arctan2(ctr[2],np.hypot(ctr[0],ctr[1])));lon=np.degrees(np.arctan2(ctr[1],ctr[0]))
        vals=a.environmental_compatibility_mean
        r={'group':i,'n_geo_islands':len(a),'area':np.log1p(a.area_km2.sum()),'hetero':sqdis(a[PC]),'inner_gap':np.log1p(np.median(D.min(1))),'outer_gap':np.log1p(a.distance_to_continent_km.min()),'min_mainland_km':a.distance_to_continent_km.min(),'bombus':float(vals.mean()) if vals.notna().all() else np.nan,'abs_lat':abs(lat),'block':f'{int((lat+90)//10)}_{int((lon+180)//10)}'}
        r.update(a[PC].mean().to_dict());records.append(r)
    return pd.DataFrame(records)
def traits(e,channels,mode):
    q=e[e.field.isin(TRAIT)&e.source_backed.astype(str).str.lower().eq('true')&~e.evidence_type.astype(str).str.lower().eq('inference')&e.confidence.astype(str).str.lower().eq('medium')].copy()
    q=q[q.value.notna()&q.species.notna()];q['value']=q.value.astype(str).str.strip();q=q[~q.value.str.lower().isin(['','unknown','nan','likely_sc','likely_si'])]
    q=q.groupby(['species','field']).value.agg(lambda s:s.iloc[0] if s.nunique()==1 else np.nan).unstack()
    if mode=='reported':
        c=channels[channels.field.isin(TRAIT)&channels.selected_origin.eq('reported')].copy()
        c=c[c.reported_value.notna()&~c.reported_value.astype(str).str.lower().isin(['unknown','nan','likely_sc','likely_si',''])]
        q=c.drop_duplicates(['species','field']).pivot(index='species',columns='field',values='reported_value')
    return q.reindex(columns=TRAIT)
def make_panels(roster,geo,T,status=None):
    meta=geo_groups(geo)
    q=roster.merge(geo[['island_id','group']+PC],on='island_id',how='inner',validate='many_to_one')
    q=q[q.group.isin(meta.group)]
    if status is not None:
        q=q.merge(status,on=['island_id','species'],how='left',validate='one_to_one')
        q=q[q.origin_status.isin(['native','endemic'])]
    eligible=q.groupby('group').island_id.nunique();q=q[q.group.isin(eligible[eligible>=2].index)]
    # Species centroid of occupied island climates; equal islands, not GBIF record-weighted.
    s=q.groupby(['group','genus','species'],as_index=False).agg(**{p:(p,'mean') for p in PC},n_records=('n_records','sum'),n_islands=('island_id','nunique'))
    s=s.merge(T,left_on='species',right_index=True,how='left',validate='many_to_one')
    total_eff=q.groupby('group').n_records.sum()
    matched_species=set(T.dropna(subset=['flower_color','flower_shape']).index)
    matched_occ=q[q.species.isin(matched_species)].groupby(['group','genus']).island_id.nunique()
    guilds=s.dropna(subset=['pollination_guild']).groupby(['group','pollination_guild']).size()
    all_guild={g:p.droplevel(0) for g,p in guilds.groupby(level=0)}
    all_n=s.groupby('group').size()
    # Nonfocal background is ecological composition, not an independent measured service.
    M=meta.set_index('group');out=[]
    for (grp,gen),a in s.groupby(['group','genus'],sort=True):
        if len(a)<3:continue
        b=a.dropna(subset=['flower_color','flower_shape'])
        if matched_occ.get((grp,gen),0)<2:b=b.iloc[:0]
        guild=a.pollination_guild.value_counts()
        g=all_guild.get(grp,pd.Series(dtype=float)).subtract(guild,fill_value=0);g=g.clip(lower=0)
        den=all_n[grp]-len(a);gcoverage=g.sum()/den if den>0 else np.nan
        m=M.loc[grp];available=m.hetero
        all_disp=sqdis(a[PC]);matched=sqdis(b[PC]) if len(b)>=3 else np.nan
        # at least two occupied islands among matched taxa: centroid dispersion can still be zero, valid.
        r={'group':grp,'genus':gen,'n_all':len(a),'n_match':len(b),'coverage':len(b)/len(a),'effort':np.log1p(total_eff[grp]),'rich_all':np.log(len(a)),'rich_match':np.log(len(b)) if len(b)>=3 else np.nan,'climate_all':all_disp/available if available>1e-10 else np.nan,'climate_raw_all':all_disp,'climate_match':matched/available if available>1e-10 else np.nan,'climate_raw_match':matched,'functional':(mismatch(b.flower_color)+mismatch(b.flower_shape))/2 if len(b)>=3 else np.nan,'guild_entropy':entropy(g) if g.sum()>=5 else np.nan,'guild_coverage':gcoverage}
        for col in ('self_incompatibility','mating_system'):
            y=b[col].dropna()
            r[col+'_disparity']=mismatch(y) if len(y)>=3 else np.nan
        out.append(r)
    if not out:return pd.DataFrame(),{'observed_islands':int(q.island_id.nunique()),'groups':int(q.group.nunique()),'species':int(q.species.nunique())}
    o=pd.DataFrame(out).merge(meta,on='group',validate='many_to_one')
    return o,{'observed_islands':int(q.island_id.nunique()),'groups':int(q.group.nunique()),'species':int(q.species.nunique()),'observed_rows':len(q),'genus_groups':len(o),'matched_genus_groups':int(o.functional.notna().sum()),'sc_groups':int(o.self_incompatibility_disparity.notna().sum()),'mating_groups':int(o.mating_system_disparity.notna().sum())}
def fit(p,ys,xs):
    d=p.dropna(subset=ys+xs+['group','genus','block']).copy()
    # Repeat genus requirement for within-genus comparisons. Singletons do not identify effects.
    keep=d.genus.value_counts();d=d[d.genus.isin(keep[keep>=2].index)]
    n=len(d); ng=d.genus.nunique(); nb=d.block.nunique(); nu=d.group.nunique()
    result={'n':n,'genera':int(ng),'neighborhoods':int(nu),'blocks':int(nb)}
    if n<200 or ng<20 or nb<15 or nu<30 or n<=ng+len(xs):return {**result,'status':'insufficient support'}
    cols=ys+xs;v=d[cols].astype(float)
    sd=v.std(ddof=0)
    if (sd<=1e-10).any():return {**result,'status':'constant variable','constant':sd[sd<=1e-10].index.tolist()}
    v=(v-v.mean())/sd
    # One scaling and common row set for the paired standardized response differences.
    within=v-v.groupby(d.genus).transform('mean')
    X=within[xs].to_numpy()
    if np.linalg.matrix_rank(X)<len(xs):return {**result,'status':'rank deficiency'}
    gg=pd.factorize(d.genus)[0];bb=pd.factorize(d.block)[0]
    res=[]
    def model(y,lab,kind):
        beta=np.linalg.lstsq(X,y,rcond=None)[0]
        residual=y-X@beta
        bread=np.linalg.inv(X.T@X)
        score=X*residual[:,None]
        def meat(labels):
            _,indices=np.unique(labels,return_inverse=True)
            k=int(indices.max()+1)
            sums=np.zeros((k,X.shape[1]))
            np.add.at(sums,indices,score)
            # CR1 correction including absorbed genus intercepts.
            return k/(k-1)*(n-1)/(n-len(xs)-ng)*(sums.T@sums)
        cov=bread@(meat(gg)+meat(bb)-meat(gg*(nb+1)+bb))@bread
        diag=np.diag(cov)
        for i,key in enumerate(xs):
            se=np.sqrt(diag[i]) if diag[i]>0 else np.nan
            if not np.isfinite(se):
                res.append({'response':lab,'type':kind,'predictor':key,'beta':float(beta[i]),'status':'nonpositive cluster variance'});continue
            df=min(ng,nb)-1;crit=t.ppf(.975,df);b=beta[i];pval=2*t.sf(abs(b/se),df)
            res.append(dict(response=lab,type=kind,predictor=key,beta=float(b),se=float(se),lo=float(b-crit*se),hi=float(b+crit*se),p=float(pval),status='fit'))
    for y in ys:model(within[y].to_numpy(),y,'slope')
    for i,y in enumerate(ys):
        for z in ys[i+1:]:model((within[y]-within[z]).to_numpy(),y+' minus '+z,'paired_difference')
    primary=[r for r in res if r['type']=='paired_difference' and r['predictor'] in FOCAL]
    if primary:
        ordered=sorted(primary,key=lambda q:q.get('p',1.));running=0.
        for j,r in enumerate(ordered):
            running=max(running,min(1.,(len(ordered)-j)*r.get('p',1.)))
            r['p_holm_paired']=float(running)
    return {**result,'status':'fit','models':res}
def load_roster(path,taxa,eligible):
    r=pd.read_csv(path,low_memory=False)
    if 'accepted_species' in r and 'species' not in r:r=r.rename(columns={'accepted_species':'species'})
    r=r[['island_id','species','n_records']].copy()
    r=r.dropna(subset=['island_id','species']);r['species']=r.species.astype(str).str.strip()
    r=r[r.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+')&r.species.isin(eligible)]
    r=r[r.n_records.notna()&pd.to_numeric(r.n_records,errors='coerce').gt(0)]
    r['n_records']=pd.to_numeric(r.n_records)
    tt=taxa[['accepted_species','genus']].dropna().drop_duplicates().rename(columns={'accepted_species':'species'})
    tt=tt[~tt.species.duplicated(keep=False)]
    r=r.groupby(['island_id','species'],as_index=False).n_records.sum().merge(tt,on='species',how='inner',validate='many_to_one')
    return r
def main():
    p=argparse.ArgumentParser()
    for c in ('roster','taxa','geo','evidence','channels','eligibility','output'):p.add_argument('--'+c,required=True)
    p.add_argument('--native-status');args=p.parse_args()
    geo=geography(pd.read_csv(args.geo,low_memory=False))
    el=pd.read_csv(args.eligibility,low_memory=False)
    eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
    raw=load_roster(args.roster,pd.read_csv(args.taxa,low_memory=False),eligible)
    e=pd.read_csv(args.evidence,low_memory=False);c=pd.read_csv(args.channels,low_memory=False)
    strict=traits(e,c,'strict');broad=traits(e,c,'reported')
    status=None
    if args.native_status:
        z=pd.read_csv(args.native_status,usecols=['island_id','accepted_species','origin_status']).rename(columns={'accepted_species':'species'})
        if not z.duplicated(['island_id','species']).any():status=z
    out={'source':'own GBIF roster + own trait ledger + corrected geography, no external checklist substituted','status_scope':'native panel available' if status is not None else 'native/endemic status NOT TESTED (canonical artifact unavailable)','eligible_master_species':len(eligible),'angiosperm_binomial_observed_species':int(raw.species.nunique()),'observed_islands':int(raw.island_id.nunique()),'observed_rows':len(raw),'geo_islands':len(geo),'strict_trait_coverage':strict.notna().sum().to_dict(),'reported_trait_coverage':broad.notna().sum().to_dict(),'panels':[]}
    for threshold,mode,scope in [(250,'strict','all'),(500,'strict','all'),(250,'reported','all')]+([(250,'strict','native')] if status is not None else []):
        q=cluster_geo(geo,threshold)
        tab,support=make_panels(raw,q,strict if mode=='strict' else broad,status if scope=='native' else None)
        r={'threshold_km':threshold,'trait_mode':mode,'scope':scope,'support':support}
        if not tab.empty:
            y=['rich_match','climate_match','functional']
            r['paired_main']=fit(tab,y,BASE)
            r['all_observed_taxonomic_climate']=fit(tab,['rich_all','climate_all'],[x for x in BASE if x!='coverage'])
            r['paired_raw_climate']=fit(tab,['rich_match','climate_raw_match','functional'],BASE)
            r['biotic_proxy']=fit(tab,y,BASE+['guild_entropy','guild_coverage'])
            r['remote_subset']=fit(tab[tab.min_mainland_km>=300],y,BASE)
        out['panels'].append(r)
        print(json.dumps({'threshold':threshold,'mode':mode,'scope':scope,'support':support,'primary_status':r.get('paired_main',{}).get('status')}),flush=True)
    pathlib.Path(args.output).parent.mkdir(parents=True,exist_ok=True)
    pathlib.Path(args.output).write_text(json.dumps(out,indent=2,allow_nan=False))
    # no species, genus or island identities exported
    print('OWN_DB_COMPLETE',json.dumps({k:v for k,v in out.items() if k!='panels'}),flush=True)
def selftest():
    x=np.array([[0.,0],[2,0],[3,1]])
    assert np.isclose(sqdis(x),pdist(x,'sqeuclidean').mean())
    assert np.isclose(mismatch(['a','a','b']),2/3)
    assert np.isclose(entropy([2,2]),np.log(2))
    q=pd.DataFrame({'island_latitude':[0,0,0,0],'island_longitude':[0,1,2,175]})
    y=cluster_geo(q,250);assert y.group.nunique()==2
    assert km(pdist(xyz([0,0],[0,1])))[0]>110
    # actual paired response contrast = difference of standardized slope coefficients
    rng=np.random.default_rng(145);N=600
    a=pd.DataFrame({'genus':np.tile(np.arange(30),20),'group':np.repeat(np.arange(40),15),'block':np.repeat(np.arange(20),30),'x':rng.normal(size=N)})
    a['y']=a.x+rng.normal(size=N);a['z']=-a.x+rng.normal(size=N)
    o=fit(a,['y','z'],['x']);assert o['status']=='fit'
    r=[m['beta'] for m in o['models']];assert np.isclose(r[2],r[0]-r[1])
    print('PASS: disparity identity, categorical mismatch, complete linkage, geographic distances, paired slope tests')
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--selftest']:selftest()
    else:main()
