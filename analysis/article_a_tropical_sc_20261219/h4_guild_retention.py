"""H4 expanded macro test; distinct source availability, shared-species retention and gains."""
import concurrent.futures as cf, json,time
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from h4_dispersal_gbif import G,DATA,keys,fetch
from h4_dispersal_fit import model,scale,covars

def rare(s,i,M,I,n):
    if n<10 or min(M,I)<n:return (np.nan,)*4
    names=sorted(set(s)|set(i))
    fs=np.array([s.get(k,0) for k in names],int);fi=np.array([i.get(k,0) for k in names],int)
    ps=hypergeom.sf(0,M,fs,n);pi=hypergeom.sf(0,I,fi,n)
    # independent rarefaction of the two samples, exact expected common species
    a,b=float(ps.sum()),float(pi.sum());shared=float(ps@pi)
    return a,b,shared,max(0.,b-shared)

def cov(z,extra):
    D=np.column_stack([covars(z),scale(np.log1p(z[extra])),pd.get_dummies(z.region,drop_first=True,dtype=float)])
    keep=[]
    for j in range(D.shape[1]):
        if np.linalg.matrix_rank(np.column_stack([np.ones(len(z)),D[:,keep+[j]]]))>len(keep)+1:keep.append(j)
    return D[:,keep]

def main():
    p=pd.read_csv('h4_guild_retention_polygons.csv.gz')
    ks=keys()
    Path('h4_guild_retention_taxa.json').write_text(json.dumps(ks,indent=2))
    tasks=[(a.id,s,g,getattr(a,s)) for a in p.itertuples() for s in ['island','mainland'] for g in G]
    results=[]
    with cf.ThreadPoolExecutor(max_workers=6) as pool:
        for i,f in enumerate(cf.as_completed([pool.submit(fetch,a,ks) for a in tasks]),1):
            results.append(f.result())
            if i%60==0:print(i,len(tasks),flush=True)
    Path('h4_guild_retention_facets.json').write_text(json.dumps({'dataset':DATA,'timestamp':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'rows':results}))
    lookup={(r['id'],r['side'],r['guild']):r for r in results}
    rows=[]
    # Pair-specific effort preserves the direct comparison when an unrelated third guild fails.
    for a in p.itertuples():
        for other in ['butterfly','nectar_bird']:
            pair=['Bombus',other]
            rr=[[lookup[a.id,s,g] for g in pair] for s in ['mainland','island']]
            if not all(r['ok'] for ss in rr for r in ss):continue
            totals=[sum(sum(r['species'].values()) for r in ss) for ss in rr]
            for mode in ['pair_effort','within_guild']:
                d=dict(id=a.id,comparison=other,mode=mode)
                for j,g in enumerate(pair):
                    S,I=[ss[j]['species'] for ss in rr]
                    M,N=totals if mode=='pair_effort' else [sum(S.values()),sum(I.values())]
                    n=min(M,N)
                    vals=rare(S,I,M,N,n)
                    for k,v in zip(['source','island','shared','gain'],vals):d[g+'_'+k]=v
                    d[g+'_effort']=n;d[g+'_source_observed']=len(S);d[g+'_island_observed']=len(I)
                rows.append(d)
    z=pd.DataFrame(rows)
    assert len(z),'No completed paired results'
    z=z.merge(p.drop(columns=['island','mainland']),on='id');z['log_area']=np.log1p(z.area);z['log_dist']=np.log1p(z.distance)
    z.to_csv('h4_guild_retention_panel.csv',index=False)
    out=[];support=[];baseline=[]
    for (mode,g),u in z.groupby(['mode','comparison']):
        cols=['Bombus_source',g+'_source','Bombus_island',g+'_island','Bombus_effort',g+'_effort']
        for cut in [30,10]:
            for reg,regions in [('global',list(z.region.unique())),('north',['northern_midlatitude']),('tropical',['tropical'])]:
                v=u[u.region.isin(regions)].dropna(subset=cols+['block','log_area','log_dist','climate_pc1','climate_pc2','climate_pc3','climate_pc4'])
                v=v[(v.Bombus_effort>=cut)&(v[g+'_effort']>=cut)].copy()
                for name in ['Bombus',g]:
                    baseline.append(dict(mode=mode,comparison=g,region=reg,cut=cut,guild=name,n=len(v),source_occ=int((v[name+'_source_observed']>0).sum()),island_occ=int((v[name+'_island_observed']>0).sum()),source_mean=v[name+'_source'].mean(),island_mean=v[name+'_island'].mean(),mean_gain=v[name+'_gain'].mean()))
                for typ in ['net_all','retention_common','retention_Bombus','retention_alternative']:
                    w=v.copy()
                    if typ=='retention_common':w=w[(w.Bombus_source>=1)&(w[g+'_source']>=1)]
                    if typ=='retention_Bombus':w=w[w.Bombus_source>=1]
                    if typ=='retention_alternative':w=w[w[g+'_source']>=1]
                    support.append(dict(mode=mode,comparison=g,region=reg,cut=cut,test=typ,n=len(w),blocks=w.block.nunique()))
                    if len(w)<25:continue
                    if typ=='net_all':
                        B=np.log2(1+w.Bombus_source)-np.log2(1+w.Bombus_island);A=np.log2(1+w[g+'_source'])-np.log2(1+w[g+'_island'])
                    elif typ=='retention_common':
                        B=1-w.Bombus_shared/w.Bombus_source;A=1-w[g+'_shared']/w[g+'_source']
                    elif typ=='retention_Bombus':
                        B=1-w.Bombus_shared/w.Bombus_source;A=None
                    else:
                        B=1-w[g+'_shared']/w[g+'_source'];A=None
                    W=cov(w,['Bombus_source',g+'_source','Bombus_effort',g+'_effort'])
                    if A is not None:Y=np.column_stack([B,A,B-A]);labels=['Bombus',g,'Bombus_minus_'+g]
                    else:Y=B.to_numpy()[:,None];labels=['Bombus' if typ=='retention_Bombus' else g]
                    out+=model(w,Y,scale(w[['log_dist']]),W,labels,['isolation'],f'{mode}_{g}_{reg}_{cut}_{typ}')
    pd.DataFrame(baseline).to_csv('h4_guild_retention_baseline.csv',index=False)
    pd.DataFrame(support).to_csv('h4_guild_retention_support.csv',index=False)
    df=pd.DataFrame(out,columns=['tag','endpoint','term','n','blocks','beta','se','lo','hi','p'])
    df.to_csv('h4_guild_retention_results.csv',index=False)
    print('Primary support (>=30 observations):\n',pd.DataFrame(support).query('cut==30 and mode=="pair_effort"').to_string(index=False))
    print('Primary results:\n',df[df.tag.str.contains('pair_effort')&df.tag.str.contains('_30_')].to_string(index=False))
    print('API failures',sum(not r['ok'] for r in results),'/',len(results),flush=True)
    assert sum(not r['ok'] for r in results)<=len(results)*.2,'Too many incomplete queries'
if __name__=='__main__':main()
