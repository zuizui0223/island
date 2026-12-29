"""B v149: nonfocal guild-composition proxy and geographic influence check.
No inferred pollinator interactions. Same species in all focal outcomes.
"""
import argparse,json,pathlib,io,zipfile
import numpy as np,pandas as pd
import joint_traits as j
b=j.b
def background(status,T,q,threshold=10):
    # Native plant roster, irrespective of known endemic label.
    # The focal genus is entirely excluded from the pool, not merely focal cases.
    d=status[status.origin_status.eq('native')][['island_id','genus','species']].copy()
    t=T.pollination_guild
    d=d.merge(t,left_on='species',right_index=True,how='left',validate='many_to_one')
    d['guild']=d.pollination_guild.map(lambda x:x[0] if isinstance(x,tuple) and len(x)==1 else None)
    total=d.groupby('island_id').size();genus=d.groupby(['island_id','genus']).size()
    dd=d.dropna(subset=['guild'])
    a=dd.groupby(['island_id','guild']).size().unstack(fill_value=0)
    f=dd.groupby(['island_id','genus','guild']).size().unstack(fill_value=0).reindex(columns=a.columns,fill_value=0)
    ix=pd.MultiIndex.from_frame(q[['island_id','genus']]);ii=q.island_id
    pop=a.reindex(ii).fillna(0).to_numpy()-f.reindex(ix).fillna(0).to_numpy()
    assert (pop>=0).all()
    n=pop.sum(1);N=ii.map(total).to_numpy()-genus.reindex(ix).fillna(0).to_numpy()
    assert (N>=n).all()
    v=np.divide(pop,n[:,None],out=np.zeros_like(pop,dtype=float),where=n[:,None]>0)
    logv=np.zeros_like(v);np.log(v,out=logv,where=v>0)
    H=-(v*logv).sum(1)
    out=q.copy();out['guild_entropy_other']=H;out['guild_coverage_other']=np.divide(n,N,out=np.full(len(n),np.nan),where=N>0);out['log_native_other']=np.log1p(N)
    return out[(n>=threshold)&out.guild_coverage_other.ge(.1)]
def fit_support(d,ys,xs):
    m=b.fit(d,ys,xs)
    t=d.dropna(subset=ys+xs+['group','genus','block'])
    t=t[t.genus.isin(t.genus.value_counts()[lambda q:q>=2].index)]
    assert m['n']==len(t)
    m['matched_island_species_rows']=int(t.n_species.sum());m['matched_endemic_rows']=int(t.endemic_n_matched.sum())
    m['models']=[x for x in m.get('models',[]) if x['predictor'] in b.FOCAL]
    return m
def main(a):
    s,known,c,T,g,data=j.load(a)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        r=json.loads(z.read('receipt.json'));meta=next(p for p in r['panels'] if p['name']=='climate' and p['unc']==500)
        cent=pd.read_csv(z.open(meta['member']),low_memory=False).merge(known[['island_id','species','genus','is_endemic']],on=['island_id','species'],validate='one_to_one')
    result={'scope':'Same matched species, observed climate and reproductive trait distances. Nonfocal guild entropy of documented native plants (within island, excluding entire focal genus) is a community composition proxy, not realized pollinator network. Geographic influence check omits each of six predeclared 60-degree longitude sectors, no sector selection by outcomes.','source_run':52517767112,'panels':[]}
    for mode in ['reported','strict']:
        base=cent.merge(T[mode],left_on='species',right_index=True,how='left',validate='many_to_one')
        for axis,fields in [('coordinate_only',()),('pollination',j.AXES['pollination']),('color',j.AXES['color']),('floral',j.AXES['floral'])]:
            if mode=='strict' and axis!='pollination':continue
            q,_=j.build(base,meta['env'],c,fields,3)
            q=q.merge(g,on='island_id',validate='many_to_one')
            controls=b.PC+['abs_lat','effort','status_coverage','coordinate_coverage','log_pool','mean_log_cells']+(['trait_coverage'] if fields else [])
            ys=['endemic','raw']+(['functional'] if fields else [])
            ye=['endemic','excess']+(['functional'] if fields else [])
            b.FOCAL=j.GEOG
            p={'mode':mode,'axis':axis,'exact_primary':{k:fit_support(q,y,j.GEOG+controls) for k,y in [('raw',ys),('excess',ye)]},'leave_longitude_sector_out':[]}
            # Only broad sector identifiers, no geography or species rows.
            sec=np.floor(((q.island_longitude+180)%360)/60).astype(int)
            if mode=='reported' and axis in ['coordinate_only','pollination']:
                for i in range(6):
                    t=q[sec.ne(i)]
                    p['leave_longitude_sector_out'].append({'sector':i,'removed_rows':int(sec.eq(i).sum()),'raw':fit_support(t,ys,j.GEOG+controls),'excess':fit_support(t,ye,j.GEOG+controls)})
            z=background(s,T[mode],q)
            b.FOCAL=j.GEOG+['guild_entropy_other']
            xs=j.GEOG+controls+['guild_entropy_other','guild_coverage_other','log_native_other']
            p['background_guild_fit']={}
            for name,zz in [('global',z),('remote_300km',z[z.distance_to_continent_km.ge(300)])]:
                p['background_guild_fit'][name]={k:fit_support(zz,y,xs) for k,y in [('raw',ys),('excess',ye)]}
            result['panels'].append(p)
            print('BIOTIC',mode,axis,p['exact_primary']['raw']['n'],p['background_guild_fit']['global']['raw']['n'],flush=True)
    pathlib.Path(a.output).write_text(json.dumps(result,separators=(',',':'),allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))))
def selftest():
    s=pd.DataFrame({'island_id':['i']*4,'genus':['X','X','Y','Z'],'species':['X a','X b','Y a','Z a'],'origin_status':['native']*4})
    T=pd.DataFrame({'pollination_guild':[('mixed',),('mixed',),('bees',),('birds',)]},index=s.species)
    q=pd.DataFrame({'island_id':['i'],'genus':['X']})
    z=background(s,T,q,threshold=2)
    assert len(z)==1 and np.isclose(z.guild_entropy_other.iloc[0],np.log(2)) and z.guild_coverage_other.iloc[0]==1.
    print('PASS nonfocal genus exclusion and guild entropy')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--selftest',action='store_true')
    for k in ['status','traits','geo','raster','effort','key','sealed','output']:p.add_argument('--'+k)
    a=p.parse_args()
    if a.selftest:selftest()
    else:main(a)
