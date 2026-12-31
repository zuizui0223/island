from select50 import *
a=np.load('private_reach.npz')
rng=np.random.default_rng(17312)
B=500
def diversity(x):
    # average absolute difference of log lengths over unordered distinct pairs
    t=np.sort(x,axis=1)
    n=np.isfinite(t).sum(1)
    assert n.min()>=2
    return 2*np.nansum(t*(2*np.arange(t.shape[1])+1-n[:,None]),1)/(n*(n-1))
def draw(c,m):
    if c.sum()==m:return np.broadcast_to(c>0,(B,len(c)))
    return rng.multivariate_hypergeometric(c,int(m),size=B,method='marginals')>0
out={}
for km,h in v.groupby('km'):
    assert h.id.nunique()==50
    for id0 in ids:
        z0=h[h.id==id0]
        parts=[]
        for f,g0 in z0.groupby('family'):
            m=min(g0.island.sum(),g0.main.sum())
            assert m>0
            ix=pd.Index(a['names_'+f]).get_indexer(g0.species)
            assert ix.min()>=0
            keep=~g0.species.str.split().str[0].isin(['Acherontia','Laothoe','Mimas','Smerinthus','Marumba']).values
            parts.append((a['primary_'+f][:,ix],a['weak_'+f][:,ix],keep,draw(g0.main.values,m),draw(g0.island.values,m),g0.main.values>0,g0.island.values>0,f))
        for mode in ['primary','weak','full_records','all_moths','no_moths']:
            records=[]
            for j in [3,4]:
                data=[]
                for row in parts:
                    if mode=='no_moths' and row[-1]=='moth':continue
                    x=row[int(mode=='weak')]
                    mask=row[j+2 if mode=='full_records' else j]
                    if mode!='all_moths':mask=mask&row[2]
                    data.append(np.where(mask,x,np.nan))
                records.append(np.column_stack(data))
            F,I=records
            L,J=[np.isfinite(d).sum(1) for d in records]
            assert min(L.min(),J.min())>=2
            mat=[L,J,diversity(F),diversity(I)]
            for pct in [5,10]:
                n=np.ceil(L*pct/100).astype(int)
                q=np.sort(np.where(np.isfinite(F),F,-np.inf),axis=1)[np.arange(B),-n]
                tail=F>=q[:,None]
                r=tail.sum(1)
                absent=(tail&np.isnan(I)).sum(1)
                mat.extend([q,absent/r,((I>=q[:,None]).sum(1)==0).astype(float),
                  np.nanquantile(F,1-pct/100,axis=1)-np.nanquantile(I,1-pct/100,axis=1),
                  (r-(I>=q[:,None]).sum(1))/r,r])
            for cut in [10,20,30]:
                for d in [F,I]:mat.append((d>=np.log(cut)).sum(1))
            out.setdefault(mode+str(km),[]).append(mat)
np.savez('private_upper.npz',ids=ids.to_numpy(str),**{k:np.array(y) for k,y in out.items()})
