"""Encrypted, derived-only environmental centroids for private status matching."""
import io,json,os,struct,zipfile,pathlib
import numpy as np,pandas as pd
from cryptography.hazmat.primitives import hashes,serialization
from cryptography.hazmat.primitives.asymmetric import padding,rsa
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
MAGIC=b'B148SEAL1'
def oaep():
    return padding.OAEP(mgf=padding.MGF1(hashes.SHA256()),algorithm=hashes.SHA256(),label=MAGIC)
def encrypt(data,pub):
    k=os.urandom(32);nonce=os.urandom(12);wrapped=pub.encrypt(k,oaep())
    return MAGIC+struct.pack('>H',len(wrapped))+wrapped+nonce+AESGCM(k).encrypt(nonce,data,MAGIC+wrapped)
def decrypt(data,key):
    if not data.startswith(MAGIC):raise ValueError('wrong sealed envelope')
    n=struct.unpack('>H',data[len(MAGIC):len(MAGIC)+2])[0];start=len(MAGIC)+2
    wrapped=data[start:start+n];nonce=data[start+n:start+n+12]
    return AESGCM(key.decrypt(wrapped,oaep())).decrypt(nonce,data[start+n+12:],MAGIC+wrapped)
def centroid_table(d,env,unc):
    q=d[d.u.le(unc)].dropna(subset=env).copy()
    if q.empty:return pd.DataFrame(),{}
    unique=q[['row','col']+env].drop_duplicates(['row','col'])
    sd=unique[env].std(ddof=0);mu=unique[env].mean()
    if (sd<=1e-12).any():return pd.DataFrame(),{'status':'constant environment'}
    q[env]=(q[env]-mu)/sd
    pool=q.drop_duplicates(['island_id','row','col'])
    p=pool.groupby('island_id')[env].var(ddof=1).sum(axis=1,min_count=len(env)).rename('V')
    M=pool.groupby('island_id').size().rename('M')
    s=q.groupby(['island_id','species'],as_index=False).agg(**{k:(k,'mean') for k in env},n_cells=('row','size'))
    s=s[s.n_cells.ge(3)].merge(pd.concat([p,M],axis=1),left_on='island_id',right_index=True,validate='many_to_one')
    s=s[s.M.ge(3)&s.V.gt(1e-12)]
    assert (s.n_cells<=s.M).all()
    return s,{'global_unique_cells':len(unique),'mean':mu.to_dict(),'sd':sd.to_dict(),'centroids':len(s),'islands':int(s.island_id.nunique())}
def seal_centroids(d,envs,public_path,destination):
    pub=serialization.load_pem_public_key(pathlib.Path(public_path).read_bytes())
    buf=io.BytesIO();receipt={'format':'authenticated derived centroids, no coordinates or GBIF IDs','panels':[]}
    with zipfile.ZipFile(buf,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,env in envs.items():
            for unc in [500,1000]:
                s,r=centroid_table(d,env,unc)
                fname=f'{name}_{unc}.csv'
                if not s.empty:
                    z.writestr(fname,s.to_csv(index=False).encode())
                    receipt['panels'].append(dict(name=name,unc=unc,env=env,member=fname,**r))
        z.writestr('receipt.json',json.dumps(receipt,allow_nan=False))
    pathlib.Path(destination).write_bytes(encrypt(buf.getvalue(),pub))
    print('SEALED_DERIVED_CENTROIDS',[(x['name'],x['unc'],x['centroids'],x['islands']) for x in receipt['panels']],flush=True)
def selftest():
    key=rsa.generate_private_key(public_exponent=65537,key_size=2048)
    orig=b'only synthetic derived measurements'
    envelope=encrypt(orig,key.public_key());assert decrypt(envelope,key)==orig
    try:decrypt(envelope[:-1]+bytes([envelope[-1]^1]),key)
    except Exception:pass
    else:raise AssertionError('tamper accepted')
    d=pd.DataFrame({'island_id':['a']*6,'species':['X a']*3+['X b']*3,'row':range(6),'col':[1]*6,'elevation':range(6),'u':[100]*6})
    s,r=centroid_table(d,['elevation'],500)
    assert set(s)=={'island_id','species','elevation','n_cells','V','M'} and len(s)==2 and s.M.eq(6).all()
    print('PASS authenticated encryption and derived-only schema')
if __name__=='__main__':selftest()
