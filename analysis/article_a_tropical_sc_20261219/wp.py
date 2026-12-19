import hashlib
import bz2,re,numpy as np
from pathlib import Path
def tree(name):
 if name=='WP':
    raw=Path('trees/data/GBOTB.extended.WP.rda').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='7fc97970fcd9e69f6506b0c860b1296f4a797635193a8ce4bcb052a83fd1f965'
    b=bz2.decompress(raw)
    def num(i):return int.from_bytes(b[i:i+4],'big')
    n=num(64);E=np.frombuffer(b,'>i4',n,68).reshape(2,-1)
    pos=68+4*n+39+12
    assert num(pos)==16
    nt=num(pos+4);pos+=8;tips={}
    for i in range(1,nt+1):
        assert num(pos)&255==9
        l=num(pos+4);tips[b[pos+8:pos+8+l].decode()]=i;pos+=8+l
    assert num(pos)==14 and num(pos+4)==n//2 and len(tips)==nt
    leng=np.frombuffer(b,'>f8',n//2,pos+8)
    par={int(j):(int(i),float(x)) for i,j,x in zip(*E,leng)}
 return {k.replace('_',' ').lower():v for k,v in tips.items()},par
def ancestry(t,par):
 a={t:0.};x=0
 while t in par:
    t,l=par[t];x+=l;a[t]=x
 return a
