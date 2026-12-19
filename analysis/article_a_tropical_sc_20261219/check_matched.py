"""Public replay of three paired permutation tests and maxT correction."""
import csv,json,math,collections
from pathlib import Path
def read(f):
    with open(f+'.csv') as s:return list(csv.DictReader(s))
def close(x,y,tol=1e-6):
    assert abs(float(x)-float(y))<tol,(x,y)
table=collections.defaultdict(dict)
for r in read('matched'):
    key=tuple(r[k] for k in ['scope','definition','depth','panel'])
    table[key][r['outcome']]=r
    close(float(r['observed'])-float(r['expected']),r['excess'])
    if not int(r['variable_strata']):assert not r['perm_p']
for k,d in table.items():
    assert len(d)==8
    assert len({(r['islands'],r['blocks'],r['species']) for r in d.values()})==1
    for pair in ['T-A','R-A','RT-A','R-T']:
        a,b=pair.split('-')
        for field in ['observed','expected','excess']:
            close(float(d[a][field])-float(d[b][field]),d[pair][field])
print(len(table),'panels with common samples verified')
d=table['all','binary','20','ten']
values=json.loads(Path('paired_null.json').read_text())
B=sum(t[-1] for t in values)
assert B==9999 and all(len(t)==4 and t[-1]>0 for t in values)
names=['R-A','T-A','RT-A']
sd=[]
for j,k in enumerate(names):
    mean=sum(t[j]*t[-1] for t in values)/B
    s=math.sqrt(sum((t[j]-mean)**2*t[-1] for t in values)/B)
    sd.append(s)
    close(s,d[k]['null_sd'])
for j,k in enumerate(names):
    x=abs(float(d[k]['excess']))
    p=(1+sum(t[-1] for t in values if abs(t[j])>=x-1e-8))/(B+1)
    adj=(1+sum(t[-1] for t in values if max(abs(t[i])/sd[i] for i in range(3))>=x/sd[j]-1e-8))/(B+1)
    print(k,d[k]['excess'],p,adj)
    close(p,d[k]['perm_p'])
    close(adj,d[k]['maxT_p'])
