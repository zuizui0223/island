import csv
def read(name):
 with open('dependence_'+name+'.csv') as f:return list(csv.DictReader(f))
s=read('support');r=read('results')
def key(a):return tuple(list(a.values())[:7])
assert len(s)==21 and len(set(map(key,s)))==len(s)
assert len(set(map(key,r)))==len(r)>0
for a in r:
 v=next(v for v in s if key(v)==key(a))
 assert int(v['islands'])==56 and int(v['linked_shallow'])<=int(v['linked'])<=int(v['plants'])
 assert abs(float(a['observed'])-float(a['expected'])-float(a['excess']))<1e-5
 for name in ['wild_p','student_p','perm_p','spatial_p']:assert 0<=float(a[name])<=1
 assert float(a['lo'])<=float(a['excess'])<=float(a['hi'])
assert key(s[0])==key(r[0])
print(len(s),'support checks and',len(r),'full-roster results')
