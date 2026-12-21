import math,csv
def read(file):
    with open(file+'.csv') as f:return list(csv.DictReader(f))
s=read('reach504_support')
assert len(s)==3
for k,v in [('target',504),('size',67),('tree',456),('imputed',501),('added_length',3)]:
    assert sum(int(r[k]) for r in s)==v
cv=read('reach504_cv')
for h in ['species','genus']:
    assert sum(int(r['n']) for r in cv if r['holdout']==h)==52
rows=read('fd504_results')
assert len(rows)==24
for r in rows:
    assert r['n']=='50' and r['blocks']=='14' and r['draws']=='500'
    assert abs(float(r['main_fd'])-float(r['island_fd'])-float(r['loss']))<1e-6
    assert abs(float(r['raw'])-float(r['expected'])-float(r['excess']))<1e-6
    assert float(r['lo'])<float(r['excess'])<float(r['hi'])
    assert 0<=int(r['positive95'])<=int(r['positive_islands'])<=50
    for k in ['mix_p','plant_p','positive_slopes']:assert 0<=float(r[k])<=1
print('504 targets, 52 held-out species and 24 panel fits verified')
