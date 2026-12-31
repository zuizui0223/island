import csv,math
def read(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
a=read('north56')
d=read('north56_distance')
assert len(a)==50 and len(d)==20
def key(r):return (r['scope'],r['depth'],r['endpoint'])
old={key(r):r for r in read('trio_results') if (r['precision'],r['panel'],r['proxy'])==('known','min2','moth')}
assert len(old)==5
assert len({(key(r),r['model']) for r in a})==50
for r in a:
 assert r['islands']=='56' and r['blocks']=='17' and r['plants']==old[key(r)]['species']
 assert abs(float(r['observed'])-float(r['expected'])-float(r['excess']))<1e-6
 assert abs(float(r['hi'])-float(r['excess'])-2.1199053*float(r['se']))<1e-6
 for col in ('spatial_p','perm_p','student_perm_p','wild_p'):assert 0<=float(r[col])<=1
 if r['model']=='replay':
  for col in ('observed','expected','excess','se','perm_p','spatial_p'):
   assert abs(float(r[col])-float(old[key(r)][col]))<1e-6
 if r['model']=='joint':
  rows=[q for q in d if key(q)==key(r)]
  assert {int(q['km']) for q in rows}=={100,250,500,1000}
  assert all(q['excess']==r['excess'] and 0<float(q['student_perm_p'])<=1 for q in rows)
print('Verified 5 replays, 50 models and 20 spatial bandwidth rows')
