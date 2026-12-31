import csv,math
def read(key):
 with open('supply_'+key+'.csv') as f:return list(csv.DictReader(f))
s=read('support')
r=read('results')
assert len(r)==200 and len(s)==4
assert len({tuple(list(x.values())[:6]) for x in r})==len(r)
for x in r:
 a=next(v for v in s if v['km']==x['km'] and v['roster']==x['roster'])
 assert a['islands']==x['islands']==a['unique_islands'] and a['blocks']==x['blocks']
 assert int(x['islands'])>=50 and int(x['blocks'])>=10 and int(a['min_long'])>=5
 assert abs(float(x['excess'])-float(x['observed'])+float(x['expected']))<1e-6
 assert float(x['lo'])<=float(x['excess'])<=float(x['hi'])
 for j in ('block_p','perm_p','student_p','anchor_p','combined_p','raw_block_p'):assert 0<=float(x[j])<=1
 assert float(x['sd'])>0 and float(x['vif'])>=.99999
print('Verified',len(s),'panels and',len(r),'estimates')
