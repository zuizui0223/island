import csv,math
def rows(name):
 with open('reach_'+name+'.csv') as f:return list(csv.DictReader(f))
g=rows('groups')
assert sum(int(x['n']) for x in g)==153
assert sum(int(x['n']) for x in g if x['mean_mouth'])==125
r=rows('results')
assert len(r)==126
for x in r:
 assert float(x['lo'])<=float(x['beta'])<=float(x['hi']) and 0<=float(x['p'])<=1
def b(panel,predictor):
 return float(next(x['beta'] for x in r if x['panel']==panel and x['predictor']==predictor and x['outcome']=='log'))
assert abs(b('LTF','tube')-b('SPI','tube')-b('full_09','LTF_minus_SPI'))<1e-7
s=rows('seed')
for x in s:
 assert abs(math.log(float(x['Bagout_X_SPFL'])/float(x['Natural_X_SPFL']))-float(x['PL_Effect_Size']))<1e-6
delta=float(s[0]['PL_Effect_Size'])-float(s[1]['PL_Effect_Size'])
se=math.sqrt(sum(float(x['var']) for x in s))
print('Seed contrast, bounds and P',delta,delta-1.96*se,delta+1.96*se,math.erfc(abs(delta/se)/math.sqrt(2)))
