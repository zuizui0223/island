import csv,hashlib,pathlib
assert hashlib.sha256(pathlib.Path('feeding_proboscis_cc0.csv').read_bytes()).hexdigest()=='dff03d9008204d4239f62bb31388bc54b2fc51a6a91ed08bc43f83a7d5c26af1'
def read(name):
 with open('moth_'+name+'.csv') as f:return list(csv.reader(f))[1:]
s=read('support')
r=read('results')
assert len(s)==165 and len(r)>0
assert len({tuple(x[:6]) for x in s})==len(s)
for x in r:
 assert x[:10] in s
 assert int(x[6])>=50 and int(x[8])>=10
 if x[5]=='noLong':assert 5<=int(x[7])<=int(x[6])-5
 assert abs(float(x[10])-float(x[11])-float(x[12]))<1e-5
 assert 0<=float(x[14])<=1 and 0<float(x[15])<=1
print(len(s),'support rows,',len(r),'models')
