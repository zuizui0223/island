import csv
with open('long_results.csv') as f:r=list(csv.DictReader(f))
assert len(r)==65
for a in r:
 assert abs(float(a['observed'])-float(a['expected'])-float(a['excess']))<1e-5
 assert 5<=int(a['missing'])<=int(a['islands'])-5
 assert 0<float(a['perm_p'])<=1 and 0<=float(a['spatial_p'])<=1
 assert int(a['variable_clades'])>0
assert len({(x['scope'],x['depth'],x['endpoint'],x['panel']) for x in r})==len(r)
print(len(r),'summary rows checked')
