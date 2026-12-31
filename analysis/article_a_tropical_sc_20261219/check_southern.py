"""Check released summary tables against the prior southern estimates."""
import csv
def load(name):
    with open(name+'.csv',newline='') as f:
        return list(csv.DictReader(f))
def near(a,b):
    assert abs(float(a)-float(b))<1e-5,(a,b)
def key(r):
    return (r['scope'],r['panel'],r['term'])
rows={key(r):r for r in load('southern')}
for r in rows.values():
    near(float(r['observed'])-float(r['expected']),r['excess'])
    assert 0<float(r['perm_p'])<=1 and int(r['blocks'])<=int(r['islands'])
for r in load('support'):
    s=r['scope']
    assert int(r['queries'])==int(r['islands'])==int(r['positive'])+int(r['zero'])
    assert int(r['positive'])>=int(r['min5'])>=int(r['min10'])
    for panel,count in [('base','islands'),('recorded','positive'),('no_records_base','zero'),('min5_rare','min5')]:
        assert rows[s,panel,'D']['islands']==r[count]
    old=next(a for a in load('regions') if (a['scope'],a['region'],a['target'],a['origin'],a['minimum'],a['depth'])==(s,'S','SC','noIntro','1','20'))
    for field in ('excess','perm_p','observed','expected'):
        near(rows[s,'base','D'][field],old['obs' if field=='observed' else field])
for r in load('tails'):
    near((1+int(r['tail']))/(1+int(r['draws'])),rows[key(r)]['perm_p'])
    assert float(r['median_abs'])<=float(r['q95_abs'])<=float(r['q975_abs'])
for r in load('bounds')+load('sensitivity'):
    assert float(r['lower'])<=float(r['upper'])
print(len(rows),'southern estimates checked')
# Reconstruct richness after subsampling using a product of conditional probabilities.
import json, math, statistics
with open('gbif_spectra.json') as f:
    spectra=json.load(f)
receipt=load('gbif_summary')[0]
assert len(spectra)==int(receipt['islands'])==188
assert sum(map(sum,spectra))==int(receipt['identified'])
assert spectra.count([])==int(receipt['no_species'])
for n in (5,10):
    richness=[]
    for counts in spectra:
        size=sum(counts)
        if size>=n:
            richness.append(sum(1-math.prod(max(size-x-k,0)/(size-k) for k in range(n)) for x in counts))
    near(statistics.mean(richness),receipt['mean_es'+str(n)])
    assert len(richness)==int(load('support')[0]['min'+str(n)])
    print(n,len(richness),statistics.mean(richness))
