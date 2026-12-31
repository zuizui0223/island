"""Check published aggregates, including the reparameterized paired slopes."""
import csv
import math
from collections import defaultdict

def key(row):
    return tuple(row[k] for k in ('scope','depth','endpoint','km','roster'))

def near(a,b):
    assert math.isclose(float(a),float(b),abs_tol=1e-7), (a,b)

with open('bend_results.csv') as f:
    bends={key(r):r for r in csv.DictReader(f)}
groups=defaultdict(dict)
with open('turn_results.csv') as f:
    for r in csv.DictReader(f):
        k=key(r)
        assert r['term'] not in groups[k]
        groups[k][r['term']]=r
        assert all(r[t]==bends[k][t] for t in ('islands','plants','blocks'))
        near(float(r['raw'])-float(r['expected']),r['excess'])
        assert all(0<float(r[t])<=1 for t in r if t.endswith('_p'))
        assert float(r['block_lo'])<float(r['excess'])<float(r['block_hi'])
assert set(groups)==set(bends) and len(groups)==20
for k,d in groups.items():
    assert len(d)==11
    assert float(d['turn']['mean'])+1e-8>=float(d['within_family']['mean'])>=-1e-8
    for t in ['raw','expected','excess']:
        near(d['bend_before'][t],bends[k][t+'_bend'])
        near(d['bend_after'][t],2*float(d['absolute'][t]))
        near(d['bend_after'][t],float(d['loss_side'][t])+float(d['gain_side'][t]))
        near(2*float(d['net'][t]),float(d['loss_side'][t])-float(d['gain_side'][t]))
    for t in ['combined_p','wild_p','mix_perm_p']:
        near(d['bend_before'][t],bends[k][t])
        near(d['bend_after'][t],d['absolute'][t])
print('Verified 20 panels, 220 estimates and v20 reference tests')
with open('turn_support.csv') as f:
    support=list(csv.DictReader(f))
assert len(support)==4
for r in support:
    k=('direct','20','binary',r['km'],r['roster'])
    assert r['island_only']==r['raw_replacements']=='0'
    assert r['matched_gain_islands']==bends[k]['gains']
    assert r['matched_replacement_islands']==groups[k]['turn']['positive']
    assert r['raw_loss_islands']==groups[k]['raw_loss']['positive']
    near(float(r['mean_raw_loss'])*int(r['islands']),int(r['mainland_incidences'])-int(r['shared_incidences']))
print('Raw lists nested throughout all four panels')
