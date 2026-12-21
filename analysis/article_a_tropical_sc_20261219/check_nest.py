"""CI checks for paired island containment summaries."""
import csv
import math
def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))
def index(rows,*names):
    d={tuple(r[k] for k in names):r for r in rows}
    assert len(d)==len(rows)
    return d
def close(x,y):
    assert math.isclose(float(x),float(y),abs_tol=1e-7),(x,y)
R=index(read('nest_results.csv'),'km','panel','subset')
D=index(read('nest_draws.csv'),'km','panel')
A=index(read('nest_masks.csv'),'km','panel','mask','strata','mode')
assert (len(R),len(D),len(A))==(42,6,48)
for k,d in D.items():
    r=R[k+('all',)]
    assert r['n']==d['n'] and r['blocks']==d['blocks']
    for col in ['incidences','shared','island_only','repeated','repeated_only']:
        for partition in [('known','unknown'),('apidae','fly','moth')]:
            close(r[col],sum(int(R[k+(a,)][col]) for a in partition))
    close(d['difference'],float(d['nestedness'])-float(d['turnover']))
    assert float(d['block_lo'])<=float(d['difference'])<=float(d['block_hi'])
    for name in ['known','long']:
        t=R[k+(name,)]
        for strata in ['family','frequency']:
            v=A[k+(name,strata,'raw')]
            close(v['observed_only'],int(t['island_only'])/int(t['incidences']))
            assert int(v['movable'])<=int(v['selected'])<=int(v['species'])
for row in read('turn_support.csv'):
    k=row['km'],row['roster']
    assert R[k+('all',)]['n']==row['islands']
    assert R[k+('long',)]['shared']==row['shared_incidences']
    assert R[k+('long',)]['island_only']=='0'
for r in R.values():
    close(int(r['shared'])+int(r['island_only']),r['incidences'])
    close(float(r['null_contained'])-float(r['matched_contained']),r['delta'])
    assert 0<=int(r['nested'])<=int(r['n'])
print('6 paired panels, 42 summaries and 48 label tests verified')
