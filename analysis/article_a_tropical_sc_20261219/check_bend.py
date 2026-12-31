"""Audit aggregate contrasts and reproduce the earlier loss-side slope."""
import csv, math

def read(path):
    with open(path) as stream:
        return list(csv.DictReader(stream))

def key(a):
    return tuple(a[k] for k in ('scope','depth','endpoint','km','roster'))

old={key(a):a for a in read('supply_results.csv') if a['target']=='deficit'}
rows=read('bend_results.csv')
assert len(rows)==len(old)==20 and {key(a) for a in rows}==set(old)
for a in rows:
    prev=old[key(a)]
    v=lambda k: float(a[k])
    near=lambda x,y: math.isclose(x,y,abs_tol=1e-7)
    assert all(a[k]==prev[k] for k in ('islands','blocks','parameters','plants'))
    assert v('gains')+v('losses')+v('ties')==v('islands')
    assert v('gain_blocks')>=2 and v('loss_blocks')>=2
    for side in ['loss','gain','bend']:
        assert near(v('raw_'+side)-v('expected_'+side),v('excess_'+side))
    for label,src in [('raw','observed'),('expected','expected'),('excess','excess')]:
        assert near(v(label+'_loss')-v(label+'_gain'),v(label+'_bend'))
        assert near(v(label+'_loss')*float(prev['sd']),float(prev[src]))
    assert near(v('magnitude_diff'),v('excess_gain')+v('excess_loss'))
    assert all(0<v(k)<=1 for k in a if k.endswith('_p'))
    assert v('block_lo')<v('excess_bend')<v('block_hi')
print('20 paired contrasts verified against v19')
