"""Independent CI reconstruction from draw-level cross-products and null slopes."""
import csv,os,sys
import numpy as np
from upper_pool import pool
with open('upper_results.csv') as stream:rows=list(csv.DictReader(stream))
assert len(rows)==64
for r in rows:
    assert r['n']=='50' and r['blocks']=='14'
    assert int(r['usable'])+int(r['skipped'])==500
    for k in ('p_t','p_r','p_joint','perm_t','perm_r','absent_fraction','no_replacement'):
        assert 0<=float(r[k])<=1
    assert float(r['lo_t'])<=float(r['tail'])<=float(r['hi_t'])
    assert float(r['lo_r'])<=float(r['redundant'])<=float(r['hi_r'])
summary=['## Northern 50 islands, 500 km mainland window','',
         '|Upper tail|Tail effect|P|Backup effect|P|Joint P|Plant P (tail / backup)|',
         '|---|---:|---:|---:|---:|---:|---:|']
for pct in [5,10]:
    r,=[r for r in rows if (r['scope'],r['depth'],r['endpoint'],r['mode'],r['km'],r['pct'])==('direct','20','binary','primary','500',str(pct))]
    x=np.loadtxt('upper_sums%d.csv'%pct,delimiter=',',skiprows=1)
    null=np.loadtxt('upper_null%d.csv'%pct,delimiter=',',skiprows=1)
    assert x.shape==(500,8) and null.shape==(9999,2)
    assert np.all(x[:,0]*x[:,2]>x[:,1]**2)
    res=pool(x)
    pv=(1+(np.abs(null)>=np.abs(res[[0,4]])).sum(axis=0))/10000
    np.testing.assert_allclose(np.r_[res,pv],[float(r[k]) for k in 'tail lo_t hi_t p_t redundant lo_r hi_r p_r p_joint perm_t perm_r'.split()],atol=1e-7)
    a,b,c,d,e,f,g,h,i=res
    summary.append(f'|{pct}%|{a:.3f} [{b:.3f}, {c:.3f}]|{d:.4f}|{e:.3f} [{f:.3f}, {g:.3f}]|{h:.4f}|{i:.4f}|{pv[0]:.4f} / {pv[1]:.4f}|')
summary.extend(['','Tail effect per whole fraction missing. Backup effect per lost species beyond the first at 20 mm. Intervals include imputation and sampling variation.','Reconstructed from 500 aggregate draws and 9,999 plant-null slopes per model.'])
print('\n'.join(summary))
if 'GITHUB_STEP_SUMMARY' in os.environ:
    with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as stream:print('\n'.join(summary),file=stream)
from scipy.stats import t
with open('upper_zero.csv') as stream:zeros=list(csv.DictReader(stream))
assert len(zeros)==8
for r in zeros:
    assert int(r['draws_at_least_five'])<=500
    p=2*t.sf(abs(float(r['slope_per_tenth'])/float(r['se'])),13)
    np.testing.assert_allclose(p,float(r['mix_p']),atol=1e-7)
    if r['event']=='reach':
        m,=[s for s in rows if (s['scope'],s['depth'],s['endpoint'],s['mode'],s['km'],s['pct'])==('direct','20','binary','primary',r['km'],r['pct'])]
        assert m['no_replacement']==r['probability']
print('Eight complete-loss diagnostics verified')
