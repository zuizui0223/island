import csv,os
import numpy as np
from scipy.stats import t
rows=[]
for r in csv.DictReader(open('detect_models.csv')):
 a=np.loadtxt('det_'+r['tag']+'.csv',delimiter=',')
 assert a.shape==(500,2) and np.isfinite(a).all() and (a[:,1]>=-1e-12).all()
 b=a[:,0].mean();se=np.sqrt(a[:,1].mean()+1.002*a[:,0].var(ddof=1))
 df=int(r['blocks'])-1
 w=t.ppf(.975,df)*se
 rows.append([r['tag'],b,b-w,b+w,2*t.sf(abs(b/se),df),r['plant_p']])
 assert r['islands']=='276'
assert len(rows)==14
with open('detect_results.csv','w') as f:
 w=csv.writer(f);w.writerow(['tag','effect','lo','hi','p','plant_p']);w.writerows(rows)
for r in rows:
 if r[0] in ['classes_20_depth_reference','numeric_20_depth_reference','classes_20_fixed20']:
    line=f'{r[0]}: {r[1]:+.3f} pp [{r[2]:+.3f}, {r[3]:+.3f}], p={r[4]:.4f}'
    print(line)
    if 'GITHUB_STEP_SUMMARY' in os.environ:
        with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:print('- '+line,file=f)
