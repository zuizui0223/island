import csv,os
import numpy as np
from scipy.stats import t
contrasts=np.array([[1,0,0],[0,1,0],[0,0,1],[1,-1,0],[1,0,-1],[0,1,-1]])
results=[]
for row in csv.DictReader(open('vanish_support.csv')):
 data=np.loadtxt('vz_'+row['tag']+'.csv',delimiter=',',ndmin=2)
 assert len(data)==int(row['draws']) and np.isfinite(data).all()
 b=data[:,:3].mean(0)
 v=np.zeros((3,3));v[np.triu_indices(3)]=data[:,3:].mean(0)
 cov=v+v.T-np.diag(v.diagonal())+(1+1/len(data))*np.cov(data[:,:3].T)
 assert min(np.linalg.eigvalsh(cov))>0
 for c,name,key in zip(contrasts,['zero','one','several','zero-one','zero-several','one-several'],['p0','p1','p2','p01','p02','p12']):
    effect=c@b;se=np.sqrt(c@cov@c);df=int(row['df_blocks'])-1
    width=t.ppf(.975,df)*se
    results.append([row['tag'],name,effect,effect-width,effect+width,2*t.sf(abs(effect/se),df),row[key]])
with open('vanish_results.csv','w') as f:
 w=csv.writer(f);w.writerow(['panel','contrast','effect','lo','hi','p','plant_p']);w.writerows(results)
for r in results:
 if r[0]=='500_20_20_binary':
    line=f'{r[1]}   {r[2]:+.2f} pp [{r[3]:+.2f}, {r[4]:+.2f}], p={r[5]:.4f}'
    print(line)
    if 'GITHUB_STEP_SUMMARY' in os.environ:
        with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:print('- '+line,file=f)
