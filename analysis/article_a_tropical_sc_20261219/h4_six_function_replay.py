import json,numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
r=json.loads(Path('h4_six_function_aggregate.json').read_text());co=[];di=[];fi=[]
for tag,d in r.items():
    n=d['n'];df=d['blocks']-1;crit=t.ppf(.975,df);b=[];v=[];hh=[]
    for j,m in enumerate(d['models']):
        A=np.array(m['A']);B=np.array(m['B']);H=np.linalg.inv(A);bh=H@B;V=H@np.array(m['V'])@H.T;b.append(bh);v.append(V);hh.append(H)
        for k,name in enumerate(m['names']):
            se=np.sqrt(max(V[k,k],0));coef=bh[k]
            co.append(dict(tag=tag,model=j,term=name,n=n,north=d['north'],tropical=d['tropical'],blocks=d['blocks'],beta=coef,se=se,lo=coef-crit*se,hi=coef+crit*se,p=2*t.sf(abs(coef)/se,df) if se else np.nan))
        sse=d['YTY']-B@bh;sst=d['YTY']-B[0]**2/n
        fi.append(dict(tag=tag,model=j,n=n,r2=1-sse/sst,adjusted_r2=1-(sse/(n-len(B)))/(sst/(n-1)),cv_n=m['cv_n'],cv_rmse=np.sqrt(m['cv_sse']/m['cv_n']) if m['cv_n'] else np.nan))
    for c in d['cross']:
        i,j=c['a'],c['b'];C=hh[i]@np.array(c['C'])@hh[j].T;k=3
        change=b[j][k]-b[i][k];se=np.sqrt(max(0,v[i][k,k]+v[j][k,k]-2*C[k,k]))
        di.append(dict(tag=tag,from_model=i,to_model=j,n=n,base=b[i][k],adjusted=b[j][k],change=change,se=se,lo=change-crit*se,hi=change+crit*se,p=2*t.sf(abs(change)/se,df) if se else np.nan))
for name,rows in [('results',co),('changes',di),('fit',fi)]:
    pd.DataFrame(rows).to_csv('h4_six_function_'+name+'.csv',index=False)
if co:
    x=pd.DataFrame(co);print(x[x.tag.str.contains('native_pool_all_six_30')&x.term.isin(['isolation_x_tropical','old','extra','six'])].to_string(index=False))
    print(pd.DataFrame(di).query('from_model==1 and to_model==2').to_string(index=False))
else:print('No models eligible; inspect support')
