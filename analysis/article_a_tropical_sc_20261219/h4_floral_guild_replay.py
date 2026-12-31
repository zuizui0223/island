"""Refit coefficients and cross-model attenuation from anonymous aggregate sufficient statistics."""
import json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t,f
a=json.loads(Path('h4_floral_guild_aggregate.json').read_text())
coef=[];delta=[];fit=[]
for tag,r in a['runs'].items():
    n=r['n'];df=r['blocks']-1;crit=t.ppf(.975,df);labels=a['labels'];beta=[];cov=[];inv=[]
    for i,m in enumerate(r['models']):
        A=np.array(m['A']);B=np.array(m['B']);H=np.linalg.inv(A);b=H@B
        V=np.array([H@np.array(v)@H.T for v in m['V']]);beta.append(b);cov.append(V);inv.append(H)
        names=m['names'];ss=np.diag(np.array(r['YTY'])-B.T@b);total=np.diag(np.array(r['YTY']))-B[0]**2/n
        for j,l in enumerate(labels):
            for k,term in enumerate(names):
                se=np.sqrt(max(0,V[j,k,k]));v=b[k,j]
                coef.append(dict(tag=tag,model=i,trait=l,term=term,n=n,beta=v,se=se,lo=v-crit*se,hi=v+crit*se,p=2*t.sf(abs(v)/se,df) if se else np.nan))
            # Joint added block over preceding model, same island roster
            p=np.nan
            if i:
                k0=len(r['models'][i-1]['names']);v=b[k0:,j];C=V[j,k0:,k0:];q=len(v)
                if np.linalg.matrix_rank(C)==q:p=f.sf(float(v@np.linalg.solve(C,v))/q,q,df)
            fit.append(dict(tag=tag,model=i,trait=l,n=n,blocks=r['blocks'],north=r['north'],tropical=r['tropical'],r2=1-ss[j]/total[j],adjr2=1-(ss[j]/(n-len(names)))/(total[j]/(n-1)),joint_p=p,cv_rmse=np.sqrt(m['cv_sse'][j]/m['cv_n']) if m['cv_n'] else np.nan,cv_n=m['cv_n']))
    for cross in r['cross']:
        i,j=cross['a'],cross['b']
        for q,l in enumerate(labels):
            k=3 # regional isolation slope contrast T-N
            C=inv[i]@np.array(cross['C'][q])@inv[j].T
            d=beta[j][k,q]-beta[i][k,q]
            se=np.sqrt(max(0,cov[i][q,k,k]+cov[j][q,k,k]-2*C[k,k]))
            base=beta[i][k,q];end=beta[j][k,q]
            delta.append(dict(tag=tag,trait=l,from_model=i,to_model=j,n=n,base=base,adjusted=end,change=d,se=se,lo=d-crit*se,hi=d+crit*se,p=2*t.sf(abs(d)/se,df) if se else np.nan,abs_attenuation=1-abs(end)/abs(base) if abs(base)>1e-8 else np.nan))
for name,rows in [('coefficients',coef),('changes',delta),('fit',fit)]:
    pd.DataFrame(rows).to_csv('h4_floral_guild_'+name+'.csv',index=False)
primary='clade20_native0_effort30_plant3'
print('PRIMARY MODEL FIT\n',pd.DataFrame(fit).query('tag==@primary').to_string(index=False))
print('PRIMARY REGIONAL SLOPE CONTRAST\n',pd.DataFrame(coef).query('tag==@primary and term=="isolation_x_tropical"').to_string(index=False))
print('PRIMARY PAIRED CHANGES\n',pd.DataFrame(delta).query('tag==@primary and from_model==0').to_string(index=False))
