"""Refit regression estimates from anonymous partial cross-products; no flora rows."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
p=argparse.ArgumentParser();p.add_argument('--src',required=True);p.add_argument('--out',required=True);a=p.parse_args()
root=Path(a.src);out=Path(a.out);out.mkdir(exist_ok=True);j=json.loads((root/'moments.json').read_text());rows=[];summary=[]
for key,z in j.items():
    df=z['blocks']-1;crit=t.ppf(.975,df);cvn=sum(z['cv_n']);base=None;v0=None;s={'key':key,'n':z['n'],'tropical':z['tropical'],'blocks':z['blocks'],'cv_n':cvn}
    for i,m in enumerate(z['models']):
        A=np.asarray(m['A']);B=np.asarray(m['B']);V=np.asarray(m['V']);Q=np.linalg.inv(A);beta=Q@B;cov=Q@V@Q;se=np.sqrt(np.maximum(np.diag(cov),0));label=m['label']
        for name,b,v in zip(m['names'],beta,se):
            rows.append(dict(key=key,model=label,term=name,beta=b,low=b-crit*v,high=b+crit*v,p=2*t.sf(abs(b/v),df) if v else np.nan))
        s[label+'_rmse']=np.sqrt(sum(m['cv_sse'])/cvn);s[label+'_region']=beta[0]
        if i==0:base=beta[0];v0=cov[0,0]
        else:
            delta=beta[0]-base;sd=np.sqrt(max(0,cov[0,0]+v0-2*z['cross'][i-1]));s[label+'_change_p']=2*t.sf(abs(delta/sd),df) if sd else np.nan
        if label=='incremental':s['morph_beta']=beta[-1];s['morph_low']=beta[-1]-crit*se[-1];s['morph_high']=beta[-1]+crit*se[-1];s['morph_p']=2*t.sf(abs(beta[-1]/se[-1]),df) if se[-1] else np.nan
    summary.append(s)
s=pd.DataFrame(summary);s.to_csv(out/'summary.csv',index=False);pd.DataFrame(rows).to_csv(out/'coefficients.csv',index=False)
if not s.empty:
 print(s.to_string(index=False,float_format=lambda x:f'{x:.4f}'));print('panels',len(s),'optimistic better base',int((s.optimistic_rmse<s.base_rmse).sum()),'optimistic better unrestricted',int((s.optimistic_rmse<s.unrestricted_rmse).sum()),'morph p<.05',int((s.morph_p<.05).sum()))
else:print('No eligible fitted panels')
