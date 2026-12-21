"""Recalculate all model estimates from anonymous FWL moments on Actions."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
p=argparse.ArgumentParser();p.add_argument('--src',required=True);p.add_argument('--out',required=True);a=p.parse_args()
root=Path(a.src);out=Path(a.out);out.mkdir(exist_ok=True)
j=json.loads((root/'moments.json').read_text());sup=pd.read_csv(root/'support.csv')
rows=[];summary=[]
for key,z in j.items():
    df=z['blocks']-1;crit=t.ppf(.975,df);b0=None;v0=None;cvn=sum(z['cv_n']);rm=[];changes=[]
    for i,m in enumerate(z['models']):
        A=np.asarray(m['A']);B=np.asarray(m['B']);V=np.asarray(m['V']);Q=np.linalg.inv(A);beta=Q@B;cov=Q@V@Q;se=np.sqrt(np.maximum(np.diag(cov),0))
        for name,b,s in zip(m['names'],beta,se):
            rows.append(dict(key=key,model=i,term=name,n=z['n'],tropical=z['tropical'],blocks=z['blocks'],beta=b,low=b-crit*s,high=b+crit*s,p=2*t.sf(abs(b/s),df) if s else np.nan))
        rm.append(np.sqrt(sum(m['cv_sse'])/cvn))
        if i==0:b0=beta[0];v0=cov[0,0]
        else:
            delta=beta[0]-b0;sd=np.sqrt(max(0,cov[0,0]+v0-2*z['cross'][i-1]));changes.append([delta,delta-crit*sd,delta+crit*sd,2*t.sf(abs(delta/sd),df) if sd else np.nan])
    s=[r for r in rows if r['key']==key and r['model']==2 and r['term']=='rescue_diff'][0]
    summary.append(dict(key=key,n=z['n'],tropical=z['tropical'],blocks=z['blocks'],rescue_beta=s['beta'],rescue_low=s['low'],rescue_high=s['high'],rescue_p=s['p'],regional_base=b0,regional_net=b0+changes[2][0],regional_change=changes[2][0],regional_change_low=changes[2][1],regional_change_high=changes[2][2],regional_change_p=changes[2][3],rmse_base=rm[0],rmse_loss=rm[1],rmse_loss_rescue=rm[2],rmse_net=rm[3],cv_n=cvn,cv_blocks=len(z['cv_n']),net_better_blocks=sum(x<y for x,y in zip(z['models'][3]['cv_sse'],z['models'][0]['cv_sse'])),net_beats_loss_blocks=sum(x<y for x,y in zip(z['models'][3]['cv_sse'],z['models'][1]['cv_sse']))))
s=pd.DataFrame(summary);s.to_csv(out/'summary.csv',index=False);pd.DataFrame(rows).to_csv(out/'coefficients.csv',index=False)
if s.empty:raise SystemExit('No estimable panels')
assert set(s.key)<=set(sup.key)
print(s.to_string(index=False,float_format=lambda x:f'{x:.4f}'));print('panels',len(s),'net vs base CV improved',int((s.rmse_net<s.rmse_base).sum()),'net vs loss improved',int((s.rmse_net<s.rmse_loss).sum()),'rescue nominal p<.05',int((s.rescue_p<.05).sum()))
