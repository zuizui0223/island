import json,numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
a=json.loads(Path('h4_functional_substitution_aggregate.json').read_text());rows=[]
for tag,r in a['runs'].items():
 for j,m in enumerate(r['models']):
  A=np.array(m['A']);B=np.array(m['B']);H=np.linalg.inv(A);b=(H@B)[:,0];V=H@np.array(m['V'])@H.T;df=r['blocks']-1
  sse=m['YTY']-float((B.T@H@B)[0,0]);sst=m['YTY']-B[0,0]**2/r['n'];r2=1-sse/sst
  for k,term in enumerate(m['names']):
   se=np.sqrt(max(0,V[k,k]));crit=t.ppf(.975,df)
   rows.append(dict(tag=tag,model=j,term=term,n=r['n'],north=r['north'],tropical=r['tropical'],blocks=r['blocks'],beta=b[k],se=se,lo=b[k]-crit*se,hi=b[k]+crit*se,p=2*t.sf(abs(b[k])/se,df) if se else np.nan,r2=r2))
x=pd.DataFrame(rows);x.to_csv('h4_functional_substitution_results.csv',index=False)
print(x[x.tag.str.contains('coverage0_state3_effort30')&x.term.isin(['single_adv','backup_adv','loss_adv','lower_adv','isolation_x_tropical'])].to_string(index=False))
assert len(x)>0
