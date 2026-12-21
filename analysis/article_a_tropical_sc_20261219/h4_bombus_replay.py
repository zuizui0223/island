import json,numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
a=json.loads(Path('h4_bombus_aggregate.json').read_text());rows=[]
for tag,r in a.items():
 A=np.array(r['A']);B=np.array(r['B']);V=np.array(r['V']);H=np.linalg.inv(A);b=H@B
 q=len(r['terms']);df=r['df']
 for j,l in enumerate(r['labels']):
  C=H@V[j]@H.T
  for i,k in enumerate(r['terms']):
   beta=b[-q+i,j];se=np.sqrt(max(C[-q+i,-q+i],0));cv=t.ppf(.975,df)
   rows.append(dict(tag=tag,endpoint=l,term=k,n=r['n'],blocks=df+1,beta=beta,se=se,lo=beta-cv*se,hi=beta+cv*se,p=2*t.sf(abs(beta)/se,df)))
x=pd.DataFrame(rows);y=pd.read_csv('h4_bombus_results.csv')
assert x.iloc[:,:3].equals(y.iloc[:,:3])
assert np.allclose(x.iloc[:,3:],y.iloc[:,3:],rtol=1e-5,atol=1e-7)
print(x.to_string(index=False));print('All aggregate contrasts reproduced')
