import json,numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
out=[]
for m in json.loads(Path('h4eff_species_aggregate.json').read_text()):
 A=np.array(m['A']);H=np.linalg.inv(A);b=H@np.array(m['B']);C=H@np.array(m['meat'])@H.T;df=m['df']
 for i,k in enumerate(m['terms']):
  se=np.sqrt(C[i,i]) if C[i,i]>0 else np.nan
  out.append(dict(**m['meta'],term=k,beta=b[i],se=se,lo=b[i]-t.ppf(.975,df)*se,hi=b[i]+t.ppf(.975,df)*se,p=2*t.sf(abs(b[i])/se,df)))
r=pd.DataFrame(out);e=pd.read_csv('h4eff_species_results.csv')
r=r[e.columns];assert r.shape==e.shape
for k in r:
 if pd.api.types.is_numeric_dtype(r[k]):np.testing.assert_allclose(r[k],e[k],rtol=1e-6,atol=1e-8,equal_nan=True)
 else:assert r[k].equals(e[k]),k
print('Reproduced',len(r),'species-island focal coefficients and two-way clustered uncertainty from anonymous aggregate.')
