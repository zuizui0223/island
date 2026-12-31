"""Study-level exploratory comparison; no tropical mainland support, hence no island x region interaction."""
import pandas as pd,numpy as np
from scipy.stats import t
from itertools import combinations
d=pd.read_csv('h4_backup_network_study.csv')
rows=[]
for tag in ['wol_full','wol_pair2','wol_pair3','wol_strict']:
 x=d[(d.tag==tag)&(d.land=='island')&d.region.isin(['N','T'])]
 for metric in ['backup','any','butterfly','bird','unique']:
  a=x[x.region=='T'][metric].values;b=x[x.region=='N'][metric].values
  if min(len(a),len(b))<3:continue
  assert not set(x[x.region=='T'].study)&set(x[x.region=='N'].study)
  e=a.mean()-b.mean();v1=a.var(ddof=1)/len(a);v2=b.var(ddof=1)/len(b)
  se=np.sqrt(v1+v2);df=(v1+v2)**2/(v1*v1/(len(a)-1)+v2*v2/(len(b)-1)) if se>0 else np.inf
  all0=np.r_[a,b];s=all0.sum()
  sim=np.array([(all0[list(i)].sum()/len(a)-(s-all0[list(i)].sum())/len(b)) for i in combinations(range(len(all0)),len(a))])
  p=np.mean(abs(sim)>=abs(e)-1e-12)
  drop=[np.delete(a,i).mean()-b.mean() for i in range(len(a))]+[a.mean()-np.delete(b,i).mean() for i in range(len(b))]
  rows.append([tag,metric,len(a),len(b),a.mean(),b.mean(),e,e-t.ppf(.975,df)*se,e+t.ppf(.975,df)*se,2*t.sf(abs(e/se),df) if se>0 else 1,p,min(drop),max(drop)])
r=pd.DataFrame(rows,columns='tag metric tropical_studies north_studies tropical north difference lo hi welch_p study_perm_p leave_min leave_max'.split())
r.to_csv('h4_backup_network_results.csv',index=False);print(r.to_string(index=False))
