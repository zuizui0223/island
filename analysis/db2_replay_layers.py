"""Replay aggregate OLS and cluster-sandwich moments, compare to owner results."""
import json,sys,numpy as np
from scipy.stats import t
from pathlib import Path
p=Path(sys.argv[1]);out=Path(sys.argv[2]);a=json.loads((p/'layer_moments.json').read_text());r=json.loads((p/'layer_results.json').read_text());expected={}
for x in r['h2']:expected[f"H2:{x['scope']}:{x['depth_version']}:{x['other_version']}:{x['region']}"]=x
for x in r['h4']:expected[f"H4:{x['scope']}:{x['region']}:{x['panel']}"]=x
for x in r['h4_new_minus_legacy']:expected[f"H4:{x['scope']}:{x['region']}:new_minus_legacy"]=x
rows=[];delta=[]
for m in a:
 A=np.asarray(m['A']);b=np.asarray(m['b']);C=np.asarray(m['meat']);B=np.linalg.inv(A);beta=B@b;g,n,j=m['g'],m['n'],m['slope'];V=B@C@B*g/(g-1)*(n-1)/(n-len(b));est=float(beta[j]);se=float(np.sqrt(V[j,j]));pval=float(2*t.sf(abs(est/se),g-1));row=dict(label=m['label'],beta=est,se=se,p=pval);rows.append(row);delta.append(max(abs(row[k]-expected[m['label']][k]) for k in ['beta','se','p']))
assert len(rows)==len(expected);assert max(delta)<1e-8
out.write_text(json.dumps(dict(models=len(rows),maximum_absolute_difference=max(delta),rows=rows),indent=2)+'\n')
