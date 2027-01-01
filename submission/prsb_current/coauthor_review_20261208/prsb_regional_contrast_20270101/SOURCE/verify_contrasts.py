"""Verify all released regional contrasts from rounded-free aggregate inputs."""
from pathlib import Path
import csv,math
from scipy.stats import t
p=Path(__file__).parent.parent/'REVIEWER_FILES'/'regional_contrasts.csv'
if not p.exists():p=Path(__file__).parent/'regional_contrasts.csv'
r=list(csv.DictReader(p.open()))
assert len(r)==24
def close(a,b):assert math.isclose(float(a),float(b),abs_tol=1e-10,rel_tol=1e-9),(a,b)
for x in r:
 a,b=float(x['north_se'])**2,float(x['south_se'])**2
 d=float(x['north_beta'])-float(x['south_beta']);se=math.sqrt(a+b)
 df=(a+b)**2/(a*a/(int(x['north_G'])-1)+b*b/(int(x['south_G'])-1))
 for k,v in [('difference',d),('se',se),('df',df),('p',2*t.sf(abs(d/se),df)),('ci_low',d-t.ppf(.975,df)*se),('ci_high',d+t.ppf(.975,df)*se)]:close(x[k],v)
for v in ['9','11','12']:
 for s in ['all','direct']:
  q=sorted([x for x in r if x['version']==v and x['scope']==s],key=lambda x:float(x['p']))
  assert len(q)==4
  m=0
  for i,x in enumerate(q):
   m=max(m,min(1,(4-i)*float(x['p'])));close(x['p_holm_four'],m)
print('PASS: 24 contrasts, 24 intervals, 6 Holm families')
