"""Independent aggregate replay of species-specific source/reach fixed effects."""
import csv,os
import numpy as np
from scipy.stats import t
def rows(f):return list(csv.DictReader(open(f)))
out=[]
s=rows('h4_species_support.csv')
assert len(s)==8
assert {r['tag'] for r in s}=={'local_main','species_main','local_compatible','local_allsource','local_deep10','local_deep20','local_det1','local_det2'}
for r in s:
 tag=r['tag'];a=np.load('h4_species_'+tag+'.npz')['fit']
 assert a.shape==(500,11) and np.isfinite(a).all()
 assert int(r['draws'])==500 and int(r['islands'])<=276
 G=np.zeros((500,2,2));G[:,0,0]=a[:,0];G[:,0,1]=G[:,1,0]=a[:,1];G[:,1,1]=a[:,2]
 assert np.linalg.eigvalsh(G).min()>0
 b=np.linalg.solve(G,a[:,3:5,None])[:,:,0]
 v=np.zeros_like(G);v[:,0,0]=a[:,5];v[:,0,1]=v[:,1,0]=a[:,6];v[:,1,1]=a[:,7]
 w=np.zeros_like(G);w[:,0,0]=a[:,8];w[:,0,1]=w[:,1,0]=a[:,9];w[:,1,1]=a[:,10]
 assert np.linalg.eigvalsh(v).min()>-1e-7
 B=1.002*np.cov(b.T);df=min(int(r['clades']),int(r['blocks']))-1
 mu=b.mean(0)
 for method,var in [('conservative_cluster_sum',v),('two_way_inclusion_exclusion',w)]:
  V=var.mean(0)+B;ev=np.linalg.eigvalsh(V)
  for label,q in [('loss',[1,0]),('complete_absence',[0,1]),('loss_minus_absence',[1,-1])]:
   q=np.array(q);est=q@mu;var0=q@V@q;se=np.sqrt(var0) if var0>0 and ev.min()>=-1e-9 else np.nan
   lo,hi=est+np.array([-1,1])*t.ppf(.975,df)*se;p=2*t.sf(abs(est/se),df)
   out.append(dict(tag=tag,method=method,contrast=label,estimate=est,lo=lo,hi=hi,p=p,df=df,non_psd_draws=int((np.linalg.eigvalsh(var).min(axis=1)<-1e-9).sum()),pooled_min_eigenvalue=ev.min()))
  if method=='conservative_cluster_sum':
   msg=f'{tag}: {r["islands"]} islands; {r["species"]} plants; {r["cells"]} candidate cells; effects {mu[0]:+.3f}, {mu[1]:+.3f}; contrast {out[-1]["estimate"]:+.3f} (p={out[-1]["p"]:.3f})'
   print(msg)
   if 'GITHUB_STEP_SUMMARY' in os.environ:
    with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:f.write('- '+msg+'\n')
with open('h4_species_results.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
# Assert main support and direct contrast, and do not silently omit diagnostic sensitivity.
r={x['tag']:x for x in s}
assert (int(r['species_main']['islands']),int(r['local_main']['islands']))==(276,268)
assert int(r['local_main']['cells'])==39052
assert all(np.isfinite(x['p']) for x in out if x['method']=='conservative_cluster_sum')
