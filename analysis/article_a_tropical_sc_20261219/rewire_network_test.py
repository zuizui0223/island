"""Equal record draws and pooled common-frequency null for paired identical plant species."""
import pandas as pd,numpy as np
from pathlib import Path
D=pd.read_csv('private_rewire_interactions.csv.gz')
P=pd.read_csv('private_rewire_pairs.csv')
ns=np.load('rewire_reach.npz');index={s:i for i,s in enumerate(ns['names'])};A=ns['reach'];B=A.shape[0]
rng=np.random.default_rng(20261220);N=20
groups={(s,p):g for (s,p),g in D.groupby(['site','plant'])}
rows=[]
for r in P.itertuples():
 x=groups[r.main_site,r.plant];y=groups[r.island_site,r.plant]
 # Keep exactly identified visitor species. Absolute visit rate is not estimated.
 x=x[x.resolved];y=y[y.resolved]
 if min(x.weight.sum(),y.weight.sum())<N:continue
 nm=sorted(set(x.visitor)|set(y.visitor))
 w=np.array([v.groupby('visitor').weight.sum().reindex(nm,fill_value=0).values for v in (x,y)])
 if not np.allclose(w,np.rint(w)):continue
 w=np.rint(w).astype('int64')
 # All qualifying pairs are EU count records. WOL weights are not interpreted as count data.
 if not r.tag.startswith('eu_'):continue
 draw=np.stack([rng.multivariate_hypergeometric(a,N,size=B) for a in w])
 pooled=w.sum(0);null=np.stack([rng.multinomial(N,pooled/pooled.sum(),size=B) for _ in range(2)])
 def metric(d):
  a,b=d;m=a>0;i=b>0;both=m&i
  shared=both.sum(1); mn=m.sum(1);ins=i.sum(1)
  return (b*(~m)).sum(1)/N,(a*(~i)).sum(1)/N,1-shared/np.minimum(mn,ins)
 ob=metric(draw);nb=metric(null)
 # Main-mouthpart threshold sensitivity: measure focal reach at 10 and 20 mm; nonfocal is not assumed short.
 f={v:bool(k) for v,k in zip(pd.concat([x,y]).visitor,pd.concat([x,y]).focal)}
 focal=np.array([f[v] for v in nm]);known=np.array([v in index for v in nm])&focal
 fsum=w[:,focal].sum(1);cov=np.divide(w[:,known].sum(1),fsum,out=np.ones(2),where=fsum>0)
 base=dict(tag=r.tag,plant=r.plant,island_study=r.island_study,main_study=r.main_study,
    novel_share=np.mean(ob[0]),null_novel_share=np.mean(nb[0]),lost_share=np.mean(ob[1]),null_lost_share=np.mean(nb[1]),turnover=np.mean(ob[2]),null_turnover=np.mean(nb[2]),minimum_focal_coverage=min(cov),focal_main_share=fsum[0]/w[0].sum(),focal_island_share=fsum[1]/w[1].sum())
 for mm in [10,20]:
  base.update({f'net{mm}':np.nan,f'loss{mm}':np.nan,f'replace{mm}':np.nan,f'eligible{mm}':0})
  if min(cov)<.8 or fsum[0]==0:continue
  cols=np.flatnonzero(known);reach=np.zeros((B,len(nm)),bool)
  if len(cols):reach[:,cols]=A[:,[index[nm[j]] for j in cols]]>=mm
  a,b=draw
  elig=(a*reach).sum(1)>0
  if not elig.any():continue
  loss=(a*reach*(b==0)).sum(1)/N;replacement=(b*reach*(a==0)).sum(1)/N
  # Focal reach share change is conditional on a mainland reaching visit in the matched draw.
  base.update({f'net{mm}':np.mean(((b-a)*reach).sum(1)[elig]/N),f'loss{mm}':np.mean(loss[elig]),f'replace{mm}':np.mean(replacement[elig]),f'eligible{mm}':int(elig.sum())})
 rows.append(base)
r=pd.DataFrame(rows)
out=[]
tags=['eu_same500','eu_broad500','eu_broad1000','eu_all500','eu_all1000','wol500','wol1000']
for tag in tags:
 a=P[P.tag.eq(tag)];g=r[r.tag.eq(tag)]
 q={'tag':tag,'pairs_before_rarefaction':len(a),'plants_before_rarefaction':a.plant.nunique(),'paired_sites':len(g),'plants':g.plant.nunique(),'island_studies':g.island_study.nunique(),'main_studies':g.main_study.nunique()}
 for c in ['novel_share','null_novel_share','lost_share','null_lost_share','turnover','null_turnover','minimum_focal_coverage','net10','loss10','replace10','net20','loss20','replace20']:
  q[c]=g.groupby('plant')[c].mean().mean()
 for mm in [10,20]:
  u=g[g[f'eligible{mm}']>0];q[f'reach{mm}_pairs']=len(u);q[f'reach{mm}_plants']=u.plant.nunique();q[f'reach{mm}_island_studies']=u.island_study.nunique()
 out.append(q)
pd.DataFrame(out).to_csv('rewire_network_summary.csv',index=False)
print(pd.DataFrame(out).to_string(index=False))
