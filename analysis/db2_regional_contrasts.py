"""Article A H2 region contrasts in common isolation units, independent of sign/significance.
Local source reconstruction; export only pooled normal equations and cluster score meat.
Remote replay uses the aggregate input (no species identities or island observations).
"""
import argparse,json,pathlib,itertools
import numpy as np
from scipy.stats import t,f
REGIONS=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical']
PAIRS=list(itertools.combinations(REGIONS,2))

def bh(p):
 p=np.asarray(p);o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return q.tolist()

def replay(m):
 A=np.array(m['A']); C=np.array(m['meat']); b=np.array(m['b']); inv=np.linalg.pinv(A); beta=inv@b
 n=m['n'];g=m['g'];k=len(b);V=inv@C@inv*(g/(g-1))*((n-1)/(n-k))
 ix=m['slope_indices']; bet=beta[ix]; cov=V[np.ix_(ix,ix)]; out={k:v for k,v in m.items() if k not in ['A','meat','b']}
 out['regional_slopes']=[]
 for i,r in enumerate(REGIONS):
  est=bet[i];se=np.sqrt(max(cov[i,i],0));df=m['region_counts'][r]['clusters']-1
  out['regional_slopes'].append(dict(region=r,beta=float(est),se=float(se),ci=[float(est-t.ppf(.975,df)*se),float(est+t.ppf(.975,df)*se)],p=float(2*t.sf(abs(est/se),df))))
 out['pairwise']=[]
 for x,y in PAIRS:
  i,j=REGIONS.index(x),REGIONS.index(y);est=bet[i]-bet[j];se=np.sqrt(max(cov[i,i]+cov[j,j]-2*cov[i,j],0));df=min(m['region_counts'][x]['clusters'],m['region_counts'][y]['clusters'])-1
  out['pairwise'].append(dict(first=x,second=y,beta=float(est),se=float(se),ci=[float(est-t.ppf(.975,df)*se),float(est+t.ppf(.975,df)*se)],p=float(2*t.sf(abs(est/se),df))))
 for r,q in zip(out['pairwise'],bh([r['p'] for r in out['pairwise']])):r['q_bh6']=q
 D=np.column_stack([np.eye(3),-np.ones(3)]);v=D@cov@D.T;d=D@bet;stat=float(d@np.linalg.pinv(v)@d/3);df=min(x['clusters'] for x in m['region_counts'].values())-1
 out['omnibus']=dict(F=stat,df1=3,df2=df,p=float(f.sf(stat,3,df)))
 return out

def local(root):
 import pandas as pd,yaml,sys
 repo=root/'run15/repo';sys.path.insert(0,str(repo/'src'))
 from island_v2.chapter1_h2_complete_selfing_sensitivity import build_species_score,aggregate_island_score
 cfg=yaml.safe_load((repo/'config/chapter1_v14_h2_decomposition.yml').read_text());sy=yaml.safe_load((repo/'config/chapter1_pr138_pollination_syndromes.yml').read_text())['syndromes']
 g=pd.read_csv(repo/'results/geography_20260924/corrected_geography_covariates.csv',dtype={'island_id':str})
 flora=pd.read_csv(repo/'data/v2/staging/gbif/collected/island_species_occurrences.csv.gz',usecols=['island_id','species'],dtype=str).rename(columns={'species':'accepted_species'})
 ids=set((repo/'config/db2_frozen_h1_islands.txt').read_text().splitlines());assert len(ids)==4379
 flora=flora[flora.island_id.isin(ids)];assert flora.island_id.nunique()==4379
 geo=cfg['geography_column'];cluster=cfg['cluster_column'];context=cfg['context_column'];cols=[geo,*cfg['baseline_covariates'],'reproductive']
 # One unit is a one-SD change in log-distance in the fixed flora roster, not a different SD for each region.
 gd=g[g.island_id.isin(ids)][geo].dropna();sd=float(gd.std(ddof=0));mean=float(gd.mean());ds={}
 for v,folder in [('v9','run19'),('v15','run26')]:
  for s in ['all','direct']:
   a=pd.DataFrame(json.load(open(root/folder/'refit_work'/f'{v}_{s}.json')))
   r=aggregate_island_score(flora,build_species_score(a,sy['selfing_core'],minimum_informative_traits=2,require_all=False),score_name='reproductive')
   ac=aggregate_island_score(flora,build_species_score(a,sy['generalized_accessible'],minimum_informative_traits=2,require_all=False),score_name='accessibility')
   d=r.merge(ac,on='island_id').merge(g,on='island_id',validate='one_to_one');d=d[d[context].isin(REGIONS)].dropna(subset=['accessibility',*cols,cluster]);d=d[d[cluster].astype(str).ne('')].copy();ds[v,s]=d
 def fit(d,v,s,scenario):
  count={};Z=[];Y=[];G=[];p=len(cols)+1
  for i,r in enumerate(REGIONS):
   a=d[d[context].eq(r)];X=a[cols].to_numpy(float);local_sd=X.std(0);local_mean=X.mean(0);assert np.all(local_sd>0)
   X=(X-local_mean)/local_sd;X[:,0]=(a[geo]-mean)/sd
   X=np.column_stack([np.ones(len(a)),X]);block=np.zeros((len(a),p*4));block[:,i*p:(i+1)*p]=X;Z.append(block);Y.append(a.accessibility.to_numpy(float));G.extend(a[cluster].astype(str));count[r]=dict(n=len(a),clusters=a[cluster].nunique(),distance_sd=float(local_sd[0]))
  X=np.concatenate(Z);y=np.concatenate(Y);G=np.array(G);A=X.T@X;b=X.T@y;assert np.linalg.matrix_rank(A)==A.shape[0];beta=np.linalg.solve(A,b);u=X*(y-X@beta)[:,None];S=np.array([u[G==j].sum(0) for j in np.unique(G)]);C=S.T@S
  return dict(version=v,scope=s,scenario=scenario,n=len(y),g=len(S),slope_indices=[i*p+1 for i in range(4)],region_counts=count,global_distance_sd=sd,global_distance_mean=mean,A=A.tolist(),b=b.tolist(),meat=C.tolist())
 out=[]
 for s in ['all','direct']:
  shared=set(ds['v9',s].island_id)&set(ds['v15',s].island_id)
  for v in ['v9','v15']:
   d=ds[v,s];out.append(fit(d,v,s,'all_eligible'));out.append(fit(d[d.island_id.isin(shared)],v,s,'common_v9_v15_islands'))
   if v=='v15':
    lo=max(d[d[context].eq(r)][geo].quantile(.05) for r in REGIONS);hi=min(d[d[context].eq(r)][geo].quantile(.95) for r in REGIONS)
    m=fit(d[d[geo].between(lo,hi)],v,s,'common_5_95_distance_support');m['trim_bounds_log_distance']=[float(lo),float(hi)];out.append(m)
 return out

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=pathlib.Path);p.add_argument('--moments',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
 if a.root:
  m=local(a.root);a.moments.write_text(json.dumps(m,separators=(',',':'))+'\n')
 else:m=json.loads(a.moments.read_text())
 out=[replay(x) for x in m];a.out.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
