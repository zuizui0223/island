from bridge import *
from scipy.optimize import minimize_scalar
from scipy.linalg import cho_factor,cho_solve
from itertools import combinations,product
out=[];counts=[]
def test(scope,panel,z,x,y):
 z=z.dropna(subset=[x,y]).copy()
 n=len(z);a=z[x].values;b=z[y].values
 X=np.column_stack([np.ones(n),a])
 if np.linalg.matrix_rank(X)<2:return
 w=np.linalg.pinv(X)[1]
 def delta(q):return (np.linalg.pinv(np.column_stack([np.ones(len(q)),q[x]]))@q[y])[1]
 def record(label,q,est,pv=np.nan,low=np.nan,high=np.nan,groups=None,lam=None):
  out.append([scope,panel,x,y,label,len(q),groups,est,pv,low,high,lam])
 leave=[delta(z.drop(i)) for i in z.index]
 record('delete_species',z,w@b,low=min(leave),high=max(leave))
 for key in ['family','clade']:
  if key not in z:continue
  g=z.dropna(subset=[key]);gs=[f for _,f in g.groupby(key) if f[x].nunique()>1]
  if key=='family':
   vals=[delta(g[g[key]!=i]) for i in g[key].unique() if g[g[key]!=i][x].nunique()>1]
   record('delete_family',g,delta(g),low=min(vals),high=max(vals),groups=g[key].nunique())
  if not gs:continue
  q=pd.concat(gs)
  a0=(q[x]-q.groupby(key)[x].transform('mean')).values
  b0=(q[y]-q.groupby(key)[y].transform('mean')).values
  slope=a0@b0/(a0@a0)
  rng=np.random.default_rng(20261220);v=np.zeros(19999)
  for f in gs:
   aa=f[x].to_numpy();bb=f[y].to_numpy()
   v+=rng.permuted(np.tile(aa-aa.mean(),(19999,1)),axis=1)@(bb-bb.mean())
  record('within_'+key,q,slope,(1+sum(abs(v)>=abs(a0@b0)-1e-10))/20000,groups=len(gs))
 q=z[z.index.isin(tips)]
 if len(q)<5 or q[x].nunique()<2:return
 paths=[ancestry(tips[i],par) for i in q.index]
 heights=[max(p.values()) for p in paths]
 V=np.array([[1-min((u[k]+v[k])/(heights[i]+heights[j]) for k in u.keys()&v.keys()) for j,v in enumerate(paths)] for i,u in enumerate(paths)])
 X=np.column_stack([np.ones(len(q)),q[x]]);b=q[y].values
 def gls(lam,save=False):
  cf=cho_factor(lam*V+(1-lam)*np.eye(len(q)))
  W=cho_solve(cf,X).T;cov=np.linalg.inv(W@X)
  beta=cov@W@b;res=b-X@beta;sse=res@cho_solve(cf,res)
  if not save:return 2*np.log(np.diag(cf[0])).sum()+len(b)*np.log(sse/len(b))
  df=len(b)-2;se=np.sqrt(sse/df*cov[1,1]);h=t.ppf(.975,df)*se
  return [beta[1],2*t.sf(abs(beta[1]/se),df),beta[1]-h,beta[1]+h]
 opt=minimize_scalar(gls,method='bounded',bounds=(0,.99999))
 best=min([0,opt.x,.99999],key=gls)
 for tag,l in [('tree_OLS',0),('tree_ML',best),('tree_BM',.99999)]:
  record(tag,q,*gls(l,True),lam=l)
for scope in ['direct','all']:
 ta=traits(scope)
 z=species(sup).to_frame().join(ta)
 z['family']=sup.groupby('plant').Family.first()
 z['clade']=z.index.map(clade)
 for dep,g in z.dropna(subset=['depth']).groupby('depth'):
  counts.append([scope,int(dep),len(g),g.pl.mean(),g.pl.median(),g.family.nunique()])
 for x in ['short','strict','gradient']:
  test(scope,'supplement',z,x,'pl')
  zz=plants.join(ta)
  zz['clade']=zz.index.map(clade)
  test(scope,'visitors',zz,x,'pair')
  j=z.dropna(subset=[x]);subset=sup[sup.plant.isin(j.index)]
  vals=[]
  for st in subset.study.unique():
   qq=species(subset[subset.study!=st]).to_frame().join(ta).dropna(subset=[x])
   vals.append((np.linalg.pinv(np.column_stack([np.ones(len(qq)),qq[x]]))@qq.pl)[1])
  out.append([scope,'supplement',x,'pl','delete_study',len(j),len(vals),np.nan,np.nan,min(vals),max(vals),np.nan])
test('any','bridge',z.join(plants),'pair','pl')
pd.DataFrame(out,columns='scope panel predictor outcome test species groups beta p low high lambda'.split()).to_csv('bridge_sensitivity.csv',index=False,float_format='%.8g')
pd.DataFrame(counts,columns='scope depth species mean median families'.split()).to_csv('bridge_depth.csv',index=False)
