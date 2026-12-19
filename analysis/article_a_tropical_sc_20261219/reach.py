from pathlib import Path
import numpy as np,pandas as pd,re
def read(i):
 s=Path('p'+i).read_text()
 return pd.DataFrame([[x.strip() for x in re.findall(r'<td>(.*?)</td>',r,re.S)] for r in re.findall(r'<tr>(.*?)</tr>',s.split('<tbody>')[1],re.S)])
from scipy.stats import t,norm
from urllib.request import Request,urlopen
import hashlib
for i in ['05','08','09','10']:
 if not Path('p'+i).exists():
  url=f'https://datadryad.org/data_file/preview/42422{i}?resource_id=382955'
  Path('p'+i).write_bytes(urlopen(Request(url,headers={'X-Requested-With':'XMLHttpRequest'})).read())
assert [len(read(i)) for i in ['05','08','09','10']]==[54,64,99,98]
m=read('08')
m=m[m[3]=='Tritoniopsis revoluta'].copy()
m[4]=m[4].astype(float)
means=m.groupby([2,1])[4].mean()
def visits(i,site):
 d=read(i)
 d.columns=['guild','taxon','tube','grains','code']
 d['site']=site
 d.taxon=d.taxon.str.replace('_',' ')
 d['group']=site+'_'+d.taxon
 d['mouth']=[means.get((site,x),np.nan) for x in d.taxon]
 d['tube']=d.tube.astype(float)
 d['grains']=d.grains.astype(float)
 d['log']=np.log1p(d.grains)
 d['difference']=d.tube-d.mouth
 d['shortfall']=d.difference.clip(lower=0)
 d['excess']=(-d.difference).clip(lower=0)
 d['absolute']=d.difference.abs()
 return d
results=[]
def fit(panel,d,variable,response):
 d=d.dropna(subset=[variable]).reset_index(drop=True)
 if d.empty:return
 Z=pd.get_dummies(d.group,dtype=float).values
 x=d[variable].values/10
 X=np.column_stack([Z,x])
 if np.linalg.matrix_rank(X)<X.shape[1]:return
 y=d[response].values
 H=np.linalg.pinv(X)
 b=H@y
 se=np.linalg.norm(H[-1]*(y-X@b)/(1-(X*H.T).sum(axis=1)))
 df=len(y)-len(b)
 w=t.ppf(.975,df)*se
 results.append([panel,variable,response,len(d),Z.shape[1],b[-1],b[-1]-w,b[-1]+w,2*t.sf(abs(b[-1]/se),df)])
def joint(panel,d,interaction=False):
 Z=pd.get_dummies(d.group,dtype=float).values
 if interaction:
  x=d.tube.values/10
  V=np.column_stack([x,x*(d.guild=="LTF").values])
  labels=["SPI_slope","LTF_minus_SPI"]
 else:
  V=d[["shortfall","excess"]].values/10
  labels=["joint_shortfall","joint_excess"]
 X=np.column_stack([Z,V])
 H=np.linalg.pinv(X)
 for response in ["log","grains"]:
  y=d[response].values
  b=H@y
  df=len(y)-len(b)
  for j,label in enumerate(labels,-2):
   se=np.linalg.norm(H[j]*(y-X@b)/(1-(X*H.T).sum(axis=1)))
   w=t.ppf(.975,df)*se
   results.append([panel,label,response,len(d),Z.shape[1],b[j],b[j]-w,b[j]+w,2*t.sf(abs(b[j]/se),df)])
for i in ['09','10']:
 a=pd.concat([visits('05','Barrydale'),visits(i,'Swartberg')],ignore_index=True)
 if i=='09':
  a.groupby(['site','taxon','guild']).agg(n=('tube','size'),mean_mouth=('mouth','mean'),min_tube=('tube','min'),max_tube=('tube','max'),mean_pollen=('grains','mean'),below_reach=('difference',lambda x:(x<0).sum())).to_csv('reach_groups.csv')
  panels={'matched':a.dropna(subset=['mouth']),'full':a,**dict(list(a.groupby('guild'))),**dict(list(a.groupby('group')))}
 else:panels={'R60':a.dropna(subset=['mouth']),'SPI_R60':a[a.guild=='SPI']}
 bounds=a.groupby(["site","guild"]).tube.agg(["min","max"])
 lo=bounds["min"].groupby(level=0).max()
 hi=bounds["max"].groupby(level=0).min()
 joint("overlap_"+i,a[a.tube.between(a.site.map(lo),a.site.map(hi))],True)
 for site,d in a.groupby("site"):joint(site+"_"+i,d,True)
 for metric in ["absolute","shortfall"]:
  fit("gap_"+i,a.dropna(subset=["mouth"]),"tube",metric)
 joint("full_"+i,a,True)
 joint("matched_"+i,a.dropna(subset=["mouth"]))
 joint("fly_"+i,a[a.guild=="LTF"])
 for name,d in panels.items():
  for var in ['tube','shortfall','absolute','excess']:
   for y in ['log','grains']:fit(name,d,var,y)
pd.DataFrame(results,columns='panel predictor outcome n strata beta lo hi p'.split()).to_csv('reach_results.csv',index=False,float_format='%.9g')
assert hashlib.sha256(Path('GloPL.csv').read_bytes()).hexdigest()=='264ca8c2237f126b3c209fcba039e19b291324ddf6e7a96992dc8235a55984de'
p=pd.read_csv('GloPL.csv',encoding='latin1')
q=p[p.Species_accepted_names=='Tritoniopsis_revoluta'].set_index('Additional_Treatment_Information').loc[['short','long']]
assert len(q)==2 and q.PL_Effect_Size_Type2.eq('Bagout').all()
def get(k):return q['Bagout_'+k+'_SPFL'].values,q['Natural_'+k+'_SPFL'].values
b,n=get('X')
sb,sn=get('SD')
nb,nn=get('N')
r=np.log(b/n)
assert np.allclose(r,q.PL_Effect_Size)
se=np.sqrt(np.sum((sb/b)**2/nb+(sn/n)**2/nn))
q[['Natural_X_SPFL','Bagout_X_SPFL','PL_Effect_Size']].assign(var=(sb/b)**2/nb+(sn/n)**2/nn).to_csv('reach_seed.csv')
print(r,r[0]-r[1],r[0]-r[1]+np.array([-1,1])*1.96*se,2*norm.sf(abs(r[0]-r[1])/se))
