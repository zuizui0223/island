from bridge import *
out=[]
def fit(tag,source,d,y,x,controls=(),fe=None):
 q=d.copy().reset_index(drop=True)
 q=q.dropna(subset=[y,x,*controls])
 if fe=='clade':
  q['clade']=q.plant.map(clade)
 if fe:
  q=q[q.groupby(fe)[x].transform('nunique')>1].copy()
 n=len(q)
 if n<5 or q.plant.nunique()<5 or (fe and q[fe].nunique()<2):return
 X=pd.get_dummies(q[[*controls,x]],columns=[k for k in controls if q[k].dtype=='object'],drop_first=True,dtype=float)
 X=X[[k for k in X if k!=x]+[x]].astype(float)
 Y=q[y].astype(float)
 if fe:
  X=X-X.groupby(q[fe]).transform('mean')
  Y=Y-Y.groupby(q[fe]).transform('mean')
 else:X.insert(0,'constant',1.)
 X=X.values;Y=Y.values
 if np.linalg.matrix_rank(X[:,:-1])==np.linalg.matrix_rank(X) if X.shape[1]>1 else np.ptp(X)==0:return
 rank=np.linalg.matrix_rank(X)+(q[fe].nunique() if fe else 0)
 if n<=rank+1:return
 H=np.linalg.pinv(X);beta=H@Y;res=Y-X@beta
 intervals=[]
 for g in ['plant','network','study','family']:
  if g not in q or q[g].nunique()<3:continue
  ids=pd.factorize(q[g].fillna('unknown'))[0];G=ids.max()+1
  v=np.bincount(ids,weights=H[-1]*res)
  se=math.sqrt(v@v*G/(G-1)*(n-1)/(n-rank))
  if se>0:intervals.append((t.ppf(.975,G-1)*se,2*t.sf(abs(beta[-1]/se),G-1),g))
 if not intervals:return
 width,pval,g=max(intervals)
 out.append([tag,source,fe or 'none',y,x,'+'.join(controls),n,q.plant.nunique(),q[fe].nunique() if fe else 0, q.loc[q[x]==1,'plant'].nunique() if x in ['strict','short','tube_only'] else None,beta[-1],beta[-1]-width,beta[-1]+width,pval,g])
for scope in ['direct','all']:
 tab=traits(scope)
 w=v.join(tab,on='plant')
 for x in ['short','strict','gradient']+(['tube_only'] if scope=='direct' else []):
  for y in ['pair','rare3','rare5','rich','pair_order','logDegree']:
   fit('visit',scope,w,y,x,[], 'network')
   if y!='logDegree':fit('visit_degree',scope,w,y,x,['logDegree'],'network')
  fit('visit_shape',scope,w,'pair',x,['logDegree','radial'],'network')
  fit('visit_auto',scope,w,'pair',x,['logDegree','auto'],'network')
  fit('visit_phylo',scope,plants.join(tab).rename_axis('plant').reset_index(),'pair',x,[],'clade')
  for label,df in [('Sup',sup),('Sup_clean',sup[sup.Constant_added==False]),('fruit',sup[sup.PL_Effect_Size_Type1=='FS']),('pooled',p)]:
   z=species(df).to_frame().join(tab).rename_axis('plant').reset_index()
   z['family']=z.plant.map(df.groupby('plant').Family.first())
   fit('PL_'+label,scope,z,'pl',x)
   if label=='Sup':
    fit('PL_phylo',scope,z,'pl',x,[],'clade')
    fit('PL_auto',scope,z,'pl',x,['auto'])
    fit('PL_symmetry',scope,z,'pl',x,['radial'])
    fit('PL_method',scope,cells(df).join(tab,on='plant'),'pl',x,['method'])
    fit('PL_study',scope,cells(df).join(tab,on='plant'),'pl',x,[],'study')
    m=z.join(plants,on='plant').dropna(subset=[x,'pair'])
    fit('common_visit',scope,m,'pair',x)
    fit('common_PL',scope,m,'pl',x)
    fit('common_conditional',scope,m,'pl','pair',[x])
    fit('common_adjusted',scope,m,'pl',x,['pair'])
for label,df in [('Sup',sup),('Sup_clean',sup[sup.Constant_added==False]),('pooled',p)]:
 z=species(df).to_frame().join(plants).rename_axis('plant').reset_index()
 z['family']=z.plant.map(df.groupby('plant').Family.first())
 for x in ['pair','rich','rare3']:
  fit('breadth_'+label,'any',z,'pl',x)
  fit('breadth_degree_'+label,'any',z,'pl',x,['logDegree'])
  fit('breadth_phylo_'+label,'any',z,'pl',x,[],'clade')
fit('breadth_method','any',cells(sup).join(plants,on='plant'),'pl','pair',['method','logDegree'])
# Additional depth contrasts and verification of uncorrected source responses.
extra=[]
for k,g in sup[~sup.Constant_added].groupby('PL_Effect_Size_Type1'):
    num=g['Sup_X_'+k];den=g['Natural_X_'+k]
    diff=np.log(num.where(num>0)/den.where(den>0))-g.pl
    extra.append(g[diff.abs()<1e-5])
verified=pd.concat(extra)
for scope in ['direct','all']:
 tab=traits(scope).copy()
 tab['short_mid']=tab.depth.map({0:1,1:0})
 tab['mid_deep']=tab.depth.map({1:1,2:0})
 for x in ['short','strict','short_mid','mid_deep']:
  for label,df in [('verified',verified),('contrast',sup)]:
   z=species(df).to_frame().join(tab).rename_axis('plant').reset_index()
   z['family']=z.plant.map(df.groupby('plant').Family.first())
   fit('PL_'+label,scope,z,'pl',x)
  fit('net_contrast',scope,v.join(tab,on='plant'),'pair',x,[],'network')
pd.DataFrame(out,columns='test scope fixed outcome predictor controls n species groups positive estimate lo hi p cluster'.split()).to_csv('bridge_models.csv',index=False,float_format='%.9g')
