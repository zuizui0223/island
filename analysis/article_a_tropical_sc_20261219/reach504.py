from select50 import *
from trio_traits import traits,d as trop
from ottpaths import paths
from scipy.linalg import solve
import pyreadr,hashlib
from pathlib import Path
rng=np.random.default_rng(12611)
B=500
def data(name,sha):
 p=Path(name+'.rdata')
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
 return next(iter(pyreadr.read_r(str(p)).values()))
body=data('pollimetry','ad3bbeded37c28977f94c9a0cac52fd265cc9448d425e5f0bb14c667965d3ca0')
tongue=data('tongue','1eb6012a831ab1724a608c8c386599282c23d1e1b2ce849065774cf2a7fafe8f')
# Species averages derived from PMC9825987 Table 2. mm.
moths="""Protambulyx strigilis 49.2 29.7
Mimas tiliae 30.5 4.9
Smerinthus ocellata 31 2.9
Neococytius cluentius 71.5 204.85
Sphinx pinastri 34.15 30.3
Euryglottis aper 53.35 83.6
Manduca scutata 53.45 93.25
Agrius convolvuli 46.55 89.8
Acherontia atropos 54.25 11.6
Pachylia ficus 62.1 48.4
Eumorpha triangulum 58.3 49.35
Macroglossum stellatarum 20.8 21.8
Deilephila elpenor 32.15 23.45
Xylophanes pyrrhus 40.2 45.25"""
summary=[];pred=[];all_draws={};cv=[]
for f,family,root in [('apidae','Apidae','Apoidea'),('fly','Syrphidae','Syrphidae'),('moth','Sphingidae','Sphingidae')]:
 p=paths(root)
 h=body[body.Family==family]
 sizes=h.groupby(h.Species.str.replace('_',' '),observed=True).IT.mean().dropna().to_dict()
 known=dict(traits[f])
 if f=='apidae':
    sizes.update(trop.set_index('species').mean_IT.dropna().to_dict())
    for row in tongue[tongue.Family==family].itertuples():
        if '_' in row.species:continue
        name=row.genus+' '+row.species
        sizes.setdefault(name,row.IT)
        known.setdefault(name,row.mean_tongue_length_mm)
 if f=='moth':
    for line in moths.splitlines():
        name,a,b=line.rsplit(' ',2)
        sizes[name]=float(a);known.setdefault(name,float(b))
 target=set(sp.loc[(sp.family==f)&~sp.known,'species'])
 old=set(sp.loc[(sp.family==f)&sp.known,'species'])
 names=np.array(sorted(set(v.loc[v.family==f,'species'])|set(known)|set(sizes)))
 genus=np.array([i.split()[0] for i in names])
 n=len(names)
 # normalized shared path length using unit edges. Absent tips use genus and independent residual only.
 A=np.zeros((n,n))
 nodes={}
 for i,name in enumerate(names):
    for node in p.get(name,())[1:]:nodes.setdefault(node,[]).append(i)
 for ix in nodes.values():A[np.ix_(ix,ix)]+=1
 A+=np.eye(n)
 scale=np.sqrt(A.diagonal())
 A=A/scale[:,None]/scale[None,:]
 G=np.equal.outer(genus,genus)
 K=.4*A+.25*G+.35*np.eye(n)
 y=np.log([known.get(i,np.nan) for i in names])
 x=np.log([sizes.get(i,np.nan) for i in names])
 si=np.flatnonzero(np.isfinite(x));li=np.flatnonzero(np.isfinite(y))
 assert len(li)==len(known)
 def conditional(train,predict,kernel=K):
    paired=train[np.isfinite(x[train])]
    rho=np.corrcoef(x[paired],y[paired])[0,1]*len(paired)/(len(paired)+8)
    # Standardized bivariate Gaussian model, marginalize all unobserved sizes.
    ix=np.r_[train,si]
    C=kernel[np.ix_(ix,ix)].copy()
    C[:len(train),len(train):]*=rho
    C[len(train):,:len(train)]*=rho
    cross=kernel[np.ix_(predict,ix)].copy()
    cross[:,len(train):]*=rho
    W=solve(C,cross.T,assume_a='pos').T
    norm=lambda v:(v-v.mean())/v.std(ddof=1)
    mu=y[train].mean()+y[train].std(ddof=1)*(W@np.r_[norm(y[train]),norm(x[si])])
    V=(kernel[np.ix_(predict,predict)]-W@cross.T)*y[train].var(ddof=1)
    return mu,V,rho
 for label in ['species','genus']:
    out=[]
    for group in sorted({i if label=='species' else i.split()[0] for i in old}):
        omit=(names if label=='species' else genus)==group
        tr=li[~omit[li]]
        te=np.flatnonzero(omit&np.isin(names,list(old)))
        mu,V,_=conditional(tr,te)
        out.extend(zip(y[te]-mu,y[te]-y[tr].mean(),np.sqrt(V.diagonal())))
    e,base,sd=np.array(out).T
    cv.append([f,label,len(e),np.mean(e**2)**.5,np.mean(base**2)**.5,np.mean(abs(e)<=1.96*sd)])
 missing=np.flatnonzero(~np.isfinite(y))
 for kind,kernel in [('primary',K),('weak',.15*A+.1*G+.75*np.eye(n))]:
    mu,V,rho=conditional(li,missing,kernel)
    draws=np.tile(y,(B,1))
    draws[:,missing]=mu+rng.standard_normal((B,len(mu)))@np.linalg.cholesky(V).T
    all_draws[kind+'_'+f]=draws
 all_draws['names_'+f]=names
 t=np.isin(names,list(target))
 summary.append([f,t.sum(),len(target&set(sizes)),len(target&set(p)),len(target&set(known)),len(li),len(set(known)&set(sizes)),rho,len(target-set(known))])
 for i in np.flatnonzero(t):
    a=all_draws['primary_'+f][:,i]
    pred.append([f,names[i],names[i] in sizes,names[i] in p,genus[i] in set(genus[li]),'external' if names[i] in known else 'model',*([np.nan,known[names[i]],np.nan] if names[i] in known else np.exp(np.quantile(a,[.025,.5,.975])))])
np.savez('private_reach.npz',**all_draws)
for fname,rows,cols in [('reach504_support',summary,'family target size tree added_length train paired rho imputed'),('reach504_cv',cv,'family holdout n rmse_log baseline_rmse_log coverage95'),('Island_A_504.csv',pred,'family species size_available tree_tip genus_training source low_mm median_mm high_mm')]:
 pd.DataFrame(rows,columns=cols.split()).to_csv(fname if fname.endswith('csv') else fname+'.csv',index=False,float_format='%.7g')
table=pd.read_csv('Island_A_504.csv')
table['included_primary']=~table.species.str.split().str[0].isin(['Acherontia','Laothoe','Mimas','Smerinthus','Marumba'])
table.to_csv('Island_A_504.csv',index=False,float_format='%.7g')
