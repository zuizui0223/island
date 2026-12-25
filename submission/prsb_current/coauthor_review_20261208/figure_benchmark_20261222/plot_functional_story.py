"""Re-express frozen Article A H3 results without changing inferential models.
Run from this directory with the three repository inputs noted in README.
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import t
from matplotlib.ticker import PercentFormatter
P=argparse.ArgumentParser()
P.add_argument('--cells',type=Path,default=Path('h3_corrected_measurement_cells.csv.gz'))
P.add_argument('--h3a',type=Path,default=Path('Table_S5_H3_pollen_limitation.csv'))
P.add_argument('--h3b',type=Path,default=Path('Table_S6a_H4_scores.csv'))
P.add_argument('--out',type=Path,default=Path('.'))
a=P.parse_args();a.out.mkdir(exist_ok=True,parents=True)
d=pd.read_csv(a.cells);g=pd.read_csv(a.h3a).query("analysis == 'primary'").iloc[0]
h=pd.read_csv(a.h3b).query("analysis == 'primary'")
w=d.analysis_weight.to_numpy();y=d.PL_Effect_Size.to_numpy();z=d.z_log1p_distance_to_major_continent_km.to_numpy();logd=d.log1p_distance_to_major_continent_km.to_numpy()
cols=[np.ones(len(d))]
for c in ['northern_high_latitude','tropical','southern_extratropical']:
 if (d.analysis_regime==c).any():cols.append((d.analysis_regime==c).to_numpy(float))
j=len(cols);cols.append(z)
for c in ['PL_Effect_Size_Type1','PL_Effect_Size_Type2','Constant_added','Level_of_Supplementation']:
 v=d[c].fillna('').astype(str)
 for lev in sorted(v.unique())[1:]:cols.append(v.eq(lev).to_numpy(float))
X=np.column_stack(cols);n,p=X.shape
B=np.linalg.inv(X.T@(w[:,None]*X));b=B@(X.T@(w*y));res=y-X@b
scores=np.array([X[m].T@(w[m]*res[m]) for _,idx in d.groupby('study_key').indices.items() for m in [idx]])
G=len(scores);cov=B@scores.T@scores@B*(G/(G-1))*((n-1)/(n-p))
assert n==1408 and G==919
assert np.isclose(b[j],g.estimate,atol=1e-11) and np.isclose(np.sqrt(cov[j,j]),g.se,atol=1e-11)
assert np.allclose(d.groupby('study_key').analysis_weight.sum(),1)
# Marginal standardisation over observed publication-weighted context/measurement mix.
base=np.average(X,axis=0,weights=w);base[j]=0
mu,sd=logd.mean(),logd.std()
x=np.linspace(0,logd.max(),200)
M=np.tile(base,(len(x),1));M[:,j]=(x-mu)/sd
pred=M@b;se=np.sqrt(np.einsum('ij,jk,ik->i',M,cov,M))
q=t.ppf(.975,G-1)
# Adjust observed cells to the same covariate mix, retain their actual distances.
adj=y-(X@b-(base@b + b[j]*z))
grp=np.full(n,-1);grp[logd==0]=0
cuts=np.quantile(logd[logd>0],[.25,.5,.75])
grp[logd>0]=np.searchsorted(cuts,logd[logd>0],side='right')+1
bins=[]
for k in range(5):
 m=grp==k
 bins.append({'n_cells':int(m.sum()),'n_publications':int(d.loc[m,'study_key'].nunique()),'log_distance':float(np.average(logd[m],weights=w[m])),'adjusted_mean_log_ratio':float(np.average(adj[m],weights=w[m]))})
pd.DataFrame(bins).to_csv(a.out/'H3a_display_bins.csv',index=False)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.8,'pdf.fonttype':42,'savefig.facecolor':'white','axes.labelcolor':'#24333b','text.color':'#24333b','xtick.color':'#24333b','ytick.color':'#24333b'})
dark='#304b64';teal='#087f77';ochre='#ad631e';gray='#7d858a'
f=plt.figure(figsize=(175/25.4,151/25.4))
ax=f.add_axes([.14,.625,.80,.265])
ax.fill_between(x,np.exp(pred-q*se),np.exp(pred+q*se),color=dark,alpha=.15,lw=0)
ax.plot(x,np.exp(pred),color=dark,lw=2)
for v in bins:
 ax.scatter(v['log_distance'],np.exp(v['adjusted_mean_log_ratio']),s=30,facecolor='white',edgecolor=dark,lw=1.1,zorder=5)
ax.axhline(1,color=gray,ls='--',lw=.8)
ax.set_xticks(np.log1p([0,10,100,1000,3000]),['0','10','100','1,000','3,000'])
ax.set_xlabel('Distance from continent (km; log(1 + distance) scale)')
ax.set_ylabel('Reproduction with added pollen /\nnatural pollen (geometric ratio)')
ax.set_ylim(.94,max(np.exp(pred+q*se))*1.06)
ax.text(.02,.95,'Model prediction and 95% CI',transform=ax.transAxes,va='top',fontsize=8.4,color=dark)
ax.text(.02,.83,'○ Adjusted means of observed cells (5 bins)',transform=ax.transAxes,va='top',fontsize=8.4,color=dark)
ax.text(.99,.025,'1 = no pollen-addition benefit',transform=ax.transAxes,ha='right',va='bottom',fontsize=8,color=gray)
f.text(.03,.97,'(a) Reproductive constraint increases with isolation',weight='bold',fontsize=11)
f.text(.03,.93,'1,408 measurement cells · 919 publications',fontsize=9)
f.text(.03,.515,'(b) Both functional responses correspond to weaker pollen limitation',weight='bold',fontsize=11)
xs=np.linspace(0,1,101)
for k,(_,r) in enumerate(h.iterrows()):
 c=teal if k==0 else ochre
 a2=f.add_axes([.14+.43*k,.20,.36,.24])
 beta=r.estimate; q=t.ppf(.975,int(r.n_publications)-1)
 rr=np.exp(beta*xs);lo=np.exp((beta-q*r.se)*xs);hi=np.exp((beta+q*r.se)*xs)
 a2.fill_between(xs,lo,hi,color=c,alpha=.17,lw=0)
 a2.plot(xs,rr,color=c,lw=2.4)
 a2.axhline(1,ls='--',color=gray,lw=.8)
 a2.set_xlim(0,1);a2.set_ylim(.53,1.06);a2.set_xticks([0,.5,1],['0\nLow','.5','1\nHigh'])
 a2.set_yticks([.6,.8,1])
 if k==0:a2.set_ylabel('Pollen-addition ratio\nrelative to score = 0')
 else:a2.tick_params(labelleft=False)
 a2.set_xlabel('Direct trait score (0–1)',labelpad=2)
 a2.set_title(('Reproductive assurance' if k==0 else 'Floral accessibility')+f'\n{int(r.n_species)} species · {int(r.n_publications)} publications',color=c,fontsize=9.5,pad=6)
 a2.text(.94,.69,f'{rr[-1]:.2f}×',transform=a2.transAxes,ha='right',va='top',color=c,weight='bold',fontsize=12)
f.text(.03,.035,'Panel b: model-based relative contrasts, not observed endpoint means. Separate samples.\nShading: pointwise 95% publication-cluster t intervals; no test of equal effects.',fontsize=8.4)
f.savefig(a.out/'Figure_2_intuitive_candidate.pdf')
f.savefig(a.out/'Figure_2_intuitive_candidate.png',dpi=220)
print('Verified primary H3a model:',b[j],np.sqrt(cov[j,j]));print(pd.DataFrame(bins).to_string(index=False))
