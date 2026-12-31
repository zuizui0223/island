"""Render response-scale Article A figure candidates from archived aggregate model display values."""
from pathlib import Path
import numpy as np,pandas as pd,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Ellipse
from scipy.stats import t
import fitz
P=Path('final_figures');A=Path('old_package/AGGREGATE_RESULTS');O=P/'MAIN_FIGURES';O.mkdir(exist_ok=True)
D=json.loads((P/'response_predictions.json').read_text())
plt.rcParams.update({'font.family':'Liberation Sans','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'text.color':'#24343b','axes.labelcolor':'#24343b','xtick.color':'#24343b','ytick.color':'#24343b','savefig.facecolor':'white'})
BLUE='#426783';TEAL='#137e75';OCHRE='#b66c20';GRAY='#7c858b';DARK='#24343b'
REG=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical'];LAB=['Northern\nmidlatitudes','Northern\nhigh latitudes','Tropics','Southern\nextratropics']
def figure(h):return plt.figure(figsize=(175/25.4,h/25.4))
def save(f,n):
 f.savefig(O/f'Figure_{n}.pdf',dpi=400)
 f.savefig(O/f'Figure_{n}.png',dpi=240)
 plt.close(f)
def title(f,x,y,s):f.text(x,y,s,weight='bold',fontsize=10.5,va='top')
def line(ax,p,c,ls='-',scatter=True):
 x=np.array(p['x']);ax.fill_between(x,p['lo'],p['hi'],color=c,alpha=.15,lw=0)
 ax.plot(x,p['y'],c=c,lw=1.8,ls=ls)
 if scatter:
  b=p['bins'];ax.scatter([z['x'] for z in b],[z['y'] for z in b],s=16,facecolor='white',edgecolor=c,lw=.85,zorder=5)
def distance(ax,lim=(0,8.55),ticks=(0,10,100,1000)):
 ax.set_xlim(*lim);ax.set_xticks(np.log1p(ticks),[f'{v:,}' for v in ticks]);ax.grid(axis='y',color='#e6e9e9',lw=.5)
def flower(ax,x,y,c,kind):
 # Non-species schematic: gently curved corolla profile, reproductive organs.
 xx=np.linspace(-1,1,50);yy=(.18 if kind=='open' else .5)*(xx**2-1)
 ax.plot(x+.56*xx,y+yy,c=c,lw=2)
 ax.plot([x,x],[y-.05,y+.26],c=DARK,lw=1.4);ax.add_patch(Ellipse((x,y+.27),.14,.05,fc=DARK))
 for dx in [-.14,.14]:
  ax.plot([x+dx,x+dx],[y-.12,y+.12],c=c,lw=1.15);ax.add_patch(Ellipse((x+dx,y+.12),.09,.1,fc=c))
# FIGURE 1: more compact layout, exact geographical maps retained as clipped prior assets.
f=figure(127);title(f,.04,.97,'(a) One constraint, two non-exclusive responses')
ax=f.add_axes([.04,.52,.92,.38]);ax.set_xlim(0,10);ax.set_ylim(0,4);ax.axis('off')
ax.add_patch(FancyBboxPatch((2.65,3.15),4.7,.7,boxstyle='round,pad=.05,rounding_size=.12',fc='#edf1f3',ec='none'))
ax.text(5,3.5,'Reproduction limited by pollen receipt',ha='center',va='center',weight='bold',fontsize=10)
for x,col,title1,s in [(2.5,TEAL,'Reproductive assurance','Depend less on pollen delivery'),(7.5,OCHRE,'Floral accessibility','Permit access by more visitors')]:
 ax.annotate('',xy=(x,2.75),xytext=(5,3.12),arrowprops=dict(arrowstyle='-|>',color='#859298',lw=1.1,ls='--'))
 ax.add_patch(FancyBboxPatch((x-2.35,.20),4.7,2.48,boxstyle='round,pad=.03,rounding_size=.10',fc=('#e8f4f1' if x<5 else '#fcf2e8'),ec='none'))
 ax.text(x,2.38,title1,color=col,weight='bold',ha='center',fontsize=11)
 flower(ax,x,1.42,col,'open')
 if x<5:ax.annotate('',xy=(x,1.70),xytext=(x-.16,1.54),arrowprops=dict(arrowstyle='->',connectionstyle='arc3,rad=-.95',color=col,lw=1.3))
 else:
  for q in [-.55,.55]:ax.annotate('',xy=(x+q*.25,1.67),xytext=(x+q,2.0),arrowprops=dict(arrowstyle='->',color=col,lw=1.2))
 ax.text(x,.55,s,ha='center',fontsize=8.8)
f.text(.50,.505,'Alternative functional associations, not inferred transitions.',ha='center',fontsize=8.5)
old=fitz.open('old_package/MAIN_FIGURES/Figure_1.pdf');pg=old[0];w,h=pg.rect.width,pg.rect.height
for j,(bounds,heading) in enumerate([((.070,.105,.639,.40),'(b) Island floras'),((.070,.435,.639,.73),'(c) Pollen-addition sites')]):
 x0,y0,x1,y1=bounds;pix=pg.get_pixmap(matrix=fitz.Matrix(3,3),clip=fitz.Rect(x0*w,y0*h,x1*w,y1*h),alpha=False)
 img=np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,3)
 left=.035+.49*j
 title(f,left,.465,heading)
 ax2=f.add_axes([left,.165,.45,.255]);ax2.imshow(img);ax2.axis('off')
 if j==0:
  f.text(left+.225,.145,'4,379 analysed floras',weight='bold',ha='center',fontsize=10)
  f.text(left+.225,.11,'8,264 geographic units shown',ha='center',fontsize=8.5)
  f.text(left+.225,.082,'106,295 trait-database species',ha='center',fontsize=8.5)
 else:
  f.text(left+.225,.145,'1,248 sites · 2,969 records',weight='bold',ha='center',fontsize=10)
  f.text(left+.225,.11,'996 continental · 252 positive-distance',ha='center',fontsize=8.5)
  f.text(left+.225,.082,'919 publications',ha='center',fontsize=8.5)
for i,(c,lab) in enumerate(zip(['#426c9e','#795b96','#15776e','#b16b24'],['N. midlat.','N. high lat.','Tropics','S. extratrop.'])):
 f.text(.038+i*.115,.032,'●',color=c,fontsize=8.5);f.text(.054+i*.115,.032,lab,fontsize=7.8)
f.text(.54,.032,'●',color=GRAY,fontsize=8.5);f.text(.559,.032,'Continental',fontsize=8)
f.text(.715,.032,'▲',color=OCHRE,fontsize=8.5);f.text(.735,.032,'Positive distance',fontsize=8)
save(f,1)
# FIGURE 2: exact H3a and H3b, same biological response ratio.
d=pd.read_csv('visual/h3_corrected_measurement_cells.csv.gz');w=d.analysis_weight.to_numpy();y=d.PL_Effect_Size.to_numpy();z=d.z_log1p_distance_to_major_continent_km.to_numpy();lx=d.log1p_distance_to_major_continent_km.to_numpy()
cols=[np.ones(len(d)),*[(d.analysis_regime==k).to_numpy(float) for k in REG[1:] if (d.analysis_regime==k).any()]];j=len(cols);cols.append(z)
for k in ['PL_Effect_Size_Type1','PL_Effect_Size_Type2','Constant_added','Level_of_Supplementation']:
 tval=d[k].fillna('').astype(str)
 for level in sorted(tval.unique())[1:]:cols.append(tval.eq(level).to_numpy(float))
X=np.column_stack(cols);H=np.linalg.inv(X.T@(w[:,None]*X));b=H@X.T@(w*y);e=y-X@b;g=d.study_key.to_numpy();u=np.array([X[g==k].T@(w[g==k]*e[g==k]) for k in np.unique(g)]);G=len(u);n,k=X.shape
V=H@u.T@u@H*G/(G-1)*(n-1)/(n-k)
assert np.isclose(b[j],.09191043596699681) and np.isclose(np.sqrt(V[j,j]),.0380631415253924)
base=np.average(X,axis=0,weights=w);base[j]=0
xx=np.linspace(lx.min(),lx.max(),100);M=np.tile(base,(len(xx),1));M[:,j]=(xx-lx.mean())/lx.std();pred=M@b;se=np.sqrt(np.einsum('ij,jk,ik->i',M,V,M));q=t.ppf(.975,G-1)
adj=y-(X@b-(base@b+b[j]*z));bins=[]
grp=np.zeros(n,int);grp[lx>0]=np.searchsorted(np.quantile(lx[lx>0],[.25,.5,.75]),lx[lx>0],side='right')+1
for k in range(5):
 m=grp==k;bins.append({'x':np.average(lx[m],weights=w[m]),'y':np.exp(np.average(adj[m],weights=w[m])),'n':int(m.sum())})
p={'x':xx,'y':np.exp(pred),'lo':np.exp(pred-q*se),'hi':np.exp(pred+q*se),'bins':bins}
f=figure(150);title(f,.04,.97,'(a) Reproductive constraint increases with isolation')
f.text(.04,.93,'1,408 measurement cells · 919 publications',fontsize=9)
ax=f.add_axes([.145,.62,.81,.26]);line(ax,p,BLUE);distance(ax,(0,8.4),(0,10,100,1000,3000));ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_ylim(.92,3.05);ax.set_ylabel('Pollen added / natural\nreproduction (ratio)');ax.set_xlabel('Distance from continent (km; log(1 + distance) axis)')
ax.text(.02,.95,'Lines: adjusted predictions ± 95% CI',transform=ax.transAxes,va='top',fontsize=8.5);ax.text(.02,.84,'Open circles: adjusted observed bin means',transform=ax.transAxes,va='top',fontsize=8.5)
title(f,.04,.51,'(b) Both responses correspond to lower pollen limitation')
for i,(z,c,name) in enumerate(zip(D['H3b'],[TEAL,OCHRE],['Reproductive assurance','Floral accessibility'])):
 ax=f.add_axes([.145+.43*i,.16,.35,.25]);line(ax,z,c);ax.set_xlim(-.03,1.03);ax.set_ylim(.92,2.3);ax.set_xticks([0,.5,1],['0\nLow','.5','1\nHigh'])
 ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_title(f'{name}\n{z["n_species"]} species · {z["blocks"]} publications',color=c,fontsize=9.3,pad=5);ax.set_xlabel('Direct trait score (0–1)')
 if i==0:ax.set_ylabel('Pollen added / natural\nreproduction (ratio)')
 else:ax.tick_params(labelleft=False)
f.text(.04,.04,'Pointwise publication-cluster intervals; separate species samples in (b).\nA ratio of 1 indicates no advantage from adding pollen.',fontsize=8.5)
save(f,2)
# FIGURE 3: four regions × two functional levels. Actual equal-island bins, model conditional at means.
f=figure(177);title(f,.04,.98,'(a) Self-compatibility increases with isolation in all four regions')
for i,(r,lab) in enumerate(zip(REG,LAB)):
 p=next(v for v in D['H1'] if v['region']==r)
 ax=f.add_axes([.14+.21*i,.61,.18,.25]);line(ax,p,TEAL)
 distance(ax,(0,8.5),(0,10,1000));ax.set_ylim(60,100);ax.set_yticks([60,80,100]);ax.set_title(lab+f'\n{p["n"]:,} islands',fontsize=8.7,pad=4)
 if i==0:ax.set_ylabel('Self-compatible\nspecies (%)')
 else:ax.tick_params(labelleft=False)
f.text(.545,.565,'Distance from continent (km)',ha='center',fontsize=9)
title(f,.04,.51,'(b) The strength of the two responses varies geographically')
for i,(r,lab) in enumerate(zip(REG,LAB)):
 ax=f.add_axes([.14+.21*i,.15,.18,.25]);p1=next(v for v in D['H2'] if v['region']==r and v['response']=='selfing_core');p2=next(v for v in D['H2'] if v['region']==r and v['response']=='generalized_accessible')
 line(ax,p1,TEAL); line(ax,p2,OCHRE)
 distance(ax,(0,8.5),(0,10,1000));ax.set_ylim(-.4,1.0);ax.set_yticks([-.4,0,.4,.8]);ax.axhline(0,c=GRAY,ls=':',lw=.6)
 ax.set_title(f'{p1["n"]:,} / {p2["n"]:,} islands',fontsize=8.3,pad=4)
 if i==0:ax.set_ylabel('Trait concordance\n(raw score −1 to 1)')
 else:ax.tick_params(labelleft=False)
f.text(.545,.105,'Distance from continent (km)',ha='center',fontsize=9)
f.text(.04,.060,'●',color=TEAL);f.text(.06,.060,'Reproductive assurance',fontsize=8.6)
f.text(.48,.060,'●',color=OCHRE);f.text(.50,.060,'Accessibility | reproductive assurance',fontsize=8.6)
f.text(.04,.025,'Circles: observed island bin means; curves: covariate-adjusted fits, 5th–95th percentile distance.',fontsize=8.2)
save(f,3)
# FIGURE 4: original fixed slopes expressed as relative percentage-point change.
# The original single-state roster was not exactly restored. No absolute prediction or observed dots claimed.
f=figure(112);title(f,.04,.96,'(a) Radial symmetry responds differently within the two depth classes')
f.text(.04,.905,'257 tropical islands · 718 paired-trait species',fontsize=9)
ax=f.add_axes([.16,.38,.80,.40]);r=pd.read_csv(A/'Table_S8c_depth_specific_components.csv').query("roster=='none'")
xx=np.linspace(0,np.log(10),80)
for metric,c,lab in [('radial_given_deep',TEAL,'Deep tubes'),('radial_given_shallow_open',OCHRE,'Shallow / open tubes')]:
 q=r[r.metric.eq(metric)].iloc[0];ax.fill_between(xx,100*xx*q.ci_low,100*xx*q.ci_high,color=c,alpha=.16);ax.plot(xx,100*xx*q.beta,c=c,lw=2,label=lab)
ax.set_xticks(np.log([1,2,5,10]),['1×','2×','5×','10×']);ax.set_xlabel('Multiplication of (1 + distance in km)');ax.set_ylabel('Predicted change in radial\nprevalence (percentage points)');ax.axhline(0,c=GRAY,ls='--',lw=.8);ax.legend(frameon=False,loc='upper left',fontsize=8.8);ax.grid(axis='y',alpha=.18)
ax.annotate('+4.6 pp',xy=(np.log(10),4.58),xytext=(-5,4),textcoords='offset points',ha='right',va='bottom',color=TEAL,weight='bold')
ax.annotate('−1.8 pp',xy=(np.log(10),-1.78),xytext=(-5,-4),textcoords='offset points',ha='right',va='top',color=OCHRE,weight='bold')
title(f,.04,.23,'(b) The positive paired contrast persists after reproductive conditioning')
f.text(.04,.175,'Carrier self-compatibility: +5.7 pp per tenfold contrast (188 islands)',fontsize=9)
f.text(.04,.125,'Carrier autonomy: +4.8 pp per tenfold contrast (106 islands)',fontsize=9)
f.text(.04,.045,'Relative model contrasts from the frozen slopes; no absolute prevalence or observed points implied.\nHigh-only and unsupported regional contrast remain in Appendix S8.',fontsize=8.3)
save(f,4)
# FIGURE 5: original matched association in biological units; conditional change in prevalence.
f=figure(133);title(f,.04,.97,'(a) Native bee richness declines as islands become more isolated')
f.text(.04,.925,'Original matched depth cohorts; not an independent test of the source study',fontsize=8.6)
ax=f.add_axes([.145,.62,.81,.25])
H=json.loads((A/'H4_MATCHED_LINK_PANELS.json').read_text())['panels'];h=[q for q in H if q['spec']=='primary'];xx=np.linspace(0,np.log(10),80)
for reg,col,lab in [('northern_midlatitude',BLUE,'Northern midlatitudes'),('tropical',TEAL,'Tropics')]:
 q=next(z for z in h if z['region']==reg and not z['sc_conditioned']);b=q['upstream'];x=xx/q['distance_sd'];ax.fill_between(xx,10**(x*b['interval'][0]),10**(x*b['interval'][1]),color=col,alpha=.13);ax.plot(xx,10**(x*b['beta']),c=col,lw=1.8,label=f'{lab} ({q["n"]} islands)')
ax.axhline(1,c=GRAY,ls='--',lw=.8);ax.set_xticks(np.log([1,2,5,10]),['1×','2×','5×','10×']);ax.set_xlabel('Multiplication of (1 + distance in km)');ax.set_ylabel('Predicted (bee richness + 1)\nrelative to baseline');ax.legend(frameon=False,fontsize=8.4,loc='lower left');ax.set_ylim(.25,1.07)
title(f,.04,.50,'(b) Fewer bees correspond to more shallow/open flowers in northern midlatitudes')
for i,(r,col,lab) in enumerate([('northern_midlatitude',BLUE,'Northern midlatitudes'),('tropical',TEAL,'Tropics')]):
 ax=f.add_axes([.145+.43*i,.15,.35,.25]);xs=np.linspace(0,1,80)
 for sc,ls,cc in [(False,'--',GRAY),(True,'-',col)]:
  q=next(z for z in h if z['region']==r and z['sc_conditioned']==sc);b=q['bee_given_distance']; 
  ax.fill_between(xs,100*xs*b['interval'][0],100*xs*b['interval'][1],color=cc,alpha=.12);ax.plot(xs,100*xs*b['beta'],color=cc,ls=ls,lw=1.8)
 ax.axhline(0,c=GRAY,lw=.7,ls=':');ax.set_title(lab+f'\n{q["n"]} islands',fontsize=9,pad=5);ax.set_ylim(-8.2,6.2);ax.set_xticks(np.log10([1,2,5,10]),['1×','2×','5×','10×']);ax.set_xlabel('Multiplication of (bee richness + 1)')
 if i==0:ax.set_ylabel('Change in shallow/open\nprevalence (percentage points)')
 else:ax.tick_params(labelleft=False)
f.text(.04,.055,'Dashed: without SC adjustment. Solid: with SC adjustment. Pointwise spatial-cluster intervals.',fontsize=8.4)
f.text(.04,.025,'Relative contrasts from original models; direct regional difference unsupported.',fontsize=8.4)
save(f,5)
# Separate data-recovery diagnostic figures: not primary results / not manuscript replacement.
if 'F4_recovery_sensitivity' in D:
 f=figure(92);title(f,.04,.96,'Recovery sensitivity only — not original Figure 4 roster')
 f.text(.04,.89,'Archived reconciled release: 255 islands · 713 species',fontsize=9)
 ax=f.add_axes([.15,.18,.80,.56])
 for p,c in zip(D['F4_recovery_sensitivity'],[TEAL,OCHRE]):line(ax,p,c)
 ax.set_ylabel('Radial flowers (%)');distance(ax);ax.set_xlabel('Distance from continent (km)')
 ax.plot([],[],c=TEAL,label='Deep');ax.plot([],[],c=OCHRE,label='Shallow/open');ax.legend(frameon=False)
 f.savefig(P/'Fig4_recovery_sensitivity.pdf');plt.close(f)
if (P/'H4_sensitivity_predictions.json').exists():
 f=figure(90);title(f,.04,.96,'Recovery sensitivity only — not original Figure 5 roster')
 f.text(.04,.89,'Public bee match + archived reconciled plant release, SC-adjusted',fontsize=9)
 h=json.loads((P/'H4_sensitivity_predictions.json').read_text())
 for i,(r,c,lab) in enumerate([('northern_midlatitude',BLUE,'Northern midlatitudes'),('tropical',TEAL,'Tropics')]):
  p=next(z for z in h if z['region']==r and z['sc']);ax=f.add_axes([.15+.42*i,.18,.35,.54]);line(ax,p,c);ax.set_title(f'{lab}\n{p["n"]} islands',fontsize=9);ax.set_ylim(35,75);ax.set_xticks([0,1,2,3],['0','9','99','999']);ax.set_xlabel('Native bee richness')
  if i==0:ax.set_ylabel('Shallow/open flowers (%)')
  else:ax.tick_params(labelleft=False)
 f.savefig(P/'Fig5_recovery_sensitivity.pdf');plt.close(f)
