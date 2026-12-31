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
# FIGURE 4: exact original paired island roster; absolute prevalence.
f=figure(161);title(f,.04,.975,'(a) Radial symmetry responds differently within each tube-depth class')
f.text(.04,.933,'257 tropical islands, 718 paired-trait species',fontsize=9)
ax=f.add_axes([.16,.64,.80,.24])
for pp,c,lab in zip(D['F4'][:2],[TEAL,OCHRE],['Deep tubes','Shallow / open tubes']):
 line(ax,pp,c);ax.plot([],[],c=c,label=lab)
distance(ax,(0,8.55),(0,10,100,1000,3000));ax.set_ylim(50,100);ax.set_ylabel('Radial flowers (%)');ax.legend(frameon=False,loc='center left',fontsize=8.6)
# Direct matched difference rather than comparing two marginal significance tests.
title(f,.04,.565,'(b) The gap in radial prevalence narrows with isolation')
ax=f.add_axes([.16,.345,.80,.16]);line(ax,D['F4'][2],BLUE)
distance(ax,(0,8.55),(0,10,100,1000,3000));ax.set_ylim(-40,0);ax.axhline(0,c=GRAY,ls='--',lw=.7)
ax.set_ylabel('Deep minus shallow\n(percentage points)');ax.set_xlabel('Distance from continent (km; log(1 + distance) axis)')
title(f,.04,.255,'(c) The positive paired slope persists after reproductive conditioning')
ax=f.add_axes([.43,.115,.53,.11])
rr=pd.read_csv(A/'Table_S8c_depth_specific_components.csv')
for i,(sc,label) in enumerate([('SC','Carrier SC (188 islands)'),('autonomy','Carrier autonomy (106 islands)')]):
 row=rr[(rr.roster=='pair_carriers')&(rr.score==sc)&(rr.metric=='deep_minus_shallow')]
 if row.empty:
  row=rr[(rr.roster=='pair_carriers')&(rr.islands==[188,106][i])&(rr.metric=='deep_minus_shallow')]
 q=row.iloc[0]; fac=100*np.log(10);ax.errorbar(q.beta*fac,1-i,xerr=[[fac*(q.beta-q.ci_low)],[fac*(q.ci_high-q.beta)]],fmt='o',c=BLUE,capsize=2)
 ax.text(-.035,1-i,label,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=8.3)
ax.set_ylim(-.55,1.55);ax.set_yticks([]);ax.set_xlim(0,10);ax.set_xlabel('Paired slope per tenfold (1 + distance), pp',fontsize=8.5);ax.grid(axis='x',alpha=.2)
f.text(.04,.014,'Circles: equal-island bin means (a,b); curves and solid intervals: adjusted fits, 95% spatial-cluster CI.',fontsize=8.1)
save(f,4)
# FIGURE 5: exact matched island roster; real richness and floral prevalence.
f=figure(151);title(f,.04,.975,'(a) Native bee richness declines as islands become more isolated')
ax=f.add_axes([.145,.62,.81,.275])
H=D['H4']
for region,col,lab in [('northern_midlatitude',BLUE,'Northern midlatitudes'),('tropical',TEAL,'Tropics')]:
 p=next(v for v in H if v['region']==region and not v['sc']);line(ax,p['upstream'],col);ax.plot([],[],c=col,label=f'{lab} ({p["n"]} islands)')
distance(ax,(0,8.55),(0,10,100,1000,3000));ax.set_ylim(.5,2.45);ax.set_yticks(np.log10(np.array([3,9,29,99,199])+1),['3','9','29','99','199']);ax.set_ylabel('Native bee richness\n(log scale of richness + 1)');ax.set_xlabel('Distance from continent (km)');ax.legend(frameon=False,fontsize=8.5,loc='upper right')
title(f,.04,.515,'(b) Fewer bees correspond to more shallow/open flowers in northern midlatitudes')
for i,(r,col,lab) in enumerate([('northern_midlatitude',BLUE,'Northern midlatitudes'),('tropical',TEAL,'Tropics')]):
 ax=f.add_axes([.145+.43*i,.16,.35,.25])
 p=next(z for z in H if z['region']==r and not z['sc']);q=next(z for z in H if z['region']==r and z['sc']);line(ax,p,GRAY,'--',False);line(ax,q,col)
 ax.set_title(lab+f'\n{q["n"]} islands',fontsize=9,pad=5);ax.set_ylim(35,75);ax.set_xlim(.2,2.65);ax.set_xticks(np.log10(np.array([3,9,29,99,299])+1),['3','9','29','99','299']);ax.set_xlabel('Native bee richness')
 if i==0:ax.set_ylabel('Shallow / open flowers (%)')
 else:ax.tick_params(labelleft=False)
f.text(.04,.065,'Circles: observed island-bin means. Solid: SC-adjusted; dashed: without SC adjustment (b).',fontsize=8.4)
f.text(.04,.033,'Ribbons: pointwise 95% spatial-cluster CI. The direct regional difference is unsupported.',fontsize=8.4)
save(f,5)
