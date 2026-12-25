"""Render response-scale Article A figure candidates from archived aggregate model display values."""
from pathlib import Path
import numpy as np,pandas as pd,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Ellipse
from scipy.stats import t
P=Path(__file__).resolve().parent;A=P;O=P/'MAIN_FIGURES';O.mkdir(exist_ok=True)
D=json.loads((P/'response_predictions.json').read_text())
plt.rcParams.update({'font.family':'Liberation Serif','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'text.color':'#24343b','axes.labelcolor':'#24343b','xtick.color':'#24343b','ytick.color':'#24343b','savefig.facecolor':'white'})
BLUE='#426783';TEAL='#137e75';OCHRE='#b66c20';GRAY='#7c858b';DARK='#24343b';PURPLE='#80658e'
REG=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical'];LAB=['Northern\nmidlatitudes','Northern\nhigh latitudes','Tropics','Southern\nextratropics']
def figure(h):return plt.figure(figsize=(175/25.4,h/25.4))
def save(f,n):
 f.savefig(O/f'Figure_{n}.pdf',dpi=400)
 f.savefig(O/f'Figure_{n}.png',dpi=400)
 plt.close(f)
def title(f,x,y,s):f.text(x,y,s,weight='bold',fontsize=10.5,va='top')
def line(ax,p,c,ls='-',scatter=True):
 x=np.array(p['x']);ax.fill_between(x,p['lo'],p['hi'],color=c,alpha=.15,lw=0)
 ax.plot(x,p['y'],c=c,lw=1.8,ls=ls)
 if scatter:
  b=p['bins'];ax.scatter([z['x'] for z in b],[z['y'] for z in b],s=16,facecolor='white',edgecolor=c,lw=.85,zorder=5)
def distance(ax,lim=(0,8.55),ticks=(0,10,100,1000)):
 ax.set_xlim(*lim);ax.set_xticks(np.log1p(ticks),[f'{v:,}'.replace(',', ' ') for v in ticks]);ax.grid(axis='y',color='#e6e9e9',lw=.5)
def flower(ax,x,y,c,kind):
 # Non-species schematic: gently curved corolla profile, reproductive organs.
 xx=np.linspace(-1,1,50);yy=(.18 if kind=='open' else .5)*(xx**2-1)
 ax.plot(x+.56*xx,y+yy,c=c,lw=2)
 ax.plot([x,x],[y-.05,y+.26],c=DARK,lw=1.4);ax.add_patch(Ellipse((x,y+.27),.14,.05,fc=DARK))
 for dx in [-.14,.14]:
  ax.plot([x+dx,x+dx],[y-.12,y+.12],c=c,lw=1.15);ax.add_patch(Ellipse((x+dx,y+.12),.09,.1,fc=c))

f=figure(127);title(f,.04,.97,'(a) One constraint, two non-exclusive responses')
ax=f.add_axes([.04,.52,.92,.38]);ax.set_xlim(0,10);ax.set_ylim(0,4);ax.axis('off')
ax.add_patch(FancyBboxPatch((2.65,3.15),4.7,.7,boxstyle='round,pad=.05,rounding_size=.12',fc='#edf1f3',ec='none'))
ax.text(5,3.5,'Reproduction limited by pollen receipt',ha='center',va='center',weight='bold',fontsize=10)
for x,col,title1,s in [(2.5,TEAL,'Reproductive assurance','Depend less on pollen delivery'),(7.5,OCHRE,'Floral accessibility','Permit access by more visitors')]:
 ax.annotate('',xy=(x,2.75),xytext=(5,3.12),arrowprops=dict(arrowstyle='-|>',color='#859298',lw=1.1,ls='--'))
 ax.add_patch(FancyBboxPatch((x-2.35,.20),4.7,2.48,boxstyle='round,pad=.03,rounding_size=.10',fc=('#e8f4f1' if x<5 else '#fcf2e8'),ec='none'))
 ax.text(x,2.38,title1,color=col,weight='bold',ha='center',fontsize=11)
 flower(ax,x,1.42,col,'deep' if x<5 else 'open')
 if x<5:ax.annotate('',xy=(x,1.70),xytext=(x-.16,1.54),arrowprops=dict(arrowstyle='->',connectionstyle='arc3,rad=-.95',color=col,lw=1.3))
 else:
  for q in [-.55,.55]:ax.add_patch(Ellipse((x+q,2.0),.23,.13,facecolor=col,alpha=.65,edgecolor='none'))
  for q in [-.55,.55]:ax.annotate('',xy=(x+q*.25,1.67),xytext=(x+q,2.0),arrowprops=dict(arrowstyle='->',color=col,lw=1.2))
 ax.text(x,.55,s,ha='center',fontsize=8.8)
f.text(.50,.505,'Alternative functional associations, not inferred transitions.',ha='center',fontsize=8.5)
for j,heading in enumerate(['(b) Island floras','(c) Pollen-addition sites']):
 img=plt.imread(P/f'map_{j+1}.png')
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

from matplotlib.lines import Line2D
def reg_title(ax,i,n,extra=''):
 ax.set_title(['Northern midlatitudes','Northern high latitudes','Tropics','Southern extratropics'][i]+f'  ·  {n:,}'.replace(',', ' ')+' islands'+extra,fontsize=9,pad=5)
 ax.text(-.13,1.08,'('+chr(97+i)+')',transform=ax.transAxes,fontstyle='italic',fontsize=9,weight='bold')
def common(f,label):
 f.text(.52,.075,label,ha='center',fontsize=9)
def grids(h=116):
 f,axs=plt.subplots(2,2,figsize=(175/25.4,h/25.4),sharex=True,sharey=True)
 f.subplots_adjust(left=.13,right=.965,bottom=.16,top=.87,wspace=.20,hspace=.54)
 return f,axs.flatten()
def legend(f,items,y=.015):
 f.legend(handles=items,loc='lower center',bbox_to_anchor=(.53,y),ncol=len(items),frameon=False,fontsize=8.3,handlelength=2,columnspacing=1.3)
def key(c,label,ls='-'):return Line2D([0],[0],color=c,ls=ls,lw=1.6,label=label)
def obs():return Line2D([0],[0],marker='o',color=GRAY,ls='',markerfacecolor='white',markersize=4,label='Observed bin means')
f,axs=grids()
for i,(r,ax) in enumerate(zip(REG,axs)):
 p=next(v for v in D['H1'] if v['region']==r)
 line(ax,p,TEAL);distance(ax,(0,8.5),(0,10,100,1000));ax.set_ylim(60,100);ax.set_yticks([60,70,80,90,100]);reg_title(ax,i,p['n'])
 ax.text(.98,.05,f"P = {p['p']:.3f}",ha='right',va='bottom',transform=ax.transAxes,fontsize=8)
 if i%2==0:ax.set_ylabel('Self-compatible species (%)')
common(f,'Distance from continent (km)');legend(f,[obs(),key(TEAL,'Adjusted prediction (95% CI)')])
save(f,2)
f,axs=grids(125)
for i,(r,ax) in enumerate(zip(REG,axs)):
 p=next(v for v in D['H2'] if v['region']==r and v['response']=='selfing_core')
 q=next(v for v in D['H2'] if v['region']==r and v['response']=='generalized_accessible')
 line(ax,p,TEAL,'--');line(ax,q,OCHRE);distance(ax,(0,8.5),(0,10,100,1000));ax.set_ylim(-.4,1);ax.set_yticks([-.4,0,.4,.8]);ax.axhline(0,c=GRAY,lw=.65,ls=':')
 reg_title(ax,i,q['n'], f'\nAccessibility q = {q["q"]:.3f}')
 if i%2==0:ax.set_ylabel('Trait concordance (−1 to 1)')
common(f,'Distance from continent (km)')
legend(f,[key(TEAL,'Reproductive assurance','--'),key(OCHRE,'Accessibility, assurance-adjusted'),obs()],.005)
save(f,3)

f=figure(161);title(f,.04,.975,'(a) Radial symmetry responds differently within each tube-depth class')
f.text(.04,.933,'257 tropical islands, 718 paired-trait species',fontsize=9)
ax=f.add_axes([.16,.64,.80,.24])
for pp,c,lab in zip(D['F4'][:2],[BLUE,GRAY],['Deep tubes','Shallow / open tubes']):
 line(ax,pp,c,'-' if c==BLUE else '--');ax.plot([],[],c=c,ls='-' if c==BLUE else '--',label=lab)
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

p=json.loads((P/'h3a_display.json').read_text())
f=figure(153)
title(f,.04,.975,'(a) Pollen limitation and island isolation')
ax=f.add_axes([.145,.63,.81,.26]);line(ax,p,BLUE);distance(ax,(0,8.4),(0,10,100,1000,3000));ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_ylim(.92,3.05);ax.set_ylabel('Pollen added / natural\nreproduction (ratio)');ax.set_xlabel('Distance from continent (km)')
ax.text(.02,.94,'1 408 measurement cells · 919 publications',transform=ax.transAxes,va='top',fontsize=8.5);ax.text(.02,.84,'P = 0.01594',transform=ax.transAxes,va='top',fontsize=8.5)
for i,(z,c,name) in enumerate(zip(D['H3b'],[TEAL,OCHRE],['Reproductive assurance','Floral accessibility'])):
 ax=f.add_axes([.145+.43*i,.17,.35,.24]);line(ax,z,c);ax.set_xlim(-.03,1.03);ax.set_ylim(.92,2.3);ax.set_xticks([0,.5,1],['0','0.5','1'])
 for b in z['bins']:ax.annotate(str(b['n']),(b['x'],b['y']),xytext=(4 if b['x']<.5 else -4,8),textcoords='offset points',ha='left' if b['x']<.5 else 'right',fontsize=7.5,color=c)
 ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_title(f'({chr(98+i)}) {name}\n{z["n_species"]} species · {z["blocks"]} publications\nβ = {z["beta"]:.3f}, P = {z["p"]:.5f}',color=c,fontsize=9,pad=5);ax.set_xlabel('Direct trait score (0–1)')
 if i==0:ax.set_ylabel('Pollen added / natural\nreproduction (ratio)')
 else:ax.tick_params(labelleft=False)
f.text(.04,.035,'Circles: nuisance-adjusted observed bin means; curves: adjusted model predictions.\nNumbers beside points in (b,c): measurement cells. Ratio 1: no gain from extra pollen.',fontsize=8.2)
save(f,5)
f=figure(94);H=D['H4']
for i,(r,lab) in enumerate([('northern_midlatitude','Northern midlatitudes'),('tropical','Tropics')]):
 ax=f.add_axes([.145+.43*i,.24,.35,.53])
 p=next(z for z in H if z['region']==r and not z['sc']);q=next(z for z in H if z['region']==r and z['sc']);line(ax,p,GRAY,'--',False);line(ax,q,OCHRE)
 ax.set_title(f'({chr(97+i)}) {lab}\n{q["n"]} islands · Holm P = '+('0.049' if i==0 else '1.00'),fontsize=9,pad=6);ax.set_ylim(35,75);ax.set_xlim(.2,2.65);ax.set_xticks(np.log10(np.array([3,10,30,100,300])+1),['3','10','30','100','300']);ax.set_xlabel('Native bee richness');ax.grid(axis='y',color='#e6e9e9',lw=.5)
 if i==0:ax.set_ylabel('Shallow / open flowers (%)')
 else:ax.tick_params(labelleft=False)
legend(f,[obs(),key(OCHRE,'SC-adjusted'),key(GRAY,'Without SC adjustment','--')],.06)
f.text(.52,.025,'Both fits adjust for distance and other covariates; ribbons: 95% CI.',ha='center',fontsize=8.2)
save(f,6)
