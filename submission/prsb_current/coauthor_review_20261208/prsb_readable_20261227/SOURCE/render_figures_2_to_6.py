"""Render response-scale Article A figure candidates from archived aggregate model display values."""
from pathlib import Path
import numpy as np,pandas as pd,json,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch,Ellipse
from scipy.stats import t
P=Path(__file__).resolve().parent;A=P;O=P/'generated_figures';O.mkdir(exist_ok=True)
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

from matplotlib.lines import Line2D
def reg_title(ax,i,n,extra=''):
 ax.set_title(['Northern midlatitudes','Northern high latitudes','Tropics','Southern extratropics'][i]+f'  ·  {n:,}'.replace(',', ' ')+' islands'+extra,fontsize=9,pad=5)
 ax.text(.015,.965,'('+chr(97+i)+')',transform=ax.transAxes,va='top',fontstyle='italic',fontsize=9,weight='bold')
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
f,axs=grids(116)
f.text(.5,.97,'Self-compatibility increases across all four regions',ha='center',va='top',fontsize=11,weight='bold')
f.subplots_adjust(top=.83)
for i,(r,ax) in enumerate(zip(REG,axs)):
 p=next(v for v in D['H1'] if v['region']==r)
 line(ax,p,TEAL);distance(ax,(0,8.5),(0,10,100,1000));ax.set_ylim(60,100);ax.set_yticks([60,70,80,90,100]);reg_title(ax,i,p['n'])
 ax.text(.98,.05,f"P = {p['p']:.3f}",ha='right',va='bottom',transform=ax.transAxes,fontsize=8)
 if i%2==0:ax.set_ylabel('Self-compatible species (%)')
common(f,'Distance from continent (km)');legend(f,[obs(),key(TEAL,'Adjusted prediction (95% CI)')])
save(f,2)
f,axs=grids(125)
f.text(.5,.97,'Regional variation in assurance-adjusted floral accessibility',ha='center',va='top',fontsize=11,weight='bold')
f.subplots_adjust(top=.83,bottom=.16)
for i,(r,ax) in enumerate(zip(REG,axs)):
 q=next(v for v in D['H2'] if v['region']==r and v['response']=='generalized_accessible')
 line(ax,q,OCHRE);distance(ax,(0,8.5),(0,10,100,1000));ax.set_ylim(-.4,1);ax.set_yticks([-.4,0,.4,.8]);ax.axhline(0,c=GRAY,lw=.65,ls=':')
 reg_title(ax,i,q['n'], f'\nFDR q = {q["q"]:.3f}')
 if i%2==0:ax.set_ylabel('Floral accessibility score (−1 to 1)')
common(f,'Distance from continent (km)')
legend(f,[obs(),key(OCHRE,'Assurance-adjusted prediction (95% CI)')],.005)
save(f,3)

f=figure(184);y4=lambda y:(161*y+23)/184;title(f,.04,y4(.975),'(a) Radial prevalence changes in opposite directions')
f.text(.04,y4(.933),'257 tropical islands, 718 paired-trait species',fontsize=9)
ax=f.add_axes([.16,y4(.64),.80,.24*161/184])
for pp,c,lab in zip(D['F4'][:2],[BLUE,GRAY],['Deep tubes','Shallow / open tubes']):
 line(ax,pp,c,'-' if c==BLUE else '--');ax.plot([],[],c=c,ls='-' if c==BLUE else '--',label=lab)
distance(ax,(0,8.55),(0,10,100,1000,3000));ax.set_ylim(50,100);ax.set_ylabel('Radial flowers (%)');ax.legend(frameon=False,loc='center left',fontsize=8.6)
# Direct matched difference rather than comparing two marginal significance tests.
title(f,.04,y4(.565),'(b) The gap in radial prevalence narrows with isolation')
ax=f.add_axes([.16,y4(.345),.80,.16*161/184]);line(ax,D['F4'][2],BLUE)
distance(ax,(0,8.55),(0,10,100,1000,3000));ax.set_ylim(-40,0);ax.axhline(0,c=GRAY,ls='--',lw=.7)
ax.set_ylabel('Deep minus shallow\n(percentage points)');ax.set_xlabel('Distance from continent (km; log(1 + distance) axis)')
title(f,.04,y4(.255),'(c) Reassembly persists after reproductive adjustment')
ax=f.add_axes([.38,.104,.58,.184])
rr=pd.read_csv(A/'Table_S8c_matched_before_after.csv')
fac=100*np.log(10)
for score,label,mid in [('SC','Self-compatibility\n188 islands',2.95),('autonomy','Autonomous selfing\n106 islands',.95)]:
 ax.text(-.04,mid,label,transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=9)
 for stage,y,marker,color,face in [('before',mid+.34,'o',GRAY,'white'),('after',mid-.34,'D',BLUE,BLUE)]:
  q=rr[(rr.score==score)&(rr.stage==stage)].iloc[0]
  ax.errorbar(q.beta*fac,y,xerr=[[fac*(q.beta-q.ci_low)],[fac*(q.ci_high-q.beta)]],fmt=marker,color=color,markerfacecolor=face,markersize=5,elinewidth=1.25,capsize=2.5,zorder=4)
ax.set_ylim(.05,3.85);ax.set_yticks([]);ax.set_xlim(-.35,10);ax.set_xticks(range(0,11,2))
ax.axvline(0,color=GRAY,ls='--',lw=.8);ax.axhline(1.95,color='#e4e7e7',lw=.7)
ax.spines['left'].set_visible(False);ax.grid(axis='x',alpha=.18)
ax.set_xlabel('Change in deep–shallow difference (percentage points)\nper tenfold increase in (1 + distance)',fontsize=8.5)
f.legend(handles=[Line2D([0],[0],marker='o',color=GRAY,markerfacecolor='white',lw=1.2,label='Before adjustment'),Line2D([0],[0],marker='D',color=BLUE,markerfacecolor=BLUE,lw=1.2,label='After adjustment')],loc='upper center',bbox_to_anchor=(.65,.323),ncol=2,frameon=False,fontsize=8.6,handlelength=2,columnspacing=1.4)
f.text(.04,.014,'Circles: equal-island bin means (a,b); curves and intervals: model estimates, 95% spatial-cluster CI.',fontsize=8.1)
save(f,4)

p=json.loads((P/'h3a_display.json').read_text())
f=figure(153)
title(f,.04,.975,'(a) Pollen limitation increases with geographic isolation')
ax=f.add_axes([.145,.63,.81,.26]);line(ax,p,BLUE);distance(ax,(0,8.4),(0,10,100,1000,3000));ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_ylim(.92,3.05);ax.set_ylabel('Reproduction with added pollen /\nnatural reproduction (ratio)');ax.set_xlabel('Distance from continent (km)')
ax.text(.02,.94,'1 408 measurement cells · 919 publications',transform=ax.transAxes,va='top',fontsize=8.5);ax.text(.02,.84,'P = 0.01594',transform=ax.transAxes,va='top',fontsize=8.5)
for i,(z,c,name) in enumerate(zip(D['H3b'],[TEAL,OCHRE],['Reproductive assurance','Floral accessibility'])):
 ax=f.add_axes([.145+.43*i,.17,.35,.24]);line(ax,z,c);ax.set_xlim(-.03,1.03);ax.set_ylim(.92,2.3);ax.set_xticks([0,.5,1],['0','0.5','1'])
 for b in z['bins']:ax.annotate(str(b['n']),(b['x'],b['y']),xytext=(4 if b['x']<.5 else -4,8),textcoords='offset points',ha='left' if b['x']<.5 else 'right',fontsize=7.5,color=c)
 ax.axhline(1,c=GRAY,lw=.8,ls='--');ax.set_title(f'({chr(98+i)}) {name}\n{z["n_species"]} species · {z["blocks"]} publications\nβ = {z["beta"]:.3f}, P = {z["p"]:.5f}',color=c,fontsize=9,pad=5);ax.set_xlabel(['Reproductive assurance score (0–1)','Floral accessibility score (0–1)'][i])
 if i==0:ax.set_ylabel('Reproduction with added pollen /\nnatural reproduction (ratio)')
 else:ax.tick_params(labelleft=False)
f.text(.04,.035,'Circles: nuisance-adjusted observed bin means; curves: adjusted model predictions.\nNumbers beside points in (b,c): measurement cells. Ratio 1: no gain from extra pollen.',fontsize=8.2)
save(f,5)
f=figure(94);H=D['H4']
f.text(.5,.97,'Native bee richness and floral openness by region',ha='center',va='top',fontsize=11,weight='bold')
for i,(r,lab) in enumerate([('northern_midlatitude','Northern midlatitudes'),('tropical','Tropics')]):
 ax=f.add_axes([.145+.43*i,.24,.35,.53])
 p=next(z for z in H if z['region']==r and not z['sc']);q=next(z for z in H if z['region']==r and z['sc']);ax.plot(p['x'],p['y'],c=GRAY,ls='--',lw=1.6);line(ax,q,OCHRE)
 ax.set_title(f'({chr(97+i)}) {lab}\n{q["n"]} islands · Holm P = '+('0.049' if i==0 else '1.00'),fontsize=9,pad=6);ax.set_ylim(35,75);ax.set_xlim(.2,2.65);ax.set_xticks(np.log10(np.array([3,10,30,100,300])+1),['3','10','30','100','300']);ax.set_xlabel('Native bee richness');ax.grid(axis='y',color='#e6e9e9',lw=.5)
 if i==0:ax.set_ylabel('Shallow / open flowers (%)')
 else:ax.tick_params(labelleft=False)
legend(f,[obs(),key(OCHRE,'SC-adjusted'),key(GRAY,'Without SC adjustment','--')],.06)
f.text(.52,.025,'Both fits adjust for distance and other covariates; ribbons: SC-adjusted 95% CI.',ha='center',fontsize=8.2)
save(f,6)
