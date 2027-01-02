import json,pathlib,numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import t
P=pathlib.Path(__file__).parent; F=P/'figures';F.mkdir(exist_ok=True);R=P/'results'
a=json.load(open(R/'figure_aggregates.json'));h1=json.load(open(R/'h1_full.json'));h2=json.load(open(R/'h2_full.json'));pair=json.load(open(R/'paired_v9.json'));h4=json.load(open(R/'h4_full.json'))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'savefig.dpi':300,'pdf.fonttype':42,'axes.titleweight':'normal','axes.linewidth':.7,'xtick.major.size':3,'ytick.major.size':3})
REG=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical'];NAMES=['Northern midlatitude','Northern high latitude','Tropical','Southern extratropical'];C=['#007F74','#4F699D','#B06124','#75518A'];G='#267857';O='#C47729';B='#426A9B';GRAY='#68717A'
def save(fig,n):
 fig.savefig(F/f'Figure_{n}.pdf',bbox_inches='tight',pad_inches=.12);fig.savefig(F/f'Figure_{n}.png',bbox_inches='tight',pad_inches=.12,dpi=220);plt.close(fig)
def panel(ax,letter,title=''):
 ax.set_title(f'({letter})  {title}',loc='left',fontsize=10,fontweight='bold',pad=8)
def plotcurve(ax,r,col,scale=1,label=None,marker='o'):
 ax.plot(r['line_x'],np.array(r['line_y'])*scale,c=col,lw=2,label=label)
 ax.scatter([x['x'] for x in r['bins']],[x['y']*scale for x in r['bins']],c=col,marker=marker,s=22,edgecolor='white',linewidth=.6,zorder=3)
def ci(ax,y,b,lo,hi,c,marker='o'):
 ax.errorbar(b,y,xerr=[[b-lo],[hi-b]],fmt=marker,color=c,ms=4,capsize=2,lw=1.2)
fig=plt.figure(figsize=(7.4,5.1),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1.0,1.15],width_ratios=[2.15,1]);ax=fig.add_subplot(gs[0,0])
for poly in json.load(open(R/'world_outline.json')):
 pp=np.array(poly);ax.fill(pp[:,0],pp[:,1],color='#E2E6E4',edgecolor='#B5BDBC',linewidth=.3,zorder=0)
m=a['map'];ax.scatter([x['lon'] for x in m],[x['lat'] for x in m],s=[5+4*np.sqrt(x['n']) for x in m],c='#346B86',alpha=.7,linewidth=0);ax.set(xlim=(-180,180),ylim=(-90,90),xticks=[-180,-90,0,90,180],yticks=[-60,-30,0,30,60],xlabel='Longitude (°)',ylabel='Latitude (°)');ax.grid(alpha=.15);panel(ax,'a','Recorded island floras (10° grid)')
ax=fig.add_subplot(gs[0,1]);r={x['region']:x['n'] for x in a['regional_sample']};ax.barh(range(4),[r[k] for k in REG],color=C);ax.set_yticks(range(4),['N mid','N high','Tropics','S extra']);ax.invert_yaxis();ax.set_xlabel('Island floras');panel(ax,'b','4,379 floras')
for i,k in enumerate(REG):ax.text(r[k]+35,i,str(r[k]),va='center',fontsize=8)
ax.set_xlim(0,max(r.values())*1.25)
ax=fig.add_subplot(gs[1,:]);ax.set_axis_off();panel(ax,'c','From island records to complementary ecological tests')
def box(x,y,w,h,s,fc='#EAF2F0'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.012,rounding_size=0.012',facecolor=fc,edgecolor='#586A70',lw=.6,transform=ax.transAxes));ax.text(x+w/2,y+h/2,s,ha='center',va='center',fontsize=8.1,transform=ax.transAxes)
def arrow(x,y,x2,y2):ax.annotate('',xy=(x2,y2),xytext=(x,y),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',lw=.9,color='#526770'))
box(.02,.67,.25,.22,'GSHHG island polygons\n103 GBIF blocks');box(.36,.67,.28,.22,'106,295 angiosperm targets\nSource tables + LLM coding');box(.73,.67,.25,.22,'V9 trait database\n231,879 resolved axes')
arrow(.27,.78,.36,.78);arrow(.64,.78,.73,.78)
box(.20,.32,.41,.20,'Island × species join\n1,037,175 recorded pairs')
box(.76,.32,.22,.20,'Species scores +\nGloPL experiments')
arrow(.82,.67,.61,.52);arrow(.145,.67,.20,.52);arrow(.90,.67,.87,.52)
for i,(label,fc) in enumerate([('Breeding systems\nFig. 2','#E4F2E8'),('Floral accessibility\n& reassembly | Figs 3–4','#F8ECDD'),('Bee richness +\nflower depth | Fig. 6','#E8F0F7'),('Pollen limitation\nFig. 5','#EEF0F7')]):
 x=.015+i*.25;box(x,.02,.215,.20,label,fc);arrow(.87 if i==3 else .405,.32,x+.1075,.22)
save(fig,1)
fig,axs=plt.subplots(3,4,figsize=(7.4,5.8),sharex='col',sharey='row',layout='constrained')
for i,out in enumerate(['self_compatibility','selfing_mating_system','autonomous_selfing']):
 for j,reg in enumerate(REG):
  ax=axs[i,j];r=next(x for x in a['h1'] if x['region']==reg and x['outcome']==out);plotcurve(ax,r,G,100);v=next(x for x in h1 if x['scope']=='v9_partial_all' and x['context']==reg and x['outcome']==out);ax.text(.03,.94,f'β {v["estimate"]:+.2f}',transform=ax.transAxes,va='top',fontsize=7)
  if not i:ax.set_title(NAMES[j],fontsize=8)
  if j==0:ax.set_ylabel(['Self-compatible (%)','Selfing system (%)','Autonomous (%)'][i],fontsize=8)
  if i==2:ax.set_xlabel('Log isolation',fontsize=8)
  ax.grid(alpha=.12)
save(fig,2)
fig=plt.figure(figsize=(7.4,4.6),layout='constrained');gs=fig.add_gridspec(2,3,width_ratios=[1,1,1.28]);axs=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
for j,ax in enumerate(axs):
 regs=REG[j];r=next(x for x in a['h2'] if x['region']==regs and x['scope']=='All');plotcurve(ax,r,O);panel(ax,chr(97+j),NAMES[j]);ax.set_xlabel('Log isolation',fontsize=8);ax.set_ylabel('Adjusted access score',fontsize=8);ax.grid(alpha=.12)
ax=fig.add_subplot(gs[:,2]);panel(ax,'e','Isolation slopes')
for i,reg in enumerate(REG):
 for k,scope in enumerate(['All','Direct + source']):
  r=next(x for x in a['h2'] if x['region']==reg and x['scope']==scope);b=r['beta'];s=r['se'];ci(ax,i+(.10 if k else -.10),b,b-1.96*s,b+1.96*s,O if k==0 else B,'o' if k==0 else 's')
ax.set_yticks(range(4),['N mid','N high','Tropics','S extra']);ax.invert_yaxis();ax.axvline(0,c='.55',lw=.7);ax.set_xlabel('β per SD isolation');ax.plot([],[],'o',c=O,label='All');ax.plot([],[],'s',c=B,label='Direct + source');ax.legend(frameon=False,fontsize=7,loc='center right',bbox_to_anchor=(1.0,.50));save(fig,3)
fig,axs=plt.subplots(1,3,figsize=(7.4,3.0),layout='constrained',gridspec_kw={'width_ratios':[1.3,1,1.2]});ax=axs[0];panel(ax,'a','Tropical symmetry')
for r,col,label in zip(a['pair'],[B,O],['Deep','Shallow/open']):plotcurve(ax,r,col,100,label)
ax.set(xlabel='Log isolation',ylabel='Radial flowers (%)');ax.legend(frameon=False,fontsize=8);ax.grid(alpha=.12)
r=next(r for r in pair if r['scope']=='Direct + source' and r['region']=='tropical');ax=axs[1];panel(ax,'b','Opposing slopes')
for i,(k,col) in enumerate([('pdeep',B),('pshallow',O),('difference',GRAY)]):
 s=r[k];ci(ax,i,s['beta']*100,s['ci'][0]*100,s['ci'][1]*100,col)
ax.set_yticks(range(3),['Deep','Shallow','Difference']);ax.invert_yaxis();ax.axvline(0,c='.55',lw=.7);ax.set_xlabel('Percentage points / log unit')
ax=axs[2];panel(ax,'c','Reproductive adjustment')
for i,k in enumerate(['min2','SC','autonomy']):
 for j,v in enumerate(['before','after']):
  s=r[k][v];ci(ax,i+(.12 if j else -.12),s['beta']*100,s['ci'][0]*100,s['ci'][1]*100,G if j else GRAY,'o' if j else 's')
ax.axvline(0,c='.55',lw=.7);ax.set_yticks(range(3),['Assurance','Compatibility','Autonomy']);ax.invert_yaxis();ax.set_xlabel('Paired slope (pp/log unit)');ax.plot([],[],'s',c=GRAY,label='Before');ax.plot([],[],'o',c=G,label='After');ax.legend(frameon=False,fontsize=7);save(fig,4)
fig,axs=plt.subplots(1,3,figsize=(7.4,2.8),layout='constrained')
for i,(r,title,col) in enumerate(zip(a['h3'],['Isolation','Reproductive assurance','Floral accessibility'],[GRAY,G,O])):
 ax=axs[i];panel(ax,chr(97+i),title);plotcurve(ax,r,col);ax.axhline(0,c='.65',ls=':',lw=.7);ax.set_xlabel('Standardised isolation' if i==0 else 'Species trait score (0–1)');ax.grid(alpha=.12)
 if i==0:ax.set_ylabel('Log pollen-addition response')
save(fig,5)
fig,axs=plt.subplots(1,3,figsize=(7.4,3),layout='constrained',gridspec_kw={'width_ratios':[1.1,1.1,1]})
for i,reg in enumerate(['northern_midlatitude','tropical']):
 ax=axs[i];panel(ax,chr(97+i),NAMES[REG.index(reg)])
 for j,scope in enumerate(['All','Direct + source']):
  r=next(x for x in a['h4'] if x['region']==reg and x['scope']==scope);plotcurve(ax,r,[GRAY,B][j],100,scope,'o' if j else 's')
 ax.set(xlabel='log₁₀(native bees + 1)',ylabel='Shallow/open flowers (%)' if i==0 else '');ax.grid(alpha=.12)
 if i==0:ax.legend(frameon=False,fontsize=7)
ax=axs[2];panel(ax,'c','SC-adjusted slopes')
for i,reg in enumerate(['northern_midlatitude','tropical']):
 for j,scope in enumerate(['All','Direct + source']):
  r=next(x for x in a['h4'] if x['region']==reg and x['scope']==scope);ci(ax,i+(.12 if j else -.12),r['beta']*100,r['ci'][0]*100,r['ci'][1]*100,[GRAY,B][j],'o' if j else 's')
ax.set_yticks([0,1],['N mid','Tropics']);ax.invert_yaxis();ax.axvline(0,c='.55',lw=.7);ax.set_xlabel('pp / log₁₀ bee richness');save(fig,6)
