from pathlib import Path
import json, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch, PathPatch, Circle
from matplotlib.path import Path as MPath
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import t
from matplotlib.ticker import MaxNLocator
import argparse
P=argparse.ArgumentParser();P.add_argument('--aggregates',type=Path,required=True);P.add_argument('--geography',type=Path,required=True);P.add_argument('--sites',type=Path,required=True);P.add_argument('--out',type=Path,required=True);P.add_argument('--basemap',type=Path,required=False);a=P.parse_args();a.out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'Liberation Serif','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white','text.color':'#24333b','axes.labelcolor':'#24333b','xtick.color':'#24333b','ytick.color':'#24333b','mathtext.fontset':'stix'})
TEAL='#15776e'; OCHRE='#b16b24'; DARK='#24333b'; GRAY='#77828a'; BLUE='#426c9e'; PURPLE='#795b96'; NEG='#396c9b'; POS='#b96f2e'
regions=['northern_midlatitude','northern_high_latitude','tropical','southern_extratropical']
rlabels=['Northern midlatitudes','Northern high latitudes','Tropics','Southern extratropics']
def csv(n):return pd.read_csv(a.aggregates/n)
def fig(h):return plt.figure(figsize=(175/25.4,h/25.4))
def label(ax,s):ax.text(-.02,1.10,s,transform=ax.transAxes,ha='left',va='bottom',fontsize=10,fontweight='bold')
def htitle(ax,s):ax.set_title(s,loc='left',fontsize=10,fontweight='bold',pad=8)
def save(f,n):
 f.savefig(a.out/f'Figure_{n}.pdf',dpi=600)
 import subprocess
 subprocess.run(['pdftoppm','-r','600','-png','-singlefile',str(a.out/f'Figure_{n}.pdf'),str(a.out/f'Figure_{n}')],check=True)
 plt.close(f)
def ci(b,se,n):q=t.ppf(.975,n-1);return b-q*se,b+q*se
def forest(ax,b,y,lo,hi,c,filled=True):
 ax.errorbar(b,y,xerr=[[b-lo],[hi-b]],fmt='o',markerfacecolor=c if filled else 'white',markeredgecolor=c,markersize=5.2,markeredgewidth=1.1,ecolor=c,elinewidth=1.35,capsize=2.3,zorder=4)
def axis(ax,xlim,xticks=None):
 ax.set_xlim(*xlim)
 if xticks is not None:ax.set_xticks(xticks)
 ax.axvline(0,color='#7c878d',lw=.85,ls=(0,(3,3)),zorder=1)
 ax.grid(axis='x',color='#e4e8e9',lw=.55,zorder=0);ax.set_axisbelow(True)
 ax.spines.left.set_visible(False);ax.tick_params(axis='y',length=0,pad=4)
def panel_text(ax,x,y,s,**kw):ax.text(x,y,s,transform=ax.transAxes,**kw)
def flower(ax,cx,cy,scale,col,openflower):
 # Schematic side view, not a species: tube lip and reproductive organs.
 if openflower:
  verts=[(-.95,.15),(-.65,-.05),(-.22,-.26),(0,-.25),(.22,-.26),(.65,-.05),(.95,.15),(.5,.03),(.2,-.06),(0,-.09),(-.2,-.06),(-.5,.03),(-.95,.15)]
 else:
  verts=[(-.58,.25),(-.4,.15),(-.25,-.54),(0,-.72),(.25,-.54),(.4,.15),(.58,.25),(.23,.16),(.13,-.44),(0,-.53),(-.13,-.44),(-.23,.16),(-.58,.25)]
 v=np.array(verts)*scale+[cx,cy]
 ax.add_patch(PathPatch(MPath(v,[MPath.MOVETO]+[MPath.CURVE3]*12),facecolor=col+'28',edgecolor=col,lw=1.2))
 ax.plot([cx,cx],[cy-scale*.39 if not openflower else cy-scale*.12,cy+scale*.25],color=DARK,lw=1)
 ax.add_patch(Ellipse((cx,cy+scale*.25),.19*scale,.075*scale,color=DARK))
 for dx in [-.13,.13]:
  ax.plot([cx+dx*scale,cx+dx*scale],[cy-scale*.30 if not openflower else cy-scale*.07,cy+scale*.11],c=col,lw=.8)
  ax.add_patch(Ellipse((cx+dx*scale,cy+scale*.11),.09*scale,.13*scale,fc=col))
# F1 map: exact source coordinates; plotted islands are universe, not sample.
geo=pd.read_csv(a.geography);sites=pd.read_csv(a.sites)
assert len(geo)==8264 and len(sites)==1248 and sites.on_seeded_continent.sum()==996
f=fig(170)
def proj(lon,lat):
 lon=np.radians(np.asarray(lon));lat=np.radians(np.clip(np.asarray(lat),-89.99,89.99));theta=lat.copy()
 for _ in range(12):
  theta-=(2*theta+np.sin(2*theta)-np.pi*np.sin(lat))/(2+2*np.cos(2*theta))
 return (lon/np.pi)*np.cos(theta),np.sin(theta)
def mapax(rect):
 ax=f.add_axes(rect);ax.set_aspect(.5);ax.set_xlim(-1.015,1.015);ax.set_ylim(-1.015,1.015);ax.axis('off');ax.add_patch(Ellipse((0,0),2,2,fc='#f7f9f9',ec='#a7b1b5',lw=.6,zorder=0))
 if a.basemap:
  data=json.load(open(a.basemap))
  for feature in data['features']:
   g=feature['geometry'];polys=[g['coordinates']] if g['type']=='Polygon' else g['coordinates'] if g['type']=='MultiPolygon' else []
   for poly in polys:
    v=np.array(poly[0]); 
    if len(v)>2 and np.max(np.abs(np.diff(v[:,0])))<180:
     v=v[::max(1,len(v)//200)]
     x,y=proj(v[:,0],v[:,1]);ax.fill(x,y,fc='#e5e9e8',ec='none',zorder=1)
 return ax
am=mapax([.035,.60,.64,.29]);bm=mapax([.035,.27,.64,.29])
cols=[BLUE,PURPLE,TEAL,OCHRE]
for reg,co in zip(regions,cols):
 u=geo[geo.analysis_regime==reg];am.scatter(*proj(u.island_longitude,u.island_latitude),s=2.4,c=co,alpha=.70,linewidths=0,zorder=3,rasterized=True)
for state,co,marker in [(True,GRAY,'o'),(False,OCHRE,'^')]:
 u=sites[sites.on_seeded_continent==state];bm.scatter(*proj(u.longitude,u.latitude),s=6,c=co,marker=marker,alpha=.80,lw=0,zorder=3,rasterized=True)
f.text(.035,.95,'(a) Island floras',fontsize=11,fontweight='bold')
f.text(.035,.58,'(b) Pollen-addition experiments',fontsize=11,fontweight='bold')
f.text(.715,.875,'4 379',fontsize=22,fontweight='bold',color=DARK);f.text(.715,.84,'analysed island floras',fontsize=9)
f.text(.715,.80,'106 295 species',fontsize=10,fontweight='bold');f.text(.715,.765,'Trait database',fontsize=8.5)
for i,(co,lab) in enumerate(zip(cols,['Northern midlatitudes','Northern high latitudes','Tropics','Southern extratropics'])):
 f.text(.715,.725-i*.031,'●',color=co,fontsize=8.5);f.text(.745,.725-i*.031,lab,fontsize=8.5)
f.text(.715,.51,'2 969',fontsize=22,fontweight='bold');f.text(.715,.475,'experimental records',fontsize=9);f.text(.715,.435,'1 248 sites',fontsize=10,fontweight='bold')
f.text(.715,.39,'●',color=GRAY,fontsize=8.5);f.text(.745,.39,'Continental (996)',fontsize=8.5)
f.text(.715,.355,'▲',color=OCHRE,fontsize=8.5);f.text(.745,.355,'Offshore (252)',fontsize=8.5)
f.text(.035,.245,'Map (a): 8 264 geographic units; 4 379 in the broad H1 analytic union.',fontsize=8.5)
ax=f.add_axes([.04,.015,.92,.175]);ax.set_xlim(0,10);ax.set_ylim(0,2.15);ax.axis('off')
ax.text(5,2.04,'(c) Two potential responses to reproductive constraints',ha='center',fontsize=10,fontweight='bold')
ax.add_patch(FancyBboxPatch((.12,.34),4.68,1.39,boxstyle='round,pad=.04,rounding_size=.10',fc='#eaf4f1',ec='none'))
ax.add_patch(FancyBboxPatch((5.2,.34),4.68,1.39,boxstyle='round,pad=.04,rounding_size=.10',fc='#fbf1e6',ec='none'))
flower(ax,.85,1.05,.52,TEAL,True);flower(ax,5.95,1.05,.52,OCHRE,True)
ax.annotate('',xy=(.85,1.19),xytext=(.73,1.12),arrowprops=dict(arrowstyle='->',color=TEAL,lw=1,connectionstyle='arc3,rad=-1.0'))
ax.annotate('',xy=(5.95,1.19),xytext=(6.22,1.52),arrowprops=dict(arrowstyle='->',color=OCHRE,lw=1,ls='--'))
ax.text(1.48,1.28,'Reproductive assurance',color=TEAL,fontweight='bold',fontsize=10)
ax.text(1.48,.88,'Reduce dependence on pollen delivery',fontsize=8.5)
ax.text(6.6,1.28,'Floral accessibility',color=OCHRE,fontweight='bold',fontsize=10)
ax.text(6.6,.88,'Facilitate access by visitors',fontsize=8.5)
ax.text(5,.06,'Potentially complementary; not two exclusive evolutionary pathways.',ha='center',fontsize=8.5)
save(f,1)
# F2: shared constraint and two associations, distinct axes and different samples.
s=csv('Table_S5_H3_pollen_limitation.csv');h=csv('Table_S6a_H4_scores.csv');main=s[s.analysis=='primary'].iloc[0];hp=h[h.analysis=='primary'];assert len(hp)==2
f=fig(122)
ax=f.add_axes([.37,.67,.58,.20]);axis(ax,(-.02,.44),[0,.1,.2,.3,.4]);ax.set_ylim(-.55,1.55);ax.set_yticks([1,0],['All sites\n919 publications','Offshore only (post hoc)\n153 publications']);ax.set_xlabel('Pollen limitation coefficient per local SD isolation')
off=(.22031,.09704,153)
for y,(b,se,n) in zip([1,0],[(main.estimate,main.se,main.n_publications),off]):
 l,u=ci(b,se,n);forest(ax,b,y,l,u,DARK);ax.text(b,y+.27,f'{b:+.3f}',ha='center',fontsize=9,fontweight='bold')
f.text(.035,.94,'(a) Pollen limitation increases with isolation',fontsize=11,fontweight='bold')
f.text(.035,.90,'Pollen-addition evidence (H3a); distance standardised within each sample.',fontsize=8.5)
ax=f.add_axes([.37,.20,.58,.26]);axis(ax,(-.62,.035),[-.6,-.4,-.2,0]);ax.set_ylim(-.57,1.57);ax.set_yticks([1,0],['Reproductive assurance\n455 species · 409 publications','Floral accessibility\n143 species · 143 publications']);ax.set_xlabel('Pollen limitation coefficient per unit trait score (0–1)')
for y,(_,r),co in zip([1,0],hp.iterrows(),[TEAL,OCHRE]):
 l,u=ci(r.estimate,r.se,int(r.n_publications));forest(ax,r.estimate,y,l,u,co);ax.text(r.estimate,y+.27,f'{r.estimate:+.3f}   p = {r.finite_publication_t_two_sided_p:.3f}',color=co,ha='center',fontsize=10,fontweight='bold')
f.text(.035,.55,'(b) Both trait scores correspond to lower pollen limitation',fontsize=11,fontweight='bold')
f.text(.035,.511,'Exact-species Direct evidence; separate samples (H3b).',fontsize=8.5)
f.text(.035,.055,'Points and 95% publication-cluster t intervals. Similar estimates do not establish equivalence.',fontsize=8.5)
save(f,2)
# F3 H1 matrix with signed estimates, inferential marker; H2 forest all regions.
h1=csv('Table_S2_H1_traitwise.csv');h1=h1[(h1.evidence_scope=='all')&(h1.flora_scope=='broad')]
assert len(h1)==28
outcomes=['self_compatibility','selfing_mating_system','autonomous_selfing','plain_colour','generalized_form','actinomorphic_symmetry','shallow_open_tube']
tl=['Self-compatibility','Selfing mating system','Autonomous / delayed selfing','Plain colour','Generalized floral form','Radial symmetry','Shallow / open tube']
m=h1.pivot(index='outcome',columns='context',values='estimate').loc[outcomes,regions];p=h1.pivot(index='outcome',columns='context',values='p_two_sided').loc[outcomes,regions]
f=fig(178);ax=f.add_axes([.37,.58,.59,.28])
cmap=LinearSegmentedColormap.from_list('signed',[NEG,'#ffffff',POS]);ax.imshow(m,cmap=cmap,norm=TwoSlopeNorm(vmin=-max(abs(m).max()),vcenter=0,vmax=max(abs(m).max())),aspect='auto')
ax.set_xticks(range(4),['N. midlat.','N. high lat.','Tropics','S. extratrop.']);ax.xaxis.tick_top();ax.set_yticks(range(7),tl);ax.tick_params(length=0,pad=5)
for i in range(7):
 for j in range(4):
  v=m.iloc[i,j];sig=p.iloc[i,j]<.05;ax.text(j,i,f'{v:+.2f}'+(' *' if sig else ''),va='center',ha='center',fontsize=9,fontweight='bold' if sig else 'normal',color='white' if abs(v)>.65*max(abs(m).max()) else DARK)
for spine in ax.spines.values():spine.set_visible(False)
ax.set_xticks(np.arange(-.5,4,1),minor=True);ax.set_yticks(np.arange(-.5,7,1),minor=True);ax.grid(which='minor',color='white',lw=1.5);ax.tick_params(which='minor',length=0)
f.text(.035,.95,'(a) Self-compatibility recurs; other floral responses vary (H1)',fontsize=11,fontweight='bold')
f.text(.035,.535,'Signed log-odds coefficients per local SD of isolation; * nominal p < 0.05.',fontsize=8.5)
f.text(.035,.508,'Blue: negative; orange: positive. All evidence, broad floras; full intervals in Fig. S11.',fontsize=8.5)
d=csv('Table_S3a_H2_all_finite_cluster.csv');ax=f.add_axes([.37,.18,.59,.24]);axis(ax,(-.055,.22),[-.05,0,.05,.1,.15,.2]);ax.set_ylim(-.55,3.55);ax.set_yticks([3,2,1,0],rlabels);ax.set_xlabel('Isolation coefficient (score units)')
for i,reg in enumerate(regions):
 for response,co,offy in [('selfing_core',TEAL,.15),('generalized_accessible',OCHRE,-.15)]:
  r=d[(d.context==reg)&(d.response==response)].iloc[0];b=r.distance_estimate;lo,hi=ci(b,r.distance_se,int(r.n_clusters))
  # Fill if nominal for assurance, FDR for accessibility. Legend explicitly distinguishes.
  filled=(r.distance_p_finite_cluster_t<.05 if response=='selfing_core' else r.primary_H2b_q_finite_cluster_t<.05)
  forest(ax,b,3-i+offy,lo,hi,co,filled)
f.text(.035,.472,'(b) Floral accessibility persists beyond measured assurance (H2)',fontsize=11,fontweight='bold')
f.text(.035,.084,'●',fontsize=9,color=TEAL);f.text(.065,.084,'Reproductive assurance',fontsize=9)
f.text(.45,.084,'●',fontsize=9,color=OCHRE);f.text(.48,.084,'Accessibility | assurance',fontsize=9)
f.text(.035,.04,'Filled: nominal p < 0.05 (assurance), BH q < 0.05 (conditional accessibility).',fontsize=8.5)
f.text(.035,.017,'Pointwise 95% cluster-t intervals; other primary outcome in Fig. S12; sensitivities in Appendix S4.',fontsize=8.5)
save(f,3)
# F4: directly visualise opposite conditional radial-symmetry slopes.
d=csv('Table_S8c_depth_specific_components.csv');r=d[d.roster=='none'];assert len(r)==3
f=fig(145);ax=f.add_axes([.37,.605,.58,.23]);axis(ax,(-.021,.044),[-.02,0,.02,.04]);ax.set_ylim(-.5,1.5);ax.set_yticks([1,0],['Deep flowers','Shallow / open flowers']);ax.set_xlabel('Radial prevalence slope (proportion per log distance)')
for y,met,co in [(1,'radial_given_deep',TEAL),(0,'radial_given_shallow_open',OCHRE)]:
 v=r[r.metric==met].iloc[0];forest(ax,v.beta,y,v.ci_low,v.ci_high,co);ax.text(v.beta,y+.22,f'{v.beta:+.3f}',ha='center',fontweight='bold',color=co)
f.text(.035,.95,'(a) Opposite symmetry responses within tropical floras',fontsize=11,fontweight='bold')
f.text(.035,.91,'257 islands · 718 species with paired Direct records',fontsize=8.5)
# illustrative side profiles in separate axes left of text
ia=f.add_axes([.035,.61,.12,.23]);ia.set_xlim(-1,1);ia.set_ylim(-1,2.15);ia.axis('off');flower(ia,0,1.55,.70,TEAL,False);flower(ia,0,-.02,.70,OCHRE,True)
q=csv('Table_S8b_reproductive_conditioning.csv');ax=f.add_axes([.37,.16,.58,.28]);axis(ax,(-.012,.053),[-.01,0,.02,.04]);ax.set_ylim(-.6,3.6);ax.set_yticks([3,2,1,0],['Unadjusted (257 islands)','Whole flora score (244)','Carrier SC (188)','Carrier autonomy (106)']);ax.set_xlabel('Deep minus shallow slope')
ref=r[r.metric=='deep_minus_shallow'].iloc[0];forest(ax,ref.beta,3,ref.ci_low,ref.ci_high,DARK)
for y,(roster,score) in zip([2,1,0],[('whole_flora','min2'),('pair_carriers','SC'),('pair_carriers','autonomy')]):
 v=q[(q.scope=='all_recorded')&(q.roster==roster)&(q.score==score)].iloc[0];ax.plot([v.joint_sensitivity_low,v.joint_sensitivity_high],[y,y],color=GRAY,ls='--',lw=1.1);ax.scatter(v.same_mask_unadjusted_beta,y,marker='D',s=22,facecolors='white',edgecolors=GRAY,zorder=3);forest(ax,v.adjusted_beta,y,v.ci_low,v.ci_high,TEAL)
f.text(.035,.51,'(b) Contrast remains after measured reproductive adjustment',fontsize=11,fontweight='bold')
f.text(.035,.037,'Solid: 95% cluster intervals; dashed: joint reweighting range; diamond: matched baseline.',fontsize=8.5)
f.text(.035,.013,'High-only evidence did not reproduce the contrast; full diagnostics in Figs S8 and S13.',fontsize=8.5)
save(f,4)
# F5: matched bee evidence and context, no implied mediation.
p=json.load(open(a.aggregates/'H4_MATCHED_LINK_PANELS.json'))['panels']
def panel(reg,sc):return next(z for z in p if z['spec']=='primary' and z['scope']=='all_recorded' and z['region']==reg and z['sc_conditioned']==sc)
f=fig(120)
ax=f.add_axes([.35,.64,.6,.22]);axis(ax,(-.42,.02),[-.4,-.3,-.2,-.1,0]);ax.set_ylim(-.5,1.5);ax.set_yticks([1,0],['Northern midlatitudes (88)','Tropics (115)']);ax.set_xlabel('Native bee richness coefficient per local SD isolation')
for y,reg,co in [(1,regions[0],BLUE),(0,regions[2],TEAL)]:
 z=panel(reg,False);v=z['upstream'];forest(ax,v['beta'],y,*v['interval'],co)
f.text(.035,.94,'(a) Bee richness declines along both isolation gradients',fontsize=11,fontweight='bold')
f.text(.035,.90,'Previously published bee checklist; matched island cohorts.',fontsize=8.5)
ax=f.add_axes([.35,.19,.6,.25]);axis(ax,(-.09,.085),[-.08,-.04,0,.04,.08]);ax.set_ylim(-.55,3.55);ax.set_yticks([3,2,1,0],['Northern midlatitudes','+ self-compatibility','Tropics','+ self-compatibility']);ax.set_xlabel('Shallow/open-tube prevalence coefficient per log10(bee richness + 1)')
for y,reg,sc,co,filled in [(3,regions[0],False,BLUE,True),(2,regions[0],True,BLUE,True),(1,regions[2],False,TEAL,False),(0,regions[2],True,TEAL,False)]:
 v=panel(reg,sc)['bee_given_distance'];forest(ax,v['beta'],y,*v['interval'],co,filled)
f.text(.035,.522,'(b) Fewer bees correspond to more open flowers in the north',fontsize=11,fontweight='bold')
f.text(.035,.482,'Adjusted for isolation; filled points: Holm p < 0.05.',fontsize=8.5)
f.text(.035,.042,'Pointwise 95% intervals. Direct north–tropical contrast unsupported (Holm p = 1).',fontsize=8.5)
f.text(.035,.016,'No mediation or effective pollen transfer established; full diagnostics in Fig. S14.',fontsize=8.5)
save(f,5)
