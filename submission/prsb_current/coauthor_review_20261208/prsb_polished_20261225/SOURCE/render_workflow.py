"""Original scientific workflow schematic, not a causal DAG."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
P=Path(__file__).resolve().parent; O=P.parent/'MAIN_FIGURES'
plt.rcParams.update({'font.family':'Liberation Serif','font.size':8.0,'pdf.fonttype':42})
f=plt.figure(figsize=(175/25.4,155/25.4)); a=f.add_axes([0,0,1,1]);a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
dark='#24343b';teal='#137e75';ochre='#b66c20';blue='#426783';grey='#68777e'
def box(x,y,w,h,s,c='#edf1f4',ec='#78909c',size=8.3,bold=False):
 a.add_patch(FancyBboxPatch((x,y-h),w,h,boxstyle='round,pad=.004,rounding_size=.008',fc=c,ec=ec,lw=.75))
 a.text(x+w/2,y-h/2,s,ha='center',va='center',fontsize=size,color=dark,fontweight='bold' if bold else 'normal',linespacing=1.13)
def arrow(x,y,X,Y,c='#89989d',rad=0):
 a.annotate('',xy=(X,Y),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color=c,lw=1,connectionstyle=f'arc3,rad={rad}',shrinkA=2,shrinkB=3))
a.text(.035,.975,'Data streams, matching and inferential units',fontsize=11,weight='bold',va='top',color=dark)
# inputs
box(.035,.916,.285,.11,'GBIF occurrence records\n103 downloads\nExact island polygon join')
box(.358,.916,.285,.11,'Trait evidence\n106 295 accepted species\n222 688 resolved cells')
box(.681,.916,.285,.11,'Geography and covariates\nGSHHG 2.3.7; WorldClim\nCorrected distance, area, PCs')
# island assembly
box(.035,.746,.55,.10,'Island × species table → trait-known island aggregates\n4 379-flora union; four regions; All / Direct / origin masks','#e7f2ef',teal)
arrow(.178,.806,.15,.746);arrow(.50,.806,.42,.746);arrow(.823,.806,.57,.746)
box(.625,.746,.34,.10,'External experiments and bee data\nGloPL: 919 publications\nNative bee richness: polygon overlap ≥0.90','#eaf0f5',blue)
arrow(.823,.806,.82,.746)
# two plant branches + two animal/functional branches
xs=[.035,.27,.505,.74]; w=.225
titles=['H1  Trait prevalence','H2  Conditional score','H3  Pollen limitation','H4  Bee richness']
body=['Seven separate binary traits\nBeta-binomial logit\n4 regions; spatial-block t','Assurance: SC, mating, autonomy\nAccess: form, symmetry, depth\nCondition on assurance\nPaired tropical symmetry–depth','H3a  publication-weighted log ratio\n~ corrected distance\nH3b  exact-species Direct scores\n≥2 informative components','Matched island cohorts\n88 N. midlatitude / 115 tropical\nOpen depth ~ bee richness\nDistance, area, climate, effort, SC']
cols=['#e8f4f1','#fcf2e8','#eef3f6','#f1f2f3']; edges=[teal,ochre,blue,grey]
for i,x in enumerate(xs):
 box(x,.552,w,.068,titles[i],cols[i],edges[i],8.6,True)
 box(x,.457,w,.185,body[i],cols[i],edges[i],7.75)
 arrow(x+w/2,.484,x+w/2,.457,edges[i])
arrow(.18,.646,.1475,.552,teal);arrow(.38,.646,.3825,.552,ochre);arrow(.50,.646,.6175,.552,blue);arrow(.57,.646,.8525,.552,grey,-.08)
arrow(.73,.646,.6175,.552,blue);arrow(.87,.646,.8525,.552,grey)
for i,x in enumerate(xs):
 results=['Fig. 2\nSC ↑ in all regions','Figs. 3–4\nAccess ↑ in two regions;\npaired tropical reassembly','Fig. 5\nLimitation ↑ with isolation;\nboth scores negatively related','Fig. 6\nNorthern negative bee–depth\nassociation at fixed isolation']
 arrow(x+w/2,.272,x+w/2,.24,edges[i]);box(x,.24,w,.095,results[i],cols[i],edges[i],7.8)
a.text(.035,.112,'Inference boundary',fontsize=9.5,weight='bold',color=dark,va='top')
a.text(.035,.082,'Linked tests support a common reproductive constraint and two potential routes;\nno inference of historical selection, a causal mediation chain or actual pollination service.',fontsize=8.6,va='top',color=dark)
f.savefig(O/'Figure_S9.pdf',metadata={'Title':'Data streams and analytical design','Author':''})
f.savefig(O/'Figure_S9.png',dpi=400);plt.close(f)
