from pathlib import Path
import json,csv,re,sys
from docx import Document
from docx.shared import Inches
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import t
from copy import deepcopy
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph
P=Path(__file__).parent
out=P/'out';out.mkdir(exist_ok=True)
data=json.loads((P/'contrast.json').read_text())
for v in [9,11,12]:
 for scope in ['all','direct']:
  l=sorted([r for r in data if r['version']==v and r['scope']==scope],key=lambda r:r['p']); m=0
  for i,r in enumerate(l):
   m=max(m,min(1,(len(l)-i)*r['p']));r['p_holm_four']=m
with (out/'regional_contrasts.csv').open('w') as f:
 fields=['version','scope','endpoint','north','south','north_n','south_n','north_G','south_G','north_beta','north_se','south_beta','south_se','difference','se','df','ci_low','ci_high','p','p_holm_four']
 w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for r in data:
  row={k:r[k] for k in fields if k in r}
  for side in ['north','south']:
   row.update({side+'_'+k:r[side+'_stats'][k] for k in ['n','G','beta','se']})
  w.writerow(row)
# Figure S13: comparisons on identical raw log-isolation units; two distinct outcome scales.
fig,ax=plt.subplots(1,2,figsize=(8.3,5.0),layout='constrained',sharey=True)
colors={'all':'#306B82','direct':'#C36A36'}
for axis,ep,title,xlabel in zip(ax,['shallow_open_tube','adjusted_accessibility'],['a  Shallow/open tubes','b  Floral accessibility'],['Difference in log-odds slope','Difference in adjusted score slope']):
 axis.axvline(0,color='#777777',lw=.9,ls='--',zorder=0)
 for j,north in enumerate(['northern_midlatitude','northern_high_latitude']):
  for k,v in enumerate([9,11,12]):
   for s,off in [('all',.12),('direct',-.12)]:
    r=next(r for r in data if r['version']==v and r['scope']==s and r['endpoint']==ep and r['north']==north)
    y=6.1-j*4-k*0.85+off
    axis.errorbar(r['difference'],y,xerr=[[r['difference']-r['ci_low']],[r['ci_high']-r['difference']]],fmt='o' if s=='all' else 's',ms=4.8,color=colors[s],lw=1.15,capsize=2)
 axis.set_title(title,loc='left',weight='bold',fontsize=11);axis.set_xlabel(xlabel,fontsize=10)
 axis.spines[['right','top','left']].set_visible(False);axis.tick_params(axis='y',length=0)
 axis.set_yticks([6.1,5.25,4.4,2.1,1.25,.4],['v9','v11','v12','v9','v11','v12'])
 axis.set_ylim(-.1,7.5);axis.axhline(3.25,color='#dddddd',lw=.7)
 axis.text(.02,.97,'Northern midlatitudes − south',transform=axis.transAxes,va='top',fontsize=9,weight='bold')
 axis.text(.02,.415,'Northern high latitudes − south',transform=axis.transAxes,va='top',fontsize=9,weight='bold')
 axis.grid(axis='x',color='#eeeeee',lw=.6)
fig.legend(handles=[Line2D([0],[0],marker='o',color=colors['all'],label='All evidence',lw=1),Line2D([0],[0],marker='s',color=colors['direct'],label='Direct + source',lw=1)],loc='outside lower center',ncol=2,frameon=False,fontsize=9)
fig.savefig(out/'Figure_S13.png',dpi=300,bbox_inches='tight');fig.savefig(out/'Figure_S13.pdf',bbox_inches='tight');plt.close(fig)
title='Reproductive assurance increases with island isolation while floral architecture diverges across regions'
main=Document(P/'original.docx');si=Document(P/'original_si.docx')
orig=(P/'original.md').read_text();siorig=(P/'original_si.md').read_text()
mrepl={
0:title,
2:'Does island isolation favour a common reproductive strategy while floral architecture responds differently across regions? We analysed 4,379 recorded island floras using a trait database targeting 106,295 angiosperms. Self-compatible species prevalence increased by 2.7–7.3 percentage points across isolation gradients in all four regions. Yet the proportion of shallow/open relative to deep flowers increased in northern high latitudes and decreased in southern extratropics; the North–South contrast persisted directionally across expanded trait databases. Floral accessibility increased with isolation in northern high latitudes and the tropics after accounting for reproductive assurance. In tropical floras, radial prevalence rose from 60% to 75% among deep flowers but declined from 89% to 83% among shallow/open flowers. Across 2,969 pollen-addition records, pollen limitation increased with isolation; reproductive assurance (β = −0.298) and accessibility (β = −0.296) were each associated with lower limitation. Northern midlatitude islands with fewer native bee species had more shallow/open flowers at comparable isolation and self-compatibility. These findings reveal a globally recurrent reproductive response alongside geographically distinct configurations of floral architecture.',
5:'How consistently do island plants respond to challenges of reproduction? Classic descriptions of island plants combine self-compatibility with inconspicuous, unspecialised flowers [1,2,3]. Yet the two trait dimensions have different functions: self-fertilisation can reduce reliance on pollen transfer between plants, whereas open floral architecture may facilitate access by animal visitors. Island floras also reflect geographic source pools and ecological filtering [4]. If reproductive assurance is a recurring response to isolation but the available pollination environments vary, northern and southern extratropical floras need not change their flowers in the same way. Tropical floras provide a further test of how floral traits are combined. We examine these patterns across the world’s island floras and connect them to experimental pollen limitation and the pollinator environment.',
7:main.paragraphs[7].text.replace('We examine regional accessibility patterns and the joint configuration of symmetry and tube depth.','We examine whether accessibility varies in northern and southern extratropical floras and how symmetry and tube depth combine in tropical floras.'),
31:main.paragraphs[31].text+' To compare northern and southern extratropical responses on a common distance scale, we conducted exploratory contrasts of shallow/open-tube log-odds slopes and reproductive-adjusted accessibility slopes using the expanded DB2.0 trait checkpoints v9, v11 and v12. We divided the regional coefficients and standard errors by their within-cohort distance standard deviations before contrasting northern midlatitude and northern high-latitude estimates against the southern extratropical estimate (section S4.6).',
56:'Floral accessibility and tube depth vary across geographic regions',
57:'The accessibility–isolation association was positive after conditioning on reproductive assurance in northern high latitudes (q = 0.00243) and the tropics (q = 0.01913; figure 3). Northern midlatitude and southern extratropical slopes were also positive. Restriction to all three directly documented reproductive components retained adjusted support in northern high latitudes and the tropics (q = 0.0376 for each; section S4).',
58:'Individual traits reveal a clearer North–South contrast than the composite: among species classifiable as shallow/open or deep, isolated northern high-latitude floras contain proportionally more shallow/open flowers, whereas southern extratropical floras contain proportionally fewer. In the expanded DB2.0 v9 All-evidence checkpoint, raw log-isolation slopes for shallow/open-tube prevalence were more positive in northern midlatitudes and northern high latitudes than in the southern extratropics (differences in log-odds slopes: 0.090 and 0.229; Holm p = 0.0023 and 0.0076). The contrasts were identical in v11 and remained positive but less precise in v12. The Direct-plus-source comparisons and the composite-accessibility contrasts are shown in figure S13 (section S4.6). Colour responses also varied geographically (figure S6).',
71:main.paragraphs[71].text+' The expanded DB2.0 v9 and v11 Direct-plus-source estimates were similar, but the association weakened following the v12 morphology extension (section S6.4).',
74:'Shared reproductive assurance and geographically divergent floral architecture',
75:'Island floras share a recurrent reproductive response but differ in how their flowers are configured. Self-compatibility increased with isolation across all four regions, yet tube-depth responses diverged between northern and southern extratropical floras. Floral accessibility also increased in northern high latitudes and the tropics after reproductive adjustment, and tropical floral configurations reorganised across the gradient. Both trait dimensions corresponded to lower pollen limitation, while native bee richness was associated with floral openness in northern midlatitudes. These findings extend the idea of a single island syndrome to a shared reproductive constraint expressed through geographically distinct floral assemblages.',
78:'Northern and southern floral architecture, and tropical trait reassembly',
79:'Floral architecture shows a different geographic pattern from reproductive assurance. Trethowan et al. [31] found that flower openness increased with isolation in Malesian floras, and Zell et al. [10] showed that floral symmetry and breeding system jointly relate to island occurrence. Here accessibility increased in northern high latitudes and the tropics beyond measured reproductive assurance. The tube-depth comparison identifies a particularly informative difference: northern high-latitude floras become richer in shallow/open flowers, while southern extratropical floras become poorer in them. Northern midlatitude slopes also exceeded southern slopes in the expanded trait checkpoints, although their own distance association was weak. Meanwhile, the southern extratropics showed increasing plain-colour prevalence. The positive composite accessibility slopes across regions thus conceal differences in the floral components that contribute to accessibility. The binary depth pattern depends on the denominator: including intermediate tubes weakens the northern shallow/open increase (section S3.4). The southern depth association weakened under the WCVP restriction, and the latest evidence expansion reduced contrast precision (figure S13). Contrasting geographic source pools and the ecological opportunities they contain could explain why a shared reproductive response does not imply the same flower architecture.',
84:main.paragraphs[84].text.replace('These findings motivate interpreting tropical and extratropical floras in terms of their regional pollinator and plant pools, rather than assuming that latitude or bee richness alone determines floral architecture.','These findings motivate interpreting northern, southern and tropical floras in terms of their regional pollinator and plant pools. The northern bee–depth association connects one of the geographically contrasting traits to the contemporary pollinator environment.'),
86:'These patterns describe contemporary recorded floras, integrating colonisation, lineage sorting and potentially local evolution. Uneven GBIF recording [42,43], 69.83% trait-axis coverage in the reference database and unresolved origin for 83.65% of occurrence pairs delimit inference; WCVP and evidence-grade comparisons address these sources of variation (sections S2–S4). The exploratory North–South comparisons concern specific geographic strata and tube depth, not a pure hemispheric effect or a composite-accessibility interaction. Direct measurements of pollen receipt and reproductive success would clarify how regional plant and visitor pools generate the observed trait combinations.',
88:'Island isolation is associated with a recurrent increase in self-compatibility, but floral architecture follows geographically distinct trajectories. Shallow/open floral prevalence responds differently in northern and southern extratropical floras, while tropical floras reorganise symmetry and tube depth. Both reproductive assurance and accessibility correspond to lower experimental pollen limitation, and native bee richness provides ecological context for floral openness in northern midlatitudes. Together, the results connect island mutualism filtering and floristic disharmony: shared reproductive pressures coexist with different floral configurations.',
145:main.paragraphs[145].text+' The expanded-database North–South comparisons of tube depth and adjusted accessibility are shown in supplementary figure S13.'
}
def replace(d,i,new,md):
 p=d.paragraphs[i]; old=p.text
 assert old in md, (i,old[:80])
 md=md.replace(old,new,1)
 assert p.runs and not any(r._r.xpath('.//w:drawing') for r in p.runs)
 p.runs[0].text=new
 for run in p.runs[1:]:
  if run.text:run.text=''
 return md
for i,new in mrepl.items():orig=replace(main,i,new,orig)
# SI add at natural end of S4 and append figure to gallery.
siorig=replace(si,1,title,siorig)
siorig=replace(si,2,si.paragraphs[2].text.replace('figures S1–S12','figures S1–S13')+' Section S4.6 and figure S13 provide the expanded-database North–South contrasts.',siorig)
heading='S4.6 Exploratory North–South contrasts in floral architecture'
para1='We retained the frozen 4,379-island roster and each endpoint-specific classifiable or score-eligible island cohort for DB2.0 v9, v11 and v12. The v9 checkpoint resolves 231,879/318,885 species-axis cells (72.72%); v11 and v12 resolve 231,889 and 231,893 cells, respectively. The supplementary comparison does not replace the reference database or the original main fits. All includes retained inference; Direct + source includes the additional species-specific source observations. Shallow/open-tube prevalence uses the original beta-binomial contrast of shallow/open versus deep, excluding intermediate/unclassified tubes (see S3.4 for the separate common-denominator analysis); adjusted accessibility uses the original equal-island score model with measured reproductive assurance, island area and four climate PCs.'
para2='Regional distance predictors were originally standardised within each endpoint-specific cohort. For raw-log-distance comparisons, regional estimates and standard errors were divided by the corresponding population standard deviation of the original log-distance predictor. We contrasted each northern stratum with southern extratropics, using the variance sum and a Welch–Satterthwaite finite-cluster t reference; observed spatial-block labels were disjoint between each northern and southern cohort. Positive differences mean a more positive slope in the northern stratum. Pointwise 95% intervals and nominal p values accompany Holm adjustment across the four comparisons (two regional contrasts × two endpoints) within each version and evidence scope. This is an exploratory regional comparison, not a prespecified hemispheric interaction.'
para3='In v9 and v11, the All-evidence North–South shallow/open-tube contrasts were 0.090 (95% CI 0.040–0.140) for northern midlatitudes and 0.229 (0.084–0.374) for northern high latitudes. Direct + source contrasts were 0.073 (0.014–0.133) and 0.207 (0.057–0.357), respectively (Holm p = 0.0512 and 0.0312). The v12 evidence expansion retained positive contrasts but widened uncertainty (All 0.066 and 0.177, Holm p = 0.074 and 0.057; Direct + source 0.053 and 0.159, Holm p = 0.351 and 0.121). Composite-accessibility contrasts did not establish a North–South difference. Figure S13 shows all comparisons and uncertainty; regional_contrasts.csv contains all unrounded estimates, cohort sizes and tests. The North–South tube-depth comparison therefore identifies a geographic component of floral variation rather than a universal hemispheric accessibility gradient.'
# use fixed anchor, not changing index.
anchor=next(p for p in si.paragraphs if p.text=='S5. Experimental pollen limitation')
for s in [heading,para1,para2,para3]:anchor.insert_paragraph_before(s,style='Heading 2' if s==heading else 'Normal')
siorig=siorig.replace('# S5. Experimental pollen limitation','## '+heading+'\n\n'+para1+'\n\n'+para2+'\n\n'+para3+'\n\n# S5. Experimental pollen limitation',1)
cap='Figure S13. North–South contrasts in floral architecture across expanded trait checkpoints. Points are northern minus southern extratropical slopes on the original log-isolation scale for (a) shallow/open-tube prevalence and (b) reproductive-adjusted accessibility. Bars are pointwise 95% intervals; blue circles represent All evidence, orange squares Direct + source. Positive values indicate a more positive isolation association in the northern stratum. See section S4.6 for multiplicity-adjusted tests and version definitions.'
anchor7=next(p for p in si.paragraphs if p.text=='S7. Interpretation, data access and figures')
h6='S6.4 Expanded trait database checkpoint comparison'
p6='Using the fixed original flora roster, the DB2.0 v9 and v11 Direct + source northern-midlatitude SC-adjusted bee-richness slopes were −0.04548 (nominal p = 0.00496) and −0.04550 (p = 0.00485), respectively (89 islands). The v12 expansion included 90 source-backed structural-absence classifications plus other trait additions; the corresponding slope weakened to −0.01615 (p = 0.175). On the identical 89-island cohort the v12 slope was −0.01577 (p = 0.186), and excluding only the new structural-absence records in a diagnostic recovered −0.04527 (p = 0.00492). This identifies sensitivity to the expanded morphology definition, not grounds to discard that evidence. Across v9, v11 and v12, all four All-evidence self-compatibility slopes remained positive (nominal p < 0.016); adjusted accessibility slopes were positive in all four strata, with northern midlatitude slopes 0.02164, 0.02147 and 0.01980 (nominal p = 0.0493, 0.0500 and 0.0671). Separate expanded GloPL models use all eligible experimental records rather than the original parent-restricted cohort; both trait-score associations remained negative. These checkpoint analyses complement rather than replace the reference models.'
for s in [h6,p6]:anchor7.insert_paragraph_before(s,style='Heading 2' if s==h6 else 'Normal')
siorig=siorig.replace('# S7. Interpretation, data access and figures','## '+h6+'\n\n'+p6+'\n\n# S7. Interpretation, data access and figures',1)
si.add_paragraph('Figure S13. North–South contrasts across expanded trait checkpoints',style='Heading 2')
si.add_picture(str(out/'Figure_S13.png'),width=Inches(6.3))
si.add_paragraph(cap)
siorig+='\n\n## Figure S13. North–South contrasts across expanded trait checkpoints\n\n'+cap+'\n'
main.core_properties.title=title;si.core_properties.title=title
main.save(out/'01_Manuscript.docx');si.save(out/'02_Supplementary_information.docx')
(out/'MANUSCRIPT.md').write_text(orig)
(out/'SUPPLEMENTARY_INFORMATION.md').write_text(siorig)
caps=(P/'captions.md').read_text();caps=caps.replace('Separate reproductive-assurance models:', 'Expanded-database North–South contrasts: figure S13. Separate reproductive-assurance models:') if 'Separate reproductive-assurance models:' in caps else caps+'\n\nFigure 3 supplement: expanded-database North–South contrasts are shown in figure S13.\n'
(out/'CAPTIONS.md').write_text(caps)
print('Abstract words:',len(mrepl[2].split()))
