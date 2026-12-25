"""Deterministic rendering; original map panels are reused from vector PDF, not upsampled."""
import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from pathlib import Path
P=Path(__file__).resolve().parent
O=P.parent/'MAIN_FIGURES';O.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Liberation Serif','font.size':9,'pdf.fonttype':42})
f=plt.figure(figsize=(175/25.4,176/25.4),facecolor='white')
ax=f.add_axes([0,0,1,1]);ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
dark='#24343b'; teal='#137e75'; orange='#b66c20'; blue='#426783'; grey='#6d777d'
def txt(x,y,s,**k):ax.text(x,y,s,color=k.pop('color',dark),va=k.pop('va','top'),**k)
def card(x,y,w,h,n,title,lines,c,bg):
 ax.add_patch(FancyBboxPatch((x,y-h),w,h,boxstyle='round,pad=.005,rounding_size=.009',fc=bg,ec='none'))
 txt(x+.012,y-.010,n,fontsize=10.5,fontweight='bold',color=c)
 txt(x+.075,y-.010,title,fontsize=10.0,fontweight='bold')
 for i,(label,body) in enumerate(lines):
  yy=y-.045-i*.055
  txt(x+.012,yy,label,fontsize=8.0,weight='bold',color=c)
  txt(x+.125,yy,body,fontsize=8.2,linespacing=1.16)
txt(.035,.98,'(a) Island flora and geographic coverage',weight='bold',fontsize=10.5)
txt(.52,.98,'(b) Experimental pollen limitation',weight='bold',fontsize=10.5)
# maps inserted as original vector/raster composite after skeleton PDF export
txt(.263,.755,'4 379 analysed floras',ha='center',weight='bold',fontsize=9.7)
txt(.263,.728,'8 264 geographic units; 106 295 trait species',ha='center',fontsize=8.1)
txt(.738,.755,'1 248 sites; 2 969 records',ha='center',weight='bold',fontsize=9.7)
txt(.738,.728,'996 continental; 252 positive-distance',ha='center',fontsize=8.1)
for i,(c,l) in enumerate(zip(['#426c9e','#795b96','#15776e','#b16b24'],['N. midlat.','N. high lat.','Tropics','S. extratrop.'])):
 txt(.035+.116*i,.700,'●',color=c,fontsize=8.1);txt(.051+.116*i,.700,l,fontsize=7.8)
txt(.55,.700,'●',color=grey,fontsize=8.1);txt(.565,.700,'Continental',fontsize=8.1)
txt(.75,.700,'▲',color=orange,fontsize=8.1);txt(.768,.700,'Positive distance',fontsize=8.1)
txt(.035,.664,'(c) Four complementary tests of reproduction under isolation',weight='bold',fontsize=10.5)
# Four cards, shared source & distinct estimands.
card(.035,.625,.448,.213,'H1','Reproductive assurance',[
 ('Data','GBIF floras × seven binary traits'),
 ('Test','Regional beta-binomial models;\nisolation, area, climate'),
 ('Result','Self-compatibility increases\nin all four regions')],teal,'#e8f4f1')
card(.517,.625,.448,.213,'H2','Floral accessibility',[
 ('Data','Same floras; reproductive and\naccessibility scores'),
 ('Test','Accessibility conditional on\nassurance; paired depth × symmetry'),
 ('Result','Positive isolation response in\nN. high latitudes and tropics')],orange,'#fcf2e8')
card(.035,.393,.448,.235,'H3','Reproductive function',[
 ('Data','GloPL pollen-addition experiments;\nexact species trait matches'),
 ('H3a','Pollen limitation ~ isolation\nPositive gradient'),
 ('H3b','Pollen limitation ~ each trait score\nAssurance β −0.298; access β −0.296')],blue,'#eef3f6')
card(.517,.393,.448,.235,'H4','Pollinator context',[
 ('Data','Native bee richness × matched\nisland floras (225 matched units)'),
 ('Test','Open-tube prevalence ~ bee richness;\ncontrol distance, climate, SC'),
 ('Result','Negative association in\nN. midlatitudes (88 islands)')],grey,'#f1f2f3')
txt(.035,.145,'Interpretation',weight='bold',fontsize=9.8)
txt(.035,.115,'Reproductive assurance and floral accessibility are non-exclusive routes to reproduction.',fontsize=9.3,weight='bold')
txt(.035,.080,'Assemblage associations and functional evidence; no demonstrated causal mediation.',fontsize=8.6)
f.savefig(O/'Figure_1_skeleton.pdf',metadata={'Title':'Global scope and analytical design','Author':''});plt.close(f)
d=fitz.open(O/'Figure_1_skeleton.pdf'); source=fitz.open(P/'archived_map_source.pdf')
p=d[0]; W,H=p.rect.width,p.rect.height
# crop only the geographic display; original points and coastline map background are retained
clips=[fitz.Rect(37,53,316,192),fitz.Rect(37,211,316,352)]
for i,clip in enumerate(clips):
 dest=fitz.Rect(W*(.035+.485*i),H*.044,W*(.483+.485*i),H*.235)
 p.show_pdf_page(dest,source,0,clip=clip,keep_proportion=True,overlay=True)
d.set_metadata({'title':'Global scope and analytical design','author':'','creator':'Matplotlib and PyMuPDF'})
d.save(O/'Figure_1.pdf',garbage=4,deflate=True);d.close()
d=fitz.open(O/'Figure_1.pdf');d[0].get_pixmap(matrix=fitz.Matrix(450/72,450/72),alpha=False).save(O/'Figure_1.png')
(O/'Figure_1_skeleton.pdf').unlink()
print('Fig1 source map rects, original embedded resolution:',[(im[2],im[3]) for im in source[0].get_images()])
